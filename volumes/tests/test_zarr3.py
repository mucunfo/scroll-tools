"""Every reader of the repository gives the same voxels from a zarr v3 volume as from the zarr v2 one. No download."""

import functools
import http.server
import importlib.util
import json
import os
import re
import sys
import threading

import numpy as np
import pytest

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..')
sys.path.insert(0, os.path.join(ROOT, 'volumes'))
import zarr3

SHAPE, SHARD, CHUNK = (150, 200, 130), 128, 32


def load(path):
    spec = importlib.util.spec_from_file_location('under_test_' + re.sub(r'\W', '_', path), os.path.join(ROOT, path))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def scan():
    rng = np.random.default_rng(0)
    a = np.clip(rng.normal(110, 30, SHAPE), 1, 255).astype(np.uint8)
    a[:, :40] = 0  # empty chunks
    a[128:, 128:] = 0  # an empty shard
    return a


def write_v2(path, a, chunk=32):
    os.makedirs(f'{path}/0')
    meta = dict(zarr_format=2, shape=a.shape, chunks=[chunk] * 3, dtype='|u1', compressor=None, fill_value=0)
    with open(f'{path}/0/.zarray', 'w') as f:
        json.dump({**meta, 'order': 'C', 'filters': None, 'dimension_separator': '/'}, f)
    b = np.pad(a, [(0, -s % chunk) for s in a.shape])
    for i in np.ndindex(*(s // chunk for s in b.shape)):
        part = b[tuple(slice(k * chunk, (k + 1) * chunk) for k in i)]
        os.makedirs(f'{path}/0/{i[0]}/{i[1]}', exist_ok=True)
        part.tofile(f'{path}/0/{i[0]}/{i[1]}/{i[2]}')


def write_v3(path, a):
    codec = pytest.importorskip('vc_delta3d').Delta3D()
    os.makedirs(f'{path}/0')
    little = {'name': 'bytes', 'configuration': {'endian': 'little'}}
    inner = [{'name': 'bytes'}, {'name': 'vc-delta3d', 'configuration': {'predictor': 'fast', 'quant': 1}}]
    shard = dict(chunk_shape=[CHUNK] * 3, codecs=inner, index_codecs=[little, {'name': 'crc32c'}], index_location='end')
    meta = dict(
        zarr_format=3, node_type='array', shape=a.shape, data_type='uint8', fill_value=0, attributes={},
        chunk_grid={'name': 'regular', 'configuration': {'chunk_shape': [SHARD] * 3}},
        chunk_key_encoding={'name': 'default', 'configuration': {'separator': '/'}},
        codecs=[{'name': 'sharding_indexed', 'configuration': shard}],
    )
    with open(f'{path}/0/zarr.json', 'w') as f:
        json.dump(meta, f)
    with open(f'{path}/zarr.json', 'w') as f:
        scale = [{'type': 'scale', 'scale': [8.64] * 3}]
        ome = {'multiscales': [{'axes': [{'name': n, 'unit': 'micrometer'} for n in 'zyx'], 'datasets': [{'path': '0', 'coordinateTransformations': scale}]}]}
        json.dump(dict(zarr_format=3, node_type='group', attributes={'ome': ome}), f)
    b = np.pad(a, [(0, -s % SHARD) for s in a.shape])
    n = SHARD // CHUNK
    for i in np.ndindex(*(s // SHARD for s in b.shape)):
        whole = b[tuple(slice(k * SHARD, (k + 1) * SHARD) for k in i)]
        if not whole.any():
            continue
        data, table = b'', np.full((n, n, n, 2), 2**64 - 1, '<u8')
        for j in np.ndindex(n, n, n):
            part = whole[tuple(slice(k * CHUNK, (k + 1) * CHUNK) for k in j)]
            if part.any():
                code = codec.encode(np.ascontiguousarray(part))
                table[j] = len(data), len(code)
                data += code
        os.makedirs(f'{path}/0/c/{i[0]}/{i[1]}', exist_ok=True)
        with open(f'{path}/0/c/{i[0]}/{i[1]}/{i[2]}', 'wb') as f:
            f.write(data + table.tobytes() + zarr3.crc32c(table.tobytes()).to_bytes(4, 'little'))


class Handler(http.server.SimpleHTTPRequestHandler):
    ranges = True

    def log_message(self, *a):
        pass

    def do_GET(self):
        path = self.translate_path(self.path)
        if not os.path.isfile(path):
            return self.send_error(404)
        with open(path, 'rb') as f:
            data = f.read()
        wanted = re.match(r'bytes=(\d*)-(\d*)$', self.headers.get('Range') or '')
        if wanted and self.ranges:
            first, last = wanted.groups()
            data = data[int(first) : int(last) + 1] if first else data[-int(last) :]
        self.send_response(206 if wanted and self.ranges else 200)
        self.send_header('Content-Length', str(len(data)))
        self.end_headers()
        self.wfile.write(data)


@pytest.fixture(scope='module')
def places(tmp_path_factory):
    d = tmp_path_factory.mktemp('v')
    write_v2(d / 'a.zarr', scan())
    write_v3(d / 'a.vcd3d.zarr', scan())
    servers = []
    for ranges in (True, False):
        kind = type('H', (Handler,), {'ranges': ranges})
        servers.append(http.server.ThreadingHTTPServer(('127.0.0.1', 0), functools.partial(kind, directory=str(d))))
        threading.Thread(target=servers[-1].serve_forever, daemon=True).start()
    yield [str(d)] + [f'http://127.0.0.1:{s.server_port}' for s in servers]
    for s in servers:
        s.shutdown()


@pytest.mark.parametrize('where', range(3), ids=['folder', 'web', 'web without ranges'])
def test_every_reader_gives_the_same_voxels(places, where):
    root, a = places[where], scan()
    box = lambda lo, hi: a[tuple(slice(p, q) for p, q in zip(lo, hi))]
    boxes = [((0, 0, 0), SHAPE), ((100, 90, 20), (150, 171, 77)), ((130, 130, 0), (140, 200, 60))]
    ink, snap, restack, sheets = (load(p) for p in ('ink/vol.py', 'sheets/snap/vcio.py', 'restack/restacklib/io.py', 'sheets/volume.py'))
    for path in (f'{root}/a.zarr', f'{root}/a.vcd3d.zarr'):
        volume, level, zarr = ink.Volume(path), snap.Level(path), restack.Zarr(path)
        assert volume.shape == level.shape == zarr.shape == SHAPE
        assert zarr.path == f'{path}/0'
        for lo, hi in boxes:
            for read in (volume.box, level.read, zarr.read):
                assert np.array_equal(read(lo, hi), box(lo, hi))
        bits = sheets.Prediction(path, thr=100).block((0, 0, 0), (3, 4, 3))
        got = np.unpackbits(bits, axis=2, bitorder='little')[: SHAPE[0], : SHAPE[1], : SHAPE[2]]
        assert np.array_equal(got, a > 100)
        assert np.array_equal(sheets.Chunks(sheets.Store(path))((1, 2, 1)), a[32:64, 64:96, 32:64])
    assert snap.voxel_um(f'{root}/a.vcd3d.zarr') == 8.64


def test_only_the_needed_part_is_asked_for(places):
    volume = load('ink/vol.py').Volume(f'{places[1]}/a.vcd3d.zarr')
    volume.box((64, 64, 64), (96, 96, 96))
    assert volume.store.bytes < 0.1 * os.path.getsize(f'{places[0]}/a.vcd3d.zarr/0/c/0/0/0')


def test_the_message_when_the_package_is_missing(places, monkeypatch):
    monkeypatch.setitem(sys.modules, 'vc_delta3d', None)
    monkeypatch.setitem(sys.modules, 'vc_delta3d.numcodecs', None)
    for path, name in (('ink/vol.py', 'Volume'), ('sheets/snap/vcio.py', 'Level'), ('restack/restacklib/io.py', 'Zarr'), ('sheets/volume.py', 'Prediction')):
        module = load(path)
        getattr(module, name)(f'{places[0]}/a.zarr')  # the older format does not need it
        with pytest.raises(SystemExit, match='pip install "vc-delta3d'):
            getattr(module, name)(f'{places[0]}/a.vcd3d.zarr')


def test_a_cut_answer_is_an_error():
    meta = dict(
        node_type='array', shape=[8, 8, 8], data_type='uint8', chunk_grid={'name': 'regular', 'configuration': {'chunk_shape': [8] * 3}},
        chunk_key_encoding={'name': 'default'},
        codecs=[{'name': 'sharding_indexed', 'configuration': dict(chunk_shape=[4] * 3, codecs=[{'name': 'bytes'}], index_codecs=[{'name': 'bytes'}, {'name': 'crc32c'}])}],
    )
    array = zarr3.Array(meta, lambda name, start, size: b'x' * (size - 1))
    with pytest.raises(OSError, match='bytes came'):
        array.chunk((0, 0, 0))


def test_other_codecs():
    a = np.arange(64, dtype='<u2').reshape(4, 4, 4)
    codec = {'name': 'gzip', 'configuration': {'level': 1}}
    decode = zarr3.Codecs([{'name': 'bytes', 'configuration': {'endian': 'little'}}, codec], a.shape, 'uint16')
    import gzip

    assert np.array_equal(decode(gzip.compress(a.tobytes())), a)
    with pytest.raises(ValueError, match='not supported'):
        zarr3.Codecs([{'name': 'pcodec'}], a.shape, 'uint16')


def test_a_damaged_table_is_an_error(places, tmp_path):
    import shutil

    assert zarr3.crc32c(b'123456789') == 0xE3069283
    shutil.copytree(f'{places[0]}/a.vcd3d.zarr', tmp_path / 'b.zarr')
    shard = tmp_path / 'b.zarr/0/c/0/0/0'
    shard.write_bytes(shard.read_bytes()[:-16])
    for path, name, read in (('ink/vol.py', 'Volume', 'box'), ('sheets/snap/vcio.py', 'Level', 'read'), ('restack/restacklib/io.py', 'Zarr', 'read')):
        with pytest.raises(OSError, match='damaged'):
            getattr(getattr(load(path), name)(str(tmp_path / 'b.zarr')), read)((64, 64, 64), (96, 96, 96))


def test_the_failure_of_a_table_is_shared_and_not_kept(places):
    with open(f'{places[0]}/a.vcd3d.zarr/0/zarr.json') as f:
        meta = json.load(f)
    gate, asked = threading.Event(), []

    def fetch(name, *part):
        asked.append(name)
        gate.wait(5)
        raise OSError('HTTP 503')

    array, errors = zarr3.Array(meta, fetch), []

    def want():
        try:
            array.chunk((1, 2, 1))
        except OSError as e:
            errors.append(str(e))

    threads = [threading.Thread(target=want) for _ in range(8)]
    for t in threads:
        t.start()
    while len(array.busy) == 0:
        pass
    import time

    time.sleep(0.3)
    gate.set()
    for t in threads:
        t.join()
    assert len(errors) == 8 and len(asked) == 1 and not array.busy
    want()
    assert len(asked) == 2


def test_the_cache_of_sheets_keeps_no_short_answer_and_no_other_volume(places, tmp_path, monkeypatch):
    sheets = load('sheets/volume.py')
    monkeypatch.setattr(sheets.time, 'sleep', lambda s: None)
    path, cache = f'{places[1]}/a.vcd3d.zarr', str(tmp_path / 'cache')
    store = sheets.Store(path, cache)
    good, cut = store._get, []

    def short(url, headers):
        code, body = good(url, headers)
        if headers.get('Range') and len(cut) < 2:
            cut.append(1)
            return code, b'' if len(cut) == 1 else body[:-7]
        return code, body

    store._get = short
    assert np.array_equal(sheets.Chunks(store)((1, 2, 1)), scan()[32:64, 64:96, 32:64])
    assert len(cut) == 2
    with pytest.raises(SystemExit, match='another folder'):
        sheets.Store(f'{places[1]}/a.zarr', cache)
