"""Read zarr v3 arrays, the format of the `...vcd3d.zarr` volumes, one chunk at a time. Used by the readers of all the tools.

A v3 volume of the open data bucket is made of shards of 1024 voxels; each holds 16 x 16 x 16 chunks of 64 voxels, coded
with vc-delta3d, and a table of where they are. Only the table and the chunks that are needed are asked for.
"""

import collections
import concurrent.futures as cf
import json
import os
import threading

import numpy as np

NEED = (
    'this volume is compressed with vc-delta3d, which needs one more package:\n'
    '    pip install "vc-delta3d>=0.3.2"\n'
    '(it is optional: volumes in the older zarr v2 format do not use it)'
)
EMPTY = 2**64 - 1


def _delta3d():
    try:
        import vc_delta3d.numcodecs
    except ImportError as e:
        raise SystemExit(f'{NEED}\n({e})') from e
    return vc_delta3d.numcodecs.Delta3D().decode


def _crc_table():
    out = []
    for n in range(256):
        for _ in range(8):
            n = (n >> 1) ^ (0x82F63B78 if n & 1 else 0)
        out.append(n)
    return out


CRC = _crc_table()


def crc32c(data):
    c = 0xFFFFFFFF
    for b in bytes(data):
        c = CRC[(c ^ b) & 255] ^ (c >> 8)
    return c ^ 0xFFFFFFFF


def _checked(data):
    if crc32c(data[:-4]) != int.from_bytes(data[-4:], 'little'):
        raise OSError('the checksum does not match: the file is damaged or cut short')
    return data[:-4]


def _numcodec(name, config):
    import numcodecs

    if name == 'blosc':
        shuffle = {'noshuffle': 0, 'shuffle': 1, 'bitshuffle': 2}[config.get('shuffle', 'noshuffle')]
        return numcodecs.Blosc(config.get('cname', 'zstd'), config.get('clevel', 5), shuffle).decode
    return {'zstd': numcodecs.Zstd, 'gzip': numcodecs.GZip}[name]().decode


class Codecs:
    """The list of codecs of a chunk: bytes -> array."""

    def __init__(self, codecs, shape, dtype):
        self.shape, self.dtype, self.steps, self.tail = tuple(shape), np.dtype(dtype), [], 0
        for codec in codecs:
            name, config = codec['name'], codec.get('configuration') or {}
            if name == 'bytes':
                if config.get('endian', 'little') == 'big':
                    self.dtype = self.dtype.newbyteorder('>')
            elif name == 'crc32c':
                self.steps.append(_checked)
            elif name == 'vc-delta3d':
                self.steps.append(_delta3d())
            elif name in ('blosc', 'zstd', 'gzip'):
                self.steps.append(_numcodec(name, config))
            else:
                raise ValueError(f'zarr v3 codec {name!r} is not supported')

    def __call__(self, data):
        for step in reversed(self.steps):
            data = step(data)
        return np.frombuffer(data, self.dtype).reshape(self.shape)


class Array:
    """A zarr v3 array.

    meta: the content of its zarr.json.
    fetch(name, start, size): bytes of the file `name` of the array, None when it does not exist; the whole file when size
    is None, and its last `size` bytes when start is None.
    """

    def __init__(self, meta, fetch, tables=64):
        meta = json.loads(meta) if isinstance(meta, (bytes, str)) else meta
        if meta.get('node_type') != 'array':
            raise ValueError('this zarr.json is a group, not an array: the level is missing')
        self.fetch = fetch
        self.shape = tuple(meta['shape'])
        self.dtype = np.dtype(meta['data_type'])
        self.fill = meta.get('fill_value') or 0
        if meta['chunk_grid']['name'] != 'regular':
            raise ValueError('only regular chunk grids are supported')
        outer = tuple(meta['chunk_grid']['configuration']['chunk_shape'])

        keys = meta['chunk_key_encoding']
        separator = (keys.get('configuration') or {}).get('separator', '/' if keys['name'] == 'default' else '.')
        start = ['c'] if keys['name'] == 'default' else []
        self.name = lambda index: separator.join(start + [str(i) for i in index])

        self.sharded = meta['codecs'][0]['name'] == 'sharding_indexed'
        if self.sharded:
            if len(meta['codecs']) > 1:
                raise ValueError('codecs around a shard are not supported')
            config = meta['codecs'][0]['configuration']
            self.chunks = tuple(config['chunk_shape'])
            self.grid = tuple(a // b for a, b in zip(outer, self.chunks))
            self.table = Codecs(config['index_codecs'], self.grid + (2,), '<u8')
            extra = 4 * sum(c['name'] == 'crc32c' for c in config['index_codecs'])
            self.table_size = 16 * int(np.prod(self.grid)) + extra
            self.at_end = config.get('index_location', 'end') == 'end'
            self.decode = Codecs(config['codecs'], self.chunks, self.dtype)
        else:
            self.chunks = outer
            self.decode = Codecs(meta['codecs'], outer, self.dtype)

        self.tables, self.keep, self.lock, self.busy = collections.OrderedDict(), tables, threading.Lock(), {}

    def _table(self, shard):
        """Where the chunks of a shard are; None when the shard does not exist (all fill value)."""
        with self.lock:
            if shard in self.tables:
                self.tables.move_to_end(shard)
                return self.tables[shard]
            answer = self.busy.get(shard)
            mine = answer is None
            if mine:
                answer = self.busy[shard] = cf.Future()
        if not mine:  # one request, however many chunks of the shard are wanted at once; its failure is shared too
            return answer.result()
        try:
            data = self._part(self.name(shard), None if self.at_end else 0, self.table_size)
            try:
                table = None if data is None else self.table(data)
            except OSError as e:
                raise OSError(f'{self.name(shard)}: {e}') from e
        except BaseException as e:
            with self.lock:
                del self.busy[shard]
            answer.set_exception(e)
            raise
        with self.lock:
            self.tables[shard] = table
            del self.busy[shard]
            while len(self.tables) > self.keep:
                self.tables.popitem(last=False)
        answer.set_result(table)
        return table

    def chunk(self, index):
        """One chunk as an array of the shape `chunks`, or None when it is empty (all fill value)."""
        if not self.sharded:
            data = self.fetch(self.name(index), 0, None)
            return None if data is None else self.decode(data)
        table = self._table(tuple(int(i) // g for i, g in zip(index, self.grid)))
        if table is None:
            return None
        start, size = (int(v) for v in table[tuple(int(i) % g for i, g in zip(index, self.grid))])
        if start == EMPTY and size == EMPTY:
            return None
        name = self.name(int(i) // g for i, g in zip(index, self.grid))
        data = self._part(name, start, size)
        if data is None:
            raise OSError(f'{name}: the shard is gone')
        return self.decode(data)

    def _part(self, name, start, size):
        data = self.fetch(name, start, size)
        if data is not None and len(data) != size:
            raise OSError(f'{name}: {len(data)} bytes came, {size} asked')
        return data


def cut(data, start, size):
    """The part of a whole file, for servers that ignore the Range header."""
    return data if size is None else data[-size:] if start is None else data[start : start + size]


def byte_range(start, size):
    """HTTP headers for a part of a file."""
    if size is None:
        return {}
    return {'Range': f'bytes=-{size}' if start is None else f'bytes={start}-{start + size - 1}'}


def read_part(path, start, size):
    """The same part of a local file; None when the file does not exist."""
    try:
        with open(path, 'rb') as f:
            if size is None:
                return f.read()
            if start is None:
                f.seek(-min(size, os.path.getsize(path)), 2)
            else:
                f.seek(start)
            return f.read(size)
    except FileNotFoundError:
        return None
