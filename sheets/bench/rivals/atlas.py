"""ATLAS-30K patches (Hugging Face, Qualzz20/ATLAS-30K, MIT) that touch one block, as tifxyz in block voxels. Nothing is run: the data set is published output.

usage: atlas.py BLOCK OUT --meta meta.parquet

meta.parquet is the catalogue of the data set (id, scroll, scan, scan_level, box, shard, row group); `atlas.py --catalogue meta.parquet` builds it with range
requests. Rows of the held-out scrolls and of the held-out slabs never reach the disk. Surfaces are ragged grids: a cell is used only where both of its triangles exist.
"""
import argparse, collections, concurrent.futures as cf, io, json, os, sys, time, urllib.error, urllib.request
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from common import *

B = 'https://huggingface.co/datasets/Qualzz20/ATLAS-30K/resolve/main/'
COLS = ['id', 'scroll', 'scan', 'scan_level', 'voxel_um', 'centre_xyz', 'box_min_xyz', 'box_max_xyz', 'size_vx', 'area_cm2']


class RangeFile(io.RawIOBase):
    def __init__(s, u):
        r = s.open(u, 'bytes=0-0'); s.n = int(r.headers['Content-Range'].split('/')[1]); s.u = r.geturl(); s.p = 0
    def open(s, u, rng):
        for k in range(6):
            try: return urllib.request.urlopen(urllib.request.Request(u, headers={'Range': rng, 'User-Agent': 'python-open-data-reader'}), timeout=60)
            except urllib.error.HTTPError as e:
                if e.code != 429 or k == 5: raise
                time.sleep(float(e.headers.get('Retry-After') or 30) + 1)             # the server says how long to wait
            except OSError:
                if k == 5: raise
                time.sleep(1 + k)
    def readable(s): return True
    def seekable(s): return True
    def tell(s): return s.p
    def seek(s, o, w=0): s.p = o if w == 0 else s.p + o if w == 1 else s.n + o; return s.p
    def readinto(s, b):
        n = min(len(b), s.n - s.p)
        if n <= 0: return 0
        d = s.open(s.u, f'bytes={s.p}-{s.p + n - 1}').read(); b[:len(d)] = d; s.p += len(d); return len(d)


def slab(scan, lo, hi, level): return held_out(scan, float(lo), float(hi), level)


def catalogue(out):
    import pyarrow as pa, pyarrow.parquet as pq

    def one(k):
        p = pq.ParquetFile(RangeFile(B + f'surfaces/train-{k:05d}-of-00059.parquet'), pre_buffer=False); T = []
        for g in range(p.num_row_groups):
            t = p.read_row_group(g, columns=COLS); r = t.to_pylist(); keep = [not slab(q['scroll'] + q['scan'], q['box_min_xyz'][2], q['box_max_xyz'][2], q['scan_level']) for q in r]
            t = t.filter(pa.array(keep)); T.append(t.append_column('shard', pa.array([k] * len(t), pa.int64())).append_column('rg', pa.array([g] * len(t), pa.int64())))
        return pa.concat_tables(T)
    with cf.ThreadPoolExecutor(6) as ex: pq.write_table(pa.concat_tables(list(ex.map(one, range(59)))), out)


def fetch(name, out, meta):
    import pyarrow.parquet as pq
    b = block(name); s = SCROLLS[b['scroll']]; volume_path(b['scroll']); lo = np.array(b['o'], float)[::-1]; want = collections.defaultdict(set); os.makedirs(out + '/tifxyz', exist_ok=True)
    for r in pq.read_table(meta).to_pylist():
        if s['vol'][:14] not in r['scan'] or r['scan_level'] != s['lvl']: continue        # same volume and same grid as the prediction
        a, c = np.array(r['box_min_xyz']), np.array(r['box_max_xyz'])
        if (c > lo).all() and (a < lo + b['n']).all() and not slab(r['scan'], a[2], c[2], r['scan_level']): want[r['shard'], r['rg']].add(r['id'])
    n = 0; sh = collections.defaultdict(list); [sh[k].append(g) for k, g in sorted(want)]
    for k, gs in sh.items():
        p = pq.ParquetFile(RangeFile(B + f'surfaces/train-{k:05d}-of-00059.parquet'), pre_buffer=False)
        for g in gs:
            t = p.read_row_group(g, columns=['id', 'x', 'y', 'z', 'triangles'])
            for i, q in enumerate(t['id'].to_pylist()):
                if q not in want[k, g]: continue
                P = np.stack([np.array(t[c][i].as_py(), np.float32) for c in 'zyx'], -1) - np.float32(b['o']); T = np.array(t['triangles'][i].as_py()); save(f'{out}/tifxyz/{q}', P, T, q); n += 1
    json.dump(dict(cpu_s=None, rss_gb=None, note='published data, nothing was run'), open(out + '/cost.json', 'w')); print(name, 'ATLAS-30K patches', n)


def save(d, P, T, name):
    full = T == 3; ok = np.zeros(P.shape[:2], bool)
    for s in ((slice(0, -1), slice(0, -1)), (slice(1, None), slice(0, -1)), (slice(0, -1), slice(1, None)), (slice(1, None), slice(1, None))): ok[s] |= full
    write_tifxyz(d, P, ok & np.isfinite(P).all(-1), name, 2)


if __name__ == '__main__':
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); a.add_argument('block', nargs='?'); a.add_argument('out', nargs='?'); a.add_argument('--meta'); a.add_argument('--catalogue'); a = a.parse_args()
    if a.catalogue: catalogue(a.catalogue)
    else: fetch(a.block, a.out, a.meta)
