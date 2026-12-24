"""tifxyz in and out, and a small zarr v2 reader (local folder, https:// or s3://, anonymous). numpy, numcodecs, tifffile only."""
import concurrent.futures as cf, csv, glob, http.client, json, os, re, threading, time, urllib.error, urllib.parse, urllib.request
import numpy as np, tifffile


def _get(url, tries=6):
    if not url.startswith('http'):
        return open(url, 'rb').read() if os.path.isfile(url) else None
    for i in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={'User-Agent': 'restack'}), timeout=60) as r: return r.read()
        except urllib.error.HTTPError as e:
            if e.code == 404: return None
            if e.code in (401, 403) or i == tries - 1: raise
        except (OSError, http.client.HTTPException):      # a cut download comes as IncompleteRead, not as an OSError
            if i == tries - 1: raise
        time.sleep(0.5 * 2 ** i)


class Zarr:
    """One array of an OME-Zarr (level 0 unless the path already points at an array). Missing chunks read as 0."""
    def __init__(self, path, level=0, threads=16):
        if path.startswith('s3://'):
            b, _, k = path[5:].partition('/'); path = f'https://{b}.s3.amazonaws.com/{k}'
        path = path.rstrip('/'); m = _get(f'{path}/.zarray')
        if m is None: path += f'/{level}'; m = _get(f'{path}/.zarray')
        if m is None: raise FileNotFoundError(f'no zarr v2 array at {path}')
        m = json.loads(m); self.path, self.shape, self.chunks, self.threads = path, tuple(m['shape']), tuple(m['chunks']), threads
        self.dtype, self.sep, self.order, self.codec = np.dtype(m['dtype']), m.get('dimension_separator', '.'), m['order'], None
        if m['compressor']:
            import numcodecs, numcodecs.blosc
            numcodecs.blosc.use_threads = False; self.codec = numcodecs.get_codec(m['compressor'])

    def read(self, lo, hi):
        """box [lo, hi) in z, y, x; outside the array = 0"""
        out = np.zeros([b - a for a, b in zip(lo, hi)], self.dtype); rng = [range(max(a, 0) // c, (min(b, n) - 1) // c + 1) if min(b, n) > max(a, 0) else range(0) for a, b, c, n in zip(lo, hi, self.chunks, self.shape)]
        def one(i):
            b = _get(f'{self.path}/{self.sep.join(map(str, i))}')
            if b is None: return
            c = np.frombuffer(self.codec.decode(b) if self.codec else b, self.dtype).reshape(self.chunks, order=self.order); s, d = [], []
            for k, a, e, w in zip(i, lo, hi, self.chunks): p, q = max(a, k * w), min(e, (k + 1) * w); s.append(slice(p - k * w, q - k * w)); d.append(slice(p - a, q - a))
            out[tuple(d)] = c[tuple(s)]
        with cf.ThreadPoolExecutor(self.threads) as ex: list(ex.map(one, [(i, j, k) for i in rng[0] for j in rng[1] for k in rng[2]]))
        return out


def read_tifxyz(path):
    """-> P [rows, cols, 3] in x, y, z order, meta. Invalid cells are not > 0 in the files."""
    P = np.stack([tifffile.imread(f'{path}/{k}.tif') for k in 'xyz'], -1).astype(np.float32); m = f'{path}/meta.json'
    return P, json.loads(_get(m) or b'{}')


def read_z(path): return tifffile.imread(f'{path}/z.tif')


def read_labels(path):
    """winding id per cell, when the fit comes as one grid with windings.tif next to it"""
    f = f'{path}/windings.tif'; return tifffile.imread(f) if os.path.isfile(f) else None


def write_tifxyz(path, P, meta, extra=None):
    os.makedirs(path, exist_ok=True); ok = (P > 0).all(-1)
    for i, k in enumerate('xyz'): tifffile.imwrite(f'{path}/{k}.tif', np.where(ok, P[..., i], -1).astype(np.float32), compression='zlib')
    for k, a in (extra or {}).items(): tifffile.imwrite(f'{path}/{k}.tif', a, compression='zlib')
    q = P[ok]; write_meta(path, meta, np.stack([q.min(0), q.max(0)], 1).tolist() if len(q) else [[0, 0]] * 3)


def write_meta(path, meta, box):
    m = {k: v for k, v in meta.items() if k in ('uuid', 'name', 'winding', 'source', 'scale')}; m.update(format='tifxyz', type='seg', bbox=[[b[0] for b in box], [b[1] for b in box]]); m.setdefault('uuid', os.path.basename(path)); json.dump(m, open(f'{path}/meta.json', 'w'), indent=1)


def fit_folders(path):
    """a fit is either one wide tifxyz (all turns in one grid) or a folder with one tifxyz per 360-degree turn -> [(winding, folder)]"""
    if os.path.isfile(f'{path}/x.tif'): return [(None, path)]
    d = sorted(os.path.dirname(f) for f in glob.glob(f'{path}/*/x.tif'))
    if not d: raise FileNotFoundError(f'no tifxyz in {path}')
    if os.path.isfile(f'{path}/windings.csv'):
        o = {r['folder']: int(r['order_inner_to_outer']) for r in csv.DictReader(open(f'{path}/windings.csv'))}; return sorted((o[os.path.basename(x)], x) for x in d if os.path.basename(x) in o)
    def num(x):
        m = f'{x}/meta.json'; w = json.load(open(m)).get('winding') if os.path.isfile(m) else None
        if w is None: g = re.findall(r'(?:^|[_-])[wT](\d+)', os.path.basename(x)) or re.findall(r'\d+', os.path.basename(x)); w = g[-1]
        return int(w)
    return sorted((num(x), x) for x in d)
