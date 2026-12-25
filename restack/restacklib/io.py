"""tifxyz in and out, and a small zarr reader (v2, and v3 as in `...vcd3d.zarr`) (local folder, https:// or s3://, anonymous). numpy, numcodecs, tifffile only."""
import concurrent.futures as cf, csv, functools, glob, hashlib, http.client, json, os, re, struct, sys, time, urllib.error, urllib.request, zlib
import numpy as np, tifffile


@functools.lru_cache(None)
def zarr3():
    """the reader of zarr v3 (`...vcd3d.zarr`), shared by the tools; loaded only when a volume needs it"""
    here = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'volumes'); sys.path.append(here)
    try: import zarr3
    except ImportError as e: raise SystemExit('zarr v3 volumes need the folder volumes/ of scroll-tools') from e
    finally: sys.path.remove(here)
    return zarr3


def _get(url, tries=6, part=None):
    """bytes of a file or an address, None when it does not exist. part: (start, size), start None for the last bytes"""
    if part and not url.startswith('http'): return zarr3().read_part(url, *part)
    if not url.startswith('http'):
        return open(url, 'rb').read() if os.path.isfile(url) else None
    headers = {'User-Agent': 'restack', **(zarr3().byte_range(*part) if part else {})}
    for i in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=headers), timeout=60) as r: b = r.read(); return zarr3().cut(b, *part) if part and r.status == 200 else b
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
        path = path.rstrip('/'); m = _get(f'{path}/.zarray'); self.v3 = None
        if m is None: m = _get(f'{path}/{level}/.zarray'); path += '' if m is None else f'/{level}'
        if m is None: return self._open3(path, level, threads)
        m = json.loads(m); self.path, self.shape, self.chunks, self.threads = path, tuple(m['shape']), tuple(m['chunks']), threads
        self.dtype, self.sep, self.order, self.codec = np.dtype(m['dtype']), m.get('dimension_separator', '.'), m['order'], None
        if m['compressor']:
            import numcodecs, numcodecs.blosc
            numcodecs.blosc.use_threads = False; self.codec = numcodecs.get_codec(m['compressor'])

    def _open3(self, path, level, threads):
        for path in (path, f'{path}/{level}'):
            m = _get(f'{path}/zarr.json')
            if m is not None and json.loads(m).get('node_type') == 'array': break
        else: raise FileNotFoundError(f'no zarr array at {path}')
        self.v3 = v = zarr3().Array(m, lambda name, *part: _get(f'{path}/{name}', part=part))
        if v.fill: raise ValueError('volumes with a fill value other than 0 are not supported')
        self.path, self.shape, self.chunks, self.dtype, self.threads = path, v.shape, v.chunks, v.dtype, threads

    def files(self):
        """digest of the names, sizes and dates of the files of a local array; None for an address"""
        if self.path.startswith('http'): return None
        h = hashlib.sha1()
        for d, sub, names in os.walk(self.path, followlinks=True):
            sub.sort()
            for n in sorted(names):
                try: s = os.stat(f'{d}/{n}')
                except FileNotFoundError: continue
                h.update(f'{os.path.relpath(d, self.path)}/{n} {s.st_size} {s.st_mtime_ns}\n'.encode())
        return h.hexdigest()

    def _chunk(self, i):
        if self.v3: return self.v3.chunk(i)
        b = _get(f'{self.path}/{self.sep.join(map(str, i))}'); return None if b is None else np.frombuffer(self.codec.decode(b) if self.codec else b, self.dtype).reshape(self.chunks, order=self.order)

    def read(self, lo, hi):
        """box [lo, hi) in z, y, x; outside the array = 0"""
        out = np.zeros([b - a for a, b in zip(lo, hi)], self.dtype); rng = [range(max(a, 0) // c, (min(b, n) - 1) // c + 1) if min(b, n) > max(a, 0) else range(0) for a, b, c, n in zip(lo, hi, self.chunks, self.shape)]
        def one(i):
            c = self._chunk(i); s, d = [], []
            if c is None: return
            for k, a, e, w, n in zip(i, lo, hi, self.chunks, self.shape): p, q = max(a, k * w), min(e, (k + 1) * w, n); s.append(slice(p - k * w, q - k * w)); d.append(slice(p - a, q - a))
            out[tuple(d)] = c[tuple(s)]
        with cf.ThreadPoolExecutor(self.threads) as ex: list(ex.map(one, [(i, j, k) for i in rng[0] for j in rng[1] for k in rng[2]]))
        return out


def read_tifxyz(path):
    """-> P [rows, cols, 3] in x, y, z order, meta. Invalid cells are not > 0 in the files."""
    P = np.stack([tifffile.imread(f'{path}/{k}.tif') for k in 'xyz'], -1).astype(np.float32); m = f'{path}/meta.json'
    return P, json.loads(_get(m) or b'{}')


def read_grid(path): return tifffile.imread(path)


def read_rows(path, z0, z1):
    """the part of a grid with z in (z0, z1) -> P, ok, first row, first column.  One file at a time: a one-grid fit of a whole scroll never sits in memory at once."""
    z = read_grid(f'{path}/z.tif'); k = (z > z0) & (z < z1) & (z > 0); r, c = np.flatnonzero(k.any(1)), np.flatnonzero(k.any(0))
    if not len(r): return None, None, 0, 0
    s = slice(r[0], r[-1] + 1), slice(c[0], c[-1] + 1); P = np.empty(z[s].shape + (3,), np.float32); P[..., 2] = z[s]; ok = k[s].copy(); del z, k
    for i, n in enumerate('xy'): a = read_grid(f'{path}/{n}.tif')[s]; P[..., i] = a; ok &= a > 0; del a
    return P, ok, r[0], c[0]


class RowWriter:
    """a tif written a few rows at a time, for grids that should not sit in memory whole: zlib strips, BigTIFF only above 4 GB"""
    def __init__(self, path, shape, dtype, rows=64):
        self.f, self.shape, self.dtype, self.rows, self.buf, self.at, self.size = open(path, 'wb'), shape, np.dtype(dtype), rows, None, [], []
        self.big = shape[0] * shape[1] * self.dtype.itemsize > 3.9e9; self.f.write(struct.pack('<2sHHHQ', b'II', 43, 8, 0, 0) if self.big else struct.pack('<2sHI', b'II', 42, 0))

    def write(self, A):
        A = np.ascontiguousarray(A, self.dtype); A = A if self.buf is None else np.concatenate([self.buf, A]); k = len(A) // self.rows * self.rows
        for i in range(0, k, self.rows): self._strip(A[i:i + self.rows])
        self.buf = A[k:].copy() if k < len(A) else None

    def _strip(self, A): b = zlib.compress(A.tobytes(), 4); self.at.append(self.f.tell()); self.size.append(len(b)); self.f.write(b)

    def close(self):
        if self.buf is not None: self._strip(self.buf)
        f, n, (h, w), I = self.f, len(self.at), self.shape, 'Q' if self.big else 'I'; f.write(b'\0' * (-f.tell() % 8)); lists = []
        for v in (self.at, self.size): lists.append(f.tell() if n > 1 else v[0]); f.write(struct.pack(f'<{n}{I}', *v) if n > 1 else b'')
        f.write(b'\0' * (-f.tell() % 8)); here = f.tell(); wide = 16 if self.big else 4      # 16: 8-byte integer, 4: 4-byte, 3: 2-byte
        tags = [(256, 4, 1, w), (257, 4, 1, h), (258, 3, 1, self.dtype.itemsize * 8), (259, 3, 1, 8), (262, 3, 1, 1), (273, wide, n, lists[0]), (277, 3, 1, 1), (278, 4, 1, self.rows), (279, wide, n, lists[1]), (339, 3, 1, dict(u=1, i=2, f=3)[self.dtype.kind])]
        f.write(struct.pack('<Q' if self.big else '<H', len(tags)) + b''.join(struct.pack(f'<HH{I}{I}', *t) for t in tags) + struct.pack(f'<{I}', 0)); f.seek(8 if self.big else 4); f.write(struct.pack(f'<{I}', here)); f.close()


def read_labels(path):
    """winding id per cell, when the fit comes as one grid with windings.tif next to it"""
    f = f'{path}/windings.tif'; return tifffile.imread(f) if os.path.isfile(f) else None


def write_tifxyz(path, P, meta, extra=None):
    os.makedirs(path, exist_ok=True); ok = (P > 0).all(-1)
    for i, k in enumerate('xyz'): tifffile.imwrite(f'{path}/{k}.tif', np.where(ok, P[..., i], -1).astype(np.float32), compression='zlib')
    for k, a in (extra or {}).items(): tifffile.imwrite(f'{path}/{k}.tif', a, compression='zlib')
    q = P[ok]; write_meta(path, meta, np.stack([q.min(0), q.max(0)], 1).tolist() if len(q) else [[0, 0]] * 3)


def write_meta(path, meta, box):
    m = {k: v for k, v in meta.items() if k in ('uuid', 'name', 'winding', 'source', 'scale')}; m.update(format='tifxyz', type='seg', bbox=[[b[0] for b in box], [b[1] for b in box]]); m.setdefault('uuid', os.path.basename(os.path.abspath(path))); json.dump(m, open(f'{path}/meta.json', 'w'), indent=1)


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
