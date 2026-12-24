"""Shared pieces of the sheet benchmark: scroll table, held-out guard, partial zarr reader, tifxyz, surface sampling.

Every coordinate is z, y, x in voxels of the scroll's m7 surface prediction (8.6 to 9.6 um), unless a name says xyz.
"""
import concurrent.futures as cf, io, json, os, re, threading, time, urllib.error, urllib.parse, urllib.request
import numpy as np

BUCKET = 'https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/'
HERE = os.path.dirname(os.path.abspath(__file__))
WORK = os.environ.get('SHEETS_BENCH_WORK', os.path.join(HERE, 'work'))   # downloads and results that do not go in git
M7 = '{s}/representations/predictions/surfaces/{v}-surface-20260413222639-surface-m7-L{l}-th0.2.zarr'

# vol: volume the prediction was made on; lvl: level of that volume with the same grid as the prediction; um: voxel of that grid
SCROLLS = {
    'PHerc0139':   dict(vol='20250728140407-9.362um-1.2m-113keV-masked', lvl=0, um=9.362, kind='wraps'),
    'PHercParis4': dict(vol='20260411134726-2.400um-0.2m-78keV-masked', lvl=2, um=9.6, kind='verified'),
    'PHerc0814':   dict(vol='20250804134230-9.362um-1.2m-113keV-masked', lvl=0, um=9.362, kind='meshes'),
    'PHerc1447':   dict(vol='20250521151220-8.640um-1.2m-116keV-masked', lvl=0, um=8.64, kind='meshes'),
    'PHerc0343P':  dict(vol='20260304131111', lvl=2, um=8.86, kind='meshes'),
    'PHerc0500P2': dict(vol='20250526151718', lvl=2, um=8.86, kind='meshes'),
    'PHercMANBp':  dict(vol='20251216152116', lvl=2, um=9.596, kind='meshes'),
    'PHerc0009B':  dict(vol='20260319104112', lvl=2, um=9.604, kind='meshes'),
    'PHerc0800':   dict(vol='20250521135224', lvl=0, um=8.64, kind='meshes'),
    'PHerc0841':   dict(vol='20260319124803', lvl=2, um=9.612, kind='meshes'),
}

# z that nobody may open while the tool is developed (level 0 of each volume), half open. The two whole scrolls are PHerc1667 and PHerc0332.
HELD_OUT_SCROLLS = ('PHerc1667', 'PHerc0332')
HELD_OUT_Z = {'20250728140407': (5229, 6341), '20260411134726': (44000, 50000)}


def held_out(path, z0, z1, level=0):
    if any(s in path for s in HELD_OUT_SCROLLS): return True
    m = re.search(r'(\d{14})', path); r = HELD_OUT_Z.get(m[1]) if m else None
    return bool(r) and z0 * 2 ** level < r[1] and z1 * 2 ** level > r[0]


# ---------------------------------------------------------------- reading
_pool = None


def _pm():
    global _pool
    if _pool is None:
        try:
            import urllib3
            host = urllib.parse.urlparse(BUCKET).hostname
            px = None if urllib.request.proxy_bypass(host) else urllib.request.getproxies().get('https')
            kw = dict(maxsize=64, timeout=60, retries=False); ca = os.environ.get('SSL_CERT_FILE') or os.environ.get('REQUESTS_CA_BUNDLE')
            if ca: kw['ca_certs'] = ca
            _pool = urllib3.ProxyManager(px, **kw) if px else urllib3.PoolManager(**kw)
        except ImportError: _pool = False
    return _pool


def get(key, tries=6):
    """bytes of a bucket object (or full url); None if it does not exist"""
    u = key if key.startswith('http') else BUCKET + urllib.parse.quote(key); err = None
    for i in range(tries):
        try:
            if _pm(): r = _pm().request('GET', u); code, b = r.status, r.data
            else:
                with urllib.request.urlopen(u, timeout=60) as r: code, b = r.status, r.read()
        except urllib.error.HTTPError as e: code, b = e.code, b''
        except Exception as e: code, b, err = 0, b'', e
        if code == 200: return b
        if code == 404: return None
        if code in (400, 401, 403): err = f'HTTP {code}'; break
        time.sleep(0.5 * 2 ** i)
    raise OSError(f'{u}: {err or code}')


def ls(prefix):
    import xml.etree.ElementTree as ET
    ns = '{http://s3.amazonaws.com/doc/2006-03-01/}'; out = []; tok = None
    while True:
        q = {'list-type': '2', 'prefix': prefix, 'delimiter': '/'}
        if tok: q['continuation-token'] = tok
        t = ET.fromstring(get(BUCKET + '?' + urllib.parse.urlencode(q)))
        out += [e.find(ns + 'Prefix').text for e in t.iter(ns + 'CommonPrefixes')]; tok = t.findtext(ns + 'NextContinuationToken')
        if not tok: return out


class Zarr:
    """one level of an OME-Zarr v2 volume, read by region; absent chunks are 0"""

    def __init__(self, path, level, threads=24):
        self.path = f'{path.rstrip("/")}/{level}/'; self.level = level; self.threads = threads
        m = json.loads(get(self.path + '.zarray')); self.shape = m['shape']; self.chunks = m['chunks']; self.sep = m.get('dimension_separator', '.')
        self.dt = np.dtype(m['dtype']); self.codec = None
        if m['compressor']:
            import numcodecs, numcodecs.blosc
            numcodecs.blosc.use_threads = False; self.codec = numcodecs.get_codec(m['compressor'])

    def read(self, *R):
        if held_out(self.path, R[0][0], R[0][1], self.level): raise PermissionError(f'{self.path} z {R[0]} is held out')
        out = np.zeros([b - a for a, b in R], self.dt)
        g = [range(max(0, a) // c, (min(b, n) - 1) // c + 1) if min(b, n) > max(0, a) else range(0) for (a, b), c, n in zip(R, self.chunks, self.shape)]

        def one(i):
            b = get(self.path + self.sep.join(map(str, i)))
            if b is None: return
            c = np.frombuffer(self.codec.decode(b) if self.codec else b, self.dt).reshape(self.chunks); s = []; d = []
            for k, (a, e), q, n in zip(i, R, self.chunks, self.shape):
                lo, hi = max(a, k * q, 0), min(e, (k + 1) * q, n); s.append(slice(lo - k * q, hi - k * q)); d.append(slice(lo - a, hi - a))
            out[tuple(d)] = c[tuple(s)]
        with cf.ThreadPoolExecutor(self.threads) as ex: list(ex.map(one, [(a, b, c) for a in g[0] for b in g[1] for c in g[2]]))
        return out


def volume_path(scroll):
    v = SCROLLS[scroll]['vol']
    if len(v) == 14:
        v = next(p for p in ls(f'{scroll}/volumes/') if p.split('/')[-2].startswith(v) and p.endswith('masked.zarr/')).split('/')[-2][:-5]
        SCROLLS[scroll]['vol'] = v
    return f'{scroll}/volumes/{v}.zarr'


def prediction_path(scroll):
    s = SCROLLS[scroll]; return M7.format(s=scroll, v=s['vol'][:14], l=s['lvl'])


def ct(scroll): return Zarr(volume_path(scroll), SCROLLS[scroll]['lvl'])
def prediction(scroll): return Zarr(prediction_path(scroll), 0)


# ---------------------------------------------------------------- tifxyz
def read_tifxyz(d):
    """folder or bucket prefix -> (zyx float32 [h, w, 3], valid). Invalid vertices are -1 in the files."""
    import tifffile
    d = d.rstrip('/') + '/'; local = os.path.isdir(d); rd = (lambda f: open(d + f, 'rb').read() if os.path.isfile(d + f) else None) if local else (lambda f: get(d + f))
    X = [tifffile.imread(io.BytesIO(rd(k + '.tif'))) for k in 'zyx']; P = np.stack(X, -1).astype(np.float32); ok = (P != -1).all(-1) & np.isfinite(P).all(-1) & (P[..., 0] > 0)
    m = rd('mask.tif') if local else None
    if m is not None:
        m = tifffile.imread(io.BytesIO(m)); m = m[0] if m.ndim == 3 and len(m) < 5 else m[..., 0] if m.ndim == 3 else m
        ky, kx = m.shape[0] // ok.shape[0], m.shape[1] // ok.shape[1]; ok &= m[::max(ky, 1), ::max(kx, 1)][:ok.shape[0], :ok.shape[1]] >= 255
    return P, ok


def write_tifxyz(d, P, ok, uuid, step, extra=None):
    import tifffile
    os.makedirs(d, exist_ok=True); Q = np.where(ok[..., None], P, -1).astype(np.float32)
    for k, c in enumerate('zyx'): tifffile.imwrite(f'{d}/{c}.tif', Q[..., k])
    q = Q[ok][:, ::-1]
    json.dump({'format': 'tifxyz', 'type': 'seg', 'uuid': uuid, 'scale': [1 / step, 1 / step], 'bbox': [q.min(0).tolist(), q.max(0).tolist()], **(extra or {})}, open(f'{d}/meta.json', 'w'))


# ---------------------------------------------------------------- surfaces
def quads(ok): return ok[:-1, :-1] & ok[1:, :-1] & ok[:-1, 1:] & ok[1:, 1:]


def quad_area(P, v=None):
    a, b, c, d = P[:-1, :-1], P[:-1, 1:], P[1:, :-1], P[1:, 1:]
    if v is not None: a, b, c, d = a[v], b[v], c[v], d[v]
    return (np.linalg.norm(np.cross(b - a, c - a), axis=-1) + np.linalg.norm(np.cross(b - d, c - d), axis=-1)) / 2


def sample(P, ok, spacing, cell=None):
    """points about `spacing` voxels apart on every valid quad -> points, unit normals, area carried by each point, value of `cell` (per quad)"""
    v = quads(ok); a, b, c, d = P[:-1, :-1][v], P[:-1, 1:][v], P[1:, :-1][v], P[1:, 1:][v]
    if not len(a): return np.zeros((0, 3), np.float32), np.zeros((0, 3), np.float32), np.zeros(0), np.zeros(0, int)
    A = quad_area(P, v); N = np.cross(b - a + d - c, c - a + d - b); N /= np.linalg.norm(N, axis=1, keepdims=True) + 1e-9
    e0 = np.maximum(np.linalg.norm(c - a, axis=1), np.linalg.norm(d - b, axis=1)); e1 = np.maximum(np.linalg.norm(b - a, axis=1), np.linalg.norm(d - c, axis=1))
    k0 = np.clip(np.ceil(e0 / spacing - .25), 1, 64).astype(int); k1 = np.clip(np.ceil(e1 / spacing - .25), 1, 64).astype(int); C = cell[v] if cell is not None else np.zeros(len(a), int)
    X, M, W, L = [], [], [], []
    for key in np.unique(k0 * 100 + k1):
        i = np.flatnonzero(k0 * 100 + k1 == key); m, n = key // 100, key % 100
        for u in (np.arange(m) + .5) / m:
            for w in (np.arange(n) + .5) / n:
                X.append(((a[i] * (1 - u) + c[i] * u) * (1 - w) + (b[i] * (1 - u) + d[i] * u) * w).astype(np.float32)); M.append(N[i]); W.append(A[i] / (m * n)); L.append(C[i])
    return np.concatenate(X), np.concatenate(M).astype(np.float32), np.concatenate(W), np.concatenate(L)


def regular(P, ok, tol=0.35, turn=0.5):
    """vertices where a published mesh is sane: edges within `tol` of the nominal step and neighbour normals within 60 degrees"""
    e = np.ones(ok.shape, bool); d = np.linalg.norm(np.diff(P, axis=1), axis=-1)[ok[:, 1:] & ok[:, :-1]]
    if not len(d): return ok & False, 1.0
    step = float(np.median(d))

    def spoil(bad, ax):
        s = [slice(None)] * 2; t = [slice(None)] * 2; s[ax] = slice(0, -1); t[ax] = slice(1, None); e[tuple(s)] &= ~bad; e[tuple(t)] &= ~bad
    for ax in (0, 1):
        d = np.linalg.norm(np.diff(P, axis=ax), axis=-1); v = (ok[1:] & ok[:-1]) if ax == 0 else (ok[:, 1:] & ok[:, :-1]); spoil(v & (np.abs(d / step - 1) > tol), ax)
    with np.errstate(all='ignore'):
        n = np.cross(np.gradient(P, axis=1), np.gradient(P, axis=0)); n /= np.linalg.norm(n, axis=-1, keepdims=True)
        spoil((n[1:] * n[:-1]).sum(-1) < turn, 0); spoil((n[:, 1:] * n[:, :-1]).sum(-1) < turn, 1)
    return e & ok, step


def blocks(role=None):
    B = json.load(open(os.path.join(HERE, 'blocks.json')))['blocks']; return [b for b in B if role is None or b['role'] == role]


def block(name): return next(b for b in blocks() if b['id'] == name)
