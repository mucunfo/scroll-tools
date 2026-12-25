"""Read a binary surface prediction (OME-Zarr v2 or v3, https:// or local folder) as packed bits, one block at a time."""
import functools, json, os, sys, threading, time, urllib.error, urllib.parse, urllib.request
from collections import OrderedDict
from concurrent.futures import ThreadPoolExecutor

import numcodecs
import numcodecs.blosc
import numpy as np

numcodecs.blosc.use_threads = False
TILE = 64


@functools.lru_cache(None)
def zarr3():
    """the reader of zarr v3 (`...vcd3d.zarr`), shared by the tools; loaded only when a volume needs it"""
    here = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'volumes'); sys.path.append(here)
    try: import zarr3
    except ImportError as e: raise SystemExit('zarr v3 volumes need the folder volumes/ of scroll-tools') from e
    finally: sys.path.remove(here)
    return zarr3


class Store:
    """bytes by key from an http(s) address or a folder. None = the object does not exist (an empty chunk in zarr v2)."""

    def __init__(self, path, cache=None):
        self.path = path.rstrip('/'); self.http = path.startswith('http'); self.cache = cache; self.pool = None
        if cache:                                                        # two volumes in one folder would be taken for each other
            os.makedirs(cache, exist_ok=True); f = os.path.join(cache, 'source.txt')
            if not os.path.isfile(f):
                with open(f, 'w') as o: o.write(self.path)
            with open(f) as o: old = o.read()
            if old != self.path: raise SystemExit(f'{cache} holds chunks of {old}; use another folder for {self.path}')
        if self.http:
            try:
                import urllib3
                host = urllib.parse.urlparse(path).hostname
                proxy = None if urllib.request.proxy_bypass(host) else urllib.request.getproxies().get('https')
                kw = dict(maxsize=64, timeout=60, retries=False)
                ca = os.environ.get('SSL_CERT_FILE') or os.environ.get('REQUESTS_CA_BUNDLE')
                if ca: kw['ca_certs'] = ca
                self.pool = urllib3.ProxyManager(proxy, **kw) if proxy else urllib3.PoolManager(**kw)
            except ImportError:
                pass

    def _get(self, url, headers):
        if self.pool:
            r = self.pool.request('GET', url, headers=headers); return r.status, r.data
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=headers), timeout=60) as r: return r.status, r.read()
        except urllib.error.HTTPError as e: return e.code, b''

    def __call__(self, key, tries=7, part=None):
        """part: (start, size) of the bytes wanted, start None for the last ones (default: the whole file)"""
        if not self.http:
            f = os.path.join(self.path, key)
            if part: return zarr3().read_part(f, *part)
            return open(f, 'rb').read() if os.path.isfile(f) else None
        f = os.path.join(self.cache, key + (f'.{part[0]}.{part[1]}' if part else '')) if self.cache else None; headers = zarr3().byte_range(*part) if part else {}
        if f and os.path.isfile(f):
            b = open(f, 'rb').read(); return b or None
        err = None
        for i in range(tries):
            try: code, b = self._get(f'{self.path}/{urllib.parse.quote(key)}', headers)
            except Exception as e: code, err = 0, e          # network trouble: wait and try again
            if part and code == 200: b = zarr3().cut(b, *part)
            if part and code != 404 and code < 300 and part[1] is not None and len(b) != part[1]: code, err = 0, f'{len(b)} bytes came, {part[1]} asked'      # never kept
            if code in (200, 206, 404):
                b = b if code != 404 else b''
                if f:
                    os.makedirs(os.path.dirname(f), exist_ok=True); t = f'{f}.{threading.get_ident()}'
                    with open(t, 'wb') as o: o.write(b)
                    os.replace(t, f)
                return b or None
            if code: err = f'HTTP {code}'
            if code in (400, 401, 403): break
            time.sleep(min(30, 0.5 * 2 ** i))
        raise OSError(f'{self.path}/{key}: {err}')


class Chunks:
    """one level of an OME-Zarr, v2 or v3, one chunk at a time"""

    def __init__(self, store, level=0):
        self.store = store; self.sub = f'{level}/' if level is not None else ''; b = store(self.sub + '.zarray'); self.v3 = self.codec = None
        if b is None:
            b = store(self.sub + 'zarr.json')
            if b is None or json.loads(b).get('node_type') != 'array': raise SystemExit(f'no zarr array at {store.path}/{self.sub}')
            self.v3 = v = zarr3().Array(b, lambda key, *part: self.fetch(key, part=part)); self.shape, self.chunk, self.dtype, self.fill = list(v.shape), list(v.chunks), v.dtype, v.fill
        else:
            m = json.loads(b); self.shape, self.chunk, self.dtype, self.order, self.fill = m['shape'], m['chunks'], np.dtype(m['dtype']), m.get('order', 'C'), m.get('fill_value') or 0
            if m.get('filters'): raise SystemExit('expected an array without filters')
            self.sep = m.get('dimension_separator', '.'); self.codec = numcodecs.get_codec(m['compressor']) if m['compressor'] else None
        self.bytes = 0; self.lock = threading.Lock()

    def fetch(self, key, **part):
        b = self.store(self.sub + key, **part)
        with self.lock: self.bytes += len(b or b'')
        return b

    def __call__(self, i):
        """the chunk as an array, None if there is none"""
        if self.v3: return self.v3.chunk(i)
        b = self.fetch(self.sep.join(map(str, i))); return None if b is None else np.frombuffer(self.codec.decode(b) if self.codec else b, self.dtype).reshape(self.chunk, order=self.order)


class Papyrus:
    """where the CT of a masked volume holds anything at all. The published volumes are 0 outside the scroll, and the prediction draws surfaces there too.
    Read from a coarse level; a cell is `CELL` voxels of the prediction. A cell counts as void only if it and all its neighbours are 0, so nothing is lost at the rim of the papyrus"""
    CELL = 16

    def __init__(self, path, level, cache=None):
        self.data = self.fine = None; store = Store(path, cache)
        for k in (4, 3, 2, 1, 0):                                    # the coarsest level there is, up to one voxel per cell
            if any(store(f'{level + k}/{f}') for f in ('.zarray', 'zarr.json')): self.data = Chunks(store, level + k); self.fine = self.CELL >> k; break
        if self.data is None: raise SystemExit(f'no zarr array at {path}, level {level}: give another --ct, or --ct none')
        self.shape, self.chunk = self.data.shape, self.data.chunk; self.fill = bool(self.data.fill); self.kept = {}; self.lock = threading.Lock()

    @property
    def bytes(self): return self.data.bytes

    def _cells(self, i):
        """one chunk as cells (True = CT above 0); None = all of it is void"""
        with self.lock: w = self.kept.setdefault(i, [threading.Lock()])
        with w[0]:
            if len(w) == 1:
                a = self.data(i); k = self.fine
                if a is None: a = np.ones([c // k for c in self.chunk], bool) if self.fill else None
                else:
                    a = a > 0
                    if k > 1: a = a.reshape(a.shape[0] // k, k, a.shape[1] // k, k, a.shape[2] // k, k).any((1, 3, 5))
                w.append(None if a is None or not a.any() else (a.shape, np.packbits(a)))
        return None if w[1] is None else np.unpackbits(w[1][1], count=int(np.prod(w[1][0]))).reshape(w[1][0]).astype(bool)

    def near(self, origin, n):
        """bool cells of a box (voxels of the prediction, multiples of CELL): is there any CT here or in a neighbour cell?"""
        lo = [o // self.CELL - 1 for o in origin]; size = [k // self.CELL + 2 for k in n]; a = np.zeros(size, bool); c = [q // self.fine for q in self.chunk]; top = [-(-s // self.fine) for s in self.shape]
        g = [range(max(0, l) // q, (min(l + s, t) - 1) // q + 1) for l, s, q, t in zip(lo, size, c, top)]
        for i in ((z, y, x) for z in g[0] for y in g[1] for x in g[2]):
            p = self._cells(i)
            if p is None: continue
            s, d = [], []
            for k in range(3): u, v = max(lo[k], i[k] * c[k]), min(lo[k] + size[k], (i[k] + 1) * c[k]); s.append(slice(u - i[k] * c[k], v - i[k] * c[k])); d.append(slice(u - lo[k], v - lo[k]))
            a[tuple(d)] = p[tuple(s)]
        for k in range(3): b = np.moveaxis(a, k, 0); e = b.copy(); e[1:] |= b[:-1]; e[:-1] |= b[1:]; a = np.moveaxis(e, 0, k)
        return a[1:-1, 1:-1, 1:-1]


class Prediction:
    """level `level` of the zarr, thresholded (value > thr) and packed, chunks kept compressed in a small LRU cache"""

    def __init__(self, path, level=0, thr=0, cache=None, ram_mb=250, threads=16, papyrus=None):
        self.papyrus = papyrus; self.raw = Chunks(Store(path, cache), level); self.shape, self.chunk, self.fill = self.raw.shape, self.raw.chunk, self.raw.fill; self.thr = thr
        if len(self.shape) != 3: raise SystemExit('expected a 3-D array')
        if any(c % 8 for c in self.chunk[2:]): raise SystemExit('chunk size in x must be a multiple of 8')
        self.small = numcodecs.Blosc('zstd', 1, numcodecs.Blosc.NOSHUFFLE); self.lru = OrderedDict(); self.used = 0; self.cap = ram_mb << 20
        self.lock = threading.Lock(); self.busy = {}; self.pool = ThreadPoolExecutor(threads); self.stats = dict(chunks=0, bytes=0)

    def _load(self, i):
        a = self.raw(i)
        with self.lock: self.stats['chunks'] += 1; self.stats['bytes'] = self.raw.bytes
        if a is None: return b''
        a = a > self.thr
        return self.small.encode(np.ascontiguousarray(np.packbits(a, axis=2, bitorder='little'))) if a.any() else b''

    def bits(self, i):
        """packed chunk (z, y, x/8), or None if empty"""
        with self.lock:
            if i in self.lru: self.lru.move_to_end(i); c = self.lru[i]; f = None
            else:
                c = None; f = self.busy.get(i); own = f is None
                if own: f = self.busy[i] = threading.Event(); f.val = None; f.err = None
        if c is None:
            if own:
                try: c = self._load(i)
                except BaseException as e: f.err = e; raise
                finally:
                    with self.lock:
                        if c is not None:
                            self.lru[i] = c; self.used += len(c) + 200
                            while self.used > self.cap and len(self.lru) > 1: self.used -= len(self.lru.popitem(False)[1]) + 200
                        f.val = c; del self.busy[i]
                    f.set()
            else:
                f.wait(); c = f.val
                if f.err: raise OSError(str(f.err))
        return np.frombuffer(self.small.decode(c), np.uint8).reshape(self.chunk[0], self.chunk[1], -1) if c else None

    def block(self, origin, tiles, box=None):
        """packed bits of tiles*64 voxels from `origin` (may stick out of the volume: air), nothing read outside `box`. None if there is nothing in it"""
        n = [t * TILE for t in tiles]; out = np.zeros((n[0], n[1], n[2] // 8), np.uint8)
        lo = [max(0, o) for o in origin]; hi = [min(o + k, s) for o, k, s in zip(origin, n, self.shape)]
        if box: lo = [max(a, b[0]) for a, b in zip(lo, box)]; hi = [min(a, b[1]) for a, b in zip(hi, box)]; lo[2] = -(-lo[2] // 8) * 8
        if any(a >= b for a, b in zip(lo, hi)): return None
        idx = [(a, b, c) for a in range(lo[0] // self.chunk[0], (hi[0] - 1) // self.chunk[0] + 1)
               for b in range(lo[1] // self.chunk[1], (hi[1] - 1) // self.chunk[1] + 1) for c in range(lo[2] // self.chunk[2], (hi[2] - 1) // self.chunk[2] + 1)]
        any_ = False
        for i, a in zip(idx, self.pool.map(self.bits, idx)):
            if a is None: continue
            s, d = [], []
            for k in range(3):
                x0, x1 = max(lo[k], i[k] * self.chunk[k]), min(hi[k], (i[k] + 1) * self.chunk[k]); q = 8 if k == 2 else 1
                s.append(slice((x0 - i[k] * self.chunk[k]) // q, -(-(x1 - i[k] * self.chunk[k]) // q))); d.append(slice((x0 - origin[k]) // q, -(-(x1 - origin[k]) // q)))
            out[tuple(d)] = a[tuple(s)]; any_ = True
        if any_ and self.papyrus:                                    # nothing is papyrus where the CT is 0
            c = self.papyrus.CELL; m = self.papyrus.near(origin, n)
            if not m.all(): out *= m.repeat(c, 0).repeat(c, 1).repeat(c // 8, 2); any_ = bool(out.any())
        return out if any_ else None
