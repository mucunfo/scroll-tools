"""Read a binary surface prediction (OME-Zarr v2, https:// or local folder) as packed bits, one block at a time."""
import json, os, threading, time, urllib.error, urllib.parse, urllib.request
from collections import OrderedDict
from concurrent.futures import ThreadPoolExecutor

import numcodecs
import numcodecs.blosc
import numpy as np

numcodecs.blosc.use_threads = False
TILE = 64


class Store:
    """bytes by key from an http(s) address or a folder. None = the object does not exist (an empty chunk in zarr v2)."""

    def __init__(self, path, cache=None):
        self.path = path.rstrip('/'); self.http = path.startswith('http'); self.cache = cache; self.pool = None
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

    def _get(self, url):
        if self.pool:
            r = self.pool.request('GET', url); return r.status, r.data
        try:
            with urllib.request.urlopen(url, timeout=60) as r: return r.status, r.read()
        except urllib.error.HTTPError as e: return e.code, b''

    def __call__(self, key, tries=7):
        if not self.http:
            f = os.path.join(self.path, key)
            return open(f, 'rb').read() if os.path.isfile(f) else None
        f = os.path.join(self.cache, key) if self.cache else None
        if f and os.path.isfile(f):
            b = open(f, 'rb').read(); return b or None
        err = None
        for i in range(tries):
            try: code, b = self._get(f'{self.path}/{urllib.parse.quote(key)}')
            except Exception as e: code, err = 0, e          # network trouble: wait and try again
            if code == 200 or code == 404:
                b = b if code == 200 else b''
                if f:
                    os.makedirs(os.path.dirname(f), exist_ok=True); t = f'{f}.{threading.get_ident()}'
                    with open(t, 'wb') as o: o.write(b)
                    os.replace(t, f)
                return b or None
            if code: err = f'HTTP {code}'
            if code in (400, 401, 403): break
            time.sleep(min(30, 0.5 * 2 ** i))
        raise OSError(f'{self.path}/{key}: {err}')


class Prediction:
    """level `level` of the zarr, thresholded (value > thr) and packed, chunks kept compressed in a small LRU cache"""

    def __init__(self, path, level=0, thr=0, cache=None, ram_mb=250, threads=16):
        self.store = Store(path, cache); self.sub = f'{level}/' if level is not None else ''
        b = self.store(self.sub + '.zarray')
        if b is None: raise SystemExit(f'no zarr v2 array at {path}/{self.sub}')
        m = json.loads(b); self.shape, self.chunk = m['shape'], m['chunks']; self.dtype = np.dtype(m['dtype']); self.order = m.get('order', 'C')
        if len(self.shape) != 3 or m.get('filters'): raise SystemExit('expected a 3-D array without filters')
        if any(c % 8 for c in self.chunk[2:]): raise SystemExit('chunk size in x must be a multiple of 8')
        self.sep = m.get('dimension_separator', '.'); self.codec = numcodecs.get_codec(m['compressor']) if m['compressor'] else None
        self.fill = m.get('fill_value') or 0; self.thr = thr
        self.small = numcodecs.Blosc('zstd', 1, numcodecs.Blosc.NOSHUFFLE); self.lru = OrderedDict(); self.used = 0; self.cap = ram_mb << 20
        self.lock = threading.Lock(); self.busy = {}; self.pool = ThreadPoolExecutor(threads); self.stats = dict(chunks=0, bytes=0)

    def _load(self, i):
        b = self.store(self.sub + self.sep.join(map(str, i)))
        with self.lock: self.stats['chunks'] += 1; self.stats['bytes'] += len(b or b'')
        if b is None: return b''
        a = np.frombuffer(self.codec.decode(b) if self.codec else b, self.dtype).reshape(self.chunk, order=self.order) > self.thr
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
        return out if any_ else None
