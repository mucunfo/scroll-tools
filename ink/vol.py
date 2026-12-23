"""Read small pieces of an OME-Zarr volume (local folder, http(s) or s3://) without downloading it."""
import collections, concurrent.futures as cf, json, os, re, threading, time, math
import numpy as np

AGENT = {'User-Agent': 'scroll-tools'}


class Store:
    """bytes of a file under a folder or a web address; None when it does not exist."""
    def __init__(self, root, threads=24):
        root = str(root).rstrip('/')
        if root.startswith('s3://'): b, _, k = root[5:].partition('/'); root = f'https://{b}.s3.amazonaws.com/{k}'
        self.root = root; self.web = root.startswith('http'); self.bytes = 0
        if self.web:
            import urllib.request, urllib3
            host = re.sub(r'^https?://([^/]+).*', r'\1', root); px = None if urllib.request.proxy_bypass(host) else urllib.request.getproxies().get('https')
            kw = dict(maxsize=threads, block=False, headers=AGENT, timeout=60, retries=False)
            ca = os.environ.get('SSL_CERT_FILE') or os.environ.get('REQUESTS_CA_BUNDLE')
            if ca: kw['ca_certs'] = ca
            self.http = urllib3.ProxyManager(px, **kw) if px else urllib3.PoolManager(**kw)

    def __call__(self, name, tries=6):
        if not self.web:
            try:
                with open(os.path.join(self.root, name), 'rb') as f: b = f.read()
            except FileNotFoundError: return None
            self.bytes += len(b); return b
        import urllib3
        err = None
        for i in range(tries):
            try: r = self.http.request('GET', f'{self.root}/{name}')
            except urllib3.exceptions.HTTPError as e: err = e
            else:
                if r.status == 200: self.bytes += len(r.data); return r.data
                if r.status == 404: return None
                err = f'HTTP {r.status}'
                if r.status in (401, 403): break
            time.sleep(.4 * 2 ** i)
        raise OSError(f'{self.root}/{name}: {err}')


class Volume:
    """One level of an OME-Zarr v2 pyramid. Chunks live in a memory cache shared by every sheet that crosses them.
    hold: optional [(z0, z1)] ranges, in voxels of this level, that are blanked as they are read, before any use (held-out test data)."""
    def __init__(self, path, level=0, threads=24, cache_mb=800, hold=()):
        self.s = Store(path, threads); self.path = str(path); self.level = level; self.hold = [(math.floor(a), math.ceil(b)) for a, b in hold]
        self.pre = f'{level}/'; m = self.s(self.pre + '.zarray')
        if m is None: self.pre = ''; m = self.s('.zarray')
        if m is None: raise FileNotFoundError(f'{path}: no zarr v2 array at level {level}')
        m = json.loads(m); self.shape = tuple(m['shape']); self.chunks = tuple(m['chunks']); self.dtype = np.dtype(m['dtype']); self.fill = m['fill_value'] or 0
        self.sep = m.get('dimension_separator') or '.'; self.order = m['order']; self.codec = None
        if m['compressor']: import numcodecs; self.codec = numcodecs.get_codec(m['compressor'])
        if m.get('filters'): raise ValueError('zarr filters are not supported')
        if len(self.shape) != 3 or self.dtype.kind != 'u': raise ValueError(f'expected a 3-D unsigned volume, got {self.shape} {self.dtype}')
        self.cap = max(8, int(cache_mb * 2 ** 20 / np.prod(self.chunks))); self.cache = collections.OrderedDict(); self.lock = threading.Lock()
        self.pool = cf.ThreadPoolExecutor(threads); self.fetched = 0

    def _chunk(self, i):
        with self.lock:
            f = self.cache.get(i)
            if f is not None: self.cache.move_to_end(i); return f
            f = self.cache[i] = self.pool.submit(self._get, i); self.fetched += 1
            while len(self.cache) > self.cap: self.cache.popitem(False)
        return f

    def _get(self, i):
        b = self.s(self.pre + self.sep.join(map(str, i)))
        if b is None: return None                            # a missing chunk is masked air
        a = np.frombuffer(self.codec.decode(b) if self.codec else b, self.dtype).reshape(self.chunks, order=self.order)
        return a if self.dtype == np.uint8 else (a >> (8 * (self.dtype.itemsize - 1))).astype(np.uint8)

    def box(self, lo, hi):
        """Dense uint8 block [lo, hi) read chunk by chunk; outside the volume, missing chunks and held-out ranges are 0."""
        out = np.zeros([b - a for a, b in zip(lo, hi)], np.uint8); C = self.chunks
        R = [range(max(0, a) // c, (min(b, n) - 1) // c + 1) if min(b, n) > max(0, a) else range(0) for a, b, c, n in zip(lo, hi, C, self.shape)]
        for i, f in [((x, y, z), self._chunk((x, y, z))) for x in R[0] for y in R[1] for z in R[2]]:
            a = f.result()
            if a is None: continue
            s = [(max(l, k * c), min(h, (k + 1) * c, n)) for l, h, k, c, n in zip(lo, hi, i, C, self.shape)]
            out[tuple(slice(p - l, q - l) for (p, q), l in zip(s, lo))] = a[tuple(slice(p - k * c, q - k * c) for (p, q), k, c in zip(s, i, C))]
        for a, b in self.hold:
            if a < hi[0] and b > lo[0]: out[max(0, a - lo[0]):max(0, b - lo[0])] = 0
        return out

    def sample(self, p, n, lay, ok):
        """Trilinear uint8 samples at p + k n for every k in lay. p, n [h, w, 3] = z, y, x in voxels of this level; ok [h, w] masks pixels."""
        from scipy.ndimage import map_coordinates
        out = np.zeros((len(lay),) + ok.shape, np.uint8)
        if not ok.any(): return out
        q = p[ok].T; d = n[ok].T; e = np.concatenate([q + d * lay[0], q + d * lay[-1]], 1); lo = np.floor(e.min(1)).astype(int); hi = np.ceil(e.max(1)).astype(int) + 2
        if np.prod((hi - lo).astype(float)) > 24e6 and max(ok.shape) > 8:            # a tile that jumps in space: cut it in four
            h, w = ok.shape[0] // 2 or 1, ok.shape[1] // 2 or 1
            for a in (slice(0, h), slice(h, None)):
                for b in (slice(0, w), slice(w, None)): out[:, a, b] = self.sample(p[a, b], n[a, b], lay, ok[a, b])
            return out
        B = self.box(lo, hi); q = q - lo[:, None].astype(np.float32); t = np.empty(q.shape[1], np.float32)
        for i, k in enumerate(lay): map_coordinates(B, q + d * k, order=1, mode='constant', prefilter=False, output=t); t += .5; out[i][ok] = t
        return out


def write_zarr(path, a, attrs=None, chunk=128):
    """uint8 [layers, h, w] -> zarr v2 with one level, the layout of the published surface volumes."""
    import numcodecs
    c = numcodecs.Blosc('zstd', 3, numcodecs.Blosc.SHUFFLE); d, h, w = a.shape; os.makedirs(f'{path}/0', exist_ok=True)
    json.dump({'zarr_format': 2}, open(f'{path}/.zgroup', 'w')); json.dump(attrs or {}, open(f'{path}/.zattrs', 'w'))
    json.dump(dict(zarr_format=2, shape=[d, h, w], chunks=[d, chunk, chunk], dtype='|u1', compressor=c.get_config(), fill_value=0, order='C', filters=None,
                   dimension_separator='/'), open(f'{path}/0/.zarray', 'w'))
    for i in range(0, h, chunk):
        for j in range(0, w, chunk):
            q = a[:, i:i + chunk, j:j + chunk]
            if not q.any(): continue
            p = np.zeros((d, chunk, chunk), np.uint8); p[:, :q.shape[1], :q.shape[2]] = q; f = f'{path}/0/0/{i // chunk}/{j // chunk}'
            os.makedirs(os.path.dirname(f), exist_ok=True); open(f, 'wb').write(c.encode(p))
