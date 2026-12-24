"""Read small pieces of an OME-Zarr volume (local folder, http(s) or s3://) without downloading it."""

import collections
import concurrent.futures as cf
import json
import math
import os
import re
import threading
import time

import numpy as np

AGENT = {'User-Agent': 'scroll-tools'}
MAX_BOX = 24e6  # voxels held at once for one tile; a tile that spans more is cut in four


class Store:
    """Bytes of a file under a folder or a web address; None when it does not exist."""

    def __init__(self, root, threads=24):
        root = str(root).rstrip('/')
        if root.startswith('s3://'):
            bucket, _, key = root[5:].partition('/')
            root = f'https://{bucket}.s3.amazonaws.com/{key}'
        self.root = root
        self.web = root.startswith('http')
        self.bytes = 0
        if self.web:
            self.http = self._pool(root, threads)

    @staticmethod
    def _pool(root, threads):
        import urllib.request

        import urllib3

        host = re.sub(r'^https?://([^/]+).*', r'\1', root)
        proxy = None
        if not urllib.request.proxy_bypass(host):
            proxy = urllib.request.getproxies().get('https')
        follow = urllib3.Retry(
            5, connect=0, read=0, status=0, other=0, redirect=5
        )  # some hosts redirect to their storage
        options = dict(maxsize=threads, block=False, headers=AGENT, timeout=60, retries=follow)
        ca = os.environ.get('SSL_CERT_FILE') or os.environ.get('REQUESTS_CA_BUNDLE')
        if ca:
            options['ca_certs'] = ca
        return urllib3.ProxyManager(proxy, **options) if proxy else urllib3.PoolManager(**options)

    def __call__(self, name, tries=6):
        if not self.web:
            try:
                with open(os.path.join(self.root, name), 'rb') as f:
                    data = f.read()
            except FileNotFoundError:
                return None
            self.bytes += len(data)
            return data

        import urllib3

        error = None
        for i in range(tries):
            try:
                reply = self.http.request('GET', f'{self.root}/{name}')
            except urllib3.exceptions.HTTPError as e:
                error = e
            else:
                if reply.status == 200:
                    self.bytes += len(reply.data)
                    return reply.data
                if reply.status == 404:
                    return None
                error = f'HTTP {reply.status}'
                if reply.status in (401, 403):
                    break
            time.sleep(0.4 * 2**i)
        raise OSError(f'{self.root}/{name}: {error}')


class Volume:
    """One level of an OME-Zarr v2 pyramid. Chunks live in a memory cache shared by every sheet that crosses them.

    hold: optional [(z0, z1)] ranges, in voxels of this level, that are blanked as they are read, before any use
    (for people who keep test data apart).
    """

    def __init__(self, path, level=0, threads=24, cache_mb=800, hold=()):
        self.store = Store(path, threads)
        self.path = str(path)
        self.level = level
        self.hold = [(math.floor(a), math.ceil(b)) for a, b in hold]

        self.prefix = f'{level}/'
        meta = self.store(self.prefix + '.zarray')
        if meta is None:
            self.prefix = ''
            meta = self.store('.zarray')
        if meta is None:
            raise FileNotFoundError(f'{path}: no zarr v2 array at level {level}')
        meta = json.loads(meta)

        self.shape = tuple(meta['shape'])
        self.chunks = tuple(meta['chunks'])
        self.dtype = np.dtype(meta['dtype'])
        self.separator = meta.get('dimension_separator') or '.'
        self.order = meta['order']
        self.codec = None
        if meta['compressor']:
            import numcodecs

            self.codec = numcodecs.get_codec(meta['compressor'])
        if meta.get('filters'):
            raise ValueError('zarr filters are not supported')
        if len(self.shape) != 3 or self.dtype.kind != 'u':
            raise ValueError(f'expected a 3-D unsigned volume, got {self.shape} {self.dtype}')

        self.capacity = max(8, int(cache_mb * 2**20 / np.prod(self.chunks)))
        self.cache = collections.OrderedDict()
        self.lock = threading.Lock()
        self.pool = cf.ThreadPoolExecutor(threads)

    def _chunk(self, index):
        """Future of a chunk, from memory when it is there."""
        with self.lock:
            future = self.cache.get(index)
            if future is not None:
                self.cache.move_to_end(index)
                return future
            future = self.cache[index] = self.pool.submit(self._fetch, index)
            while len(self.cache) > self.capacity:
                self.cache.popitem(last=False)
        return future

    def _fetch(self, index):
        data = self.store(self.prefix + self.separator.join(map(str, index)))
        if data is None:
            return None  # a missing chunk is masked air
        if self.codec:
            data = self.codec.decode(data)
        a = np.frombuffer(data, self.dtype).reshape(self.chunks, order=self.order)
        return a if self.dtype == np.uint8 else (a >> (8 * (self.dtype.itemsize - 1))).astype(np.uint8)

    def box(self, lo, hi):
        """Dense uint8 block [lo, hi); outside the volume, missing chunks and held-out ranges are 0."""
        out = np.zeros([b - a for a, b in zip(lo, hi)], np.uint8)
        ranges = []
        for a, b, chunk, size in zip(lo, hi, self.chunks, self.shape):
            a, b = max(a, 0), min(b, size)
            ranges.append(range(a // chunk, (b - 1) // chunk + 1) if b > a else range(0))
        wanted = [(z, y, x) for z in ranges[0] for y in ranges[1] for x in ranges[2]]

        for index, future in [(i, self._chunk(i)) for i in wanted]:
            data = future.result()
            if data is None:
                continue
            target, source = [], []
            for a, b, i, chunk, size in zip(lo, hi, index, self.chunks, self.shape):
                first, last = max(a, i * chunk), min(b, (i + 1) * chunk, size)
                target.append(slice(first - a, last - a))
                source.append(slice(first - i * chunk, last - i * chunk))
            out[tuple(target)] = data[tuple(source)]

        for a, b in self.hold:
            if a < hi[0] and b > lo[0]:
                out[max(0, a - lo[0]) : max(0, b - lo[0])] = 0
        return out

    def sample(self, points, normals, layers, mask):
        """Trilinear uint8 samples at points + k normals, for every k in layers.

        points, normals: [h, w, 3] as z, y, x in voxels of this level. mask [h, w]: pixels to read.
        """
        from scipy.ndimage import map_coordinates

        out = np.zeros((len(layers),) + mask.shape, np.uint8)
        if not mask.any():
            return out
        p, n = points[mask].T, normals[mask].T
        ends = np.concatenate([p + n * layers[0], p + n * layers[-1]], 1)
        lo = np.floor(ends.min(1)).astype(int)
        hi = np.ceil(ends.max(1)).astype(int) + 2

        if np.prod((hi - lo).astype(float)) > MAX_BOX and max(mask.shape) > 8:  # a tile that jumps in space
            h, w = mask.shape[0] // 2 or 1, mask.shape[1] // 2 or 1
            for rows in (slice(0, h), slice(h, None)):
                for cols in (slice(0, w), slice(w, None)):
                    part = (rows, cols)
                    out[(slice(None),) + part] = self.sample(points[part], normals[part], layers, mask[part])
            return out

        block = self.box(lo, hi)
        p = p - lo[:, None].astype(np.float32)
        values = np.empty(p.shape[1], np.float32)
        for i, k in enumerate(layers):
            map_coordinates(block, p + n * k, order=1, mode='constant', prefilter=False, output=values)
            values += 0.5
            out[i][mask] = values
        return out


def write_zarr(path, stack, attrs=None, chunk=128):
    """uint8 [layers, h, w] -> zarr v2 with one level, the layout of the published surface volumes."""
    import numcodecs

    codec = numcodecs.Blosc('zstd', 3, numcodecs.Blosc.SHUFFLE)
    depth, height, width = stack.shape
    os.makedirs(f'{path}/0', exist_ok=True)
    meta = dict(
        zarr_format=2,
        shape=[depth, height, width],
        chunks=[depth, chunk, chunk],
        dtype='|u1',
        compressor=codec.get_config(),
        fill_value=0,
        order='C',
        filters=None,
        dimension_separator='/',
    )
    for name, content in (('.zgroup', {'zarr_format': 2}), ('.zattrs', attrs or {}), ('0/.zarray', meta)):
        with open(f'{path}/{name}', 'w') as f:
            json.dump(content, f)

    for row in range(0, height, chunk):
        for col in range(0, width, chunk):
            part = stack[:, row : row + chunk, col : col + chunk]
            if not part.any():
                continue
            full = np.zeros((depth, chunk, chunk), np.uint8)
            full[:, : part.shape[1], : part.shape[2]] = part
            name = f'{path}/0/0/{row // chunk}/{col // chunk}'
            os.makedirs(os.path.dirname(name), exist_ok=True)
            with open(name, 'wb') as f:
                f.write(codec.encode(full))
