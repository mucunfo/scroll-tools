"""Minimal I/O for sheet-snap: tifxyz surfaces and partial reads of OME-Zarr volumes (local path, https:// or s3://).

Only what the tool needs: Zarr v2 arrays, uint8/uint16, any numcodecs codec, chunks fetched on demand and in parallel.
A missing chunk is masked air and reads as the fill value, as the Zarr v2 spec says.
"""
from __future__ import annotations
import collections, concurrent.futures as cf, http.client, json, os, re, threading, time, urllib.error, urllib.parse, urllib.request
import numpy as np

UA = {"User-Agent": "sheet-snap"}


def _http(url, tries=5):
    err = None
    for i in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=60) as r:
                return r.read()
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return None
            err = e
            if e.code in (401, 403):
                break
        except (OSError, http.client.HTTPException) as e:      # the second one: a body cut short
            err = e
        time.sleep(0.5 * 2**i)
    raise OSError(f"{url}: {err}")


class Store:
    """bytes of an object under a root, None when it does not exist"""

    def __init__(self, root):
        root = root.rstrip("/")
        if root.startswith("s3://"):
            b, _, k = root[5:].partition("/")
            root = f"https://{b}.s3.amazonaws.com/{urllib.parse.quote(k)}"
        self.root, self.remote = root, root.startswith("http")

    def get(self, key):
        p = f"{self.root}/{key}"
        if self.remote:
            return _http(p)
        try:
            with open(p, "rb") as f:
                return f.read()
        except FileNotFoundError:
            return None


class Level:
    """one resolution level of an OME-Zarr, read as a cloud of points; chunks are cached (LRU, bounded)"""

    def __init__(self, path, level=0, cache_mb=768, threads=16):
        self.store = Store(path)
        m = self.store.get(f"{level}/.zarray")
        self.pre = f"{level}/"
        if m is None:
            m, self.pre = self.store.get(".zarray"), ""
        if m is None:
            raise FileNotFoundError(f"no Zarr v2 array at {path} level {level}")
        m = json.loads(m)
        if m.get("filters"):
            raise ValueError("Zarr filters are not supported")
        self.shape, self.chunks = tuple(m["shape"]), tuple(m["chunks"])
        self.dtype, self.order = np.dtype(m["dtype"]), m["order"]
        self.fill = m["fill_value"] or 0
        self.sep = m.get("dimension_separator") or "."
        self.codec = None
        if m["compressor"]:
            import numcodecs
            self.codec = numcodecs.get_codec(m["compressor"])
        self.cache, self.lock = collections.OrderedDict(), threading.Lock()
        self.cap = max(8, int(cache_mb * 2**20 / (np.prod(self.chunks) * self.dtype.itemsize)))
        self.pool = cf.ThreadPoolExecutor(threads)
        self.bytes = self.fetched = 0

    def _chunk(self, k):
        with self.lock:
            if k in self.cache:
                self.cache.move_to_end(k)
                return self.cache[k]
        b = self.store.get(self.pre + self.sep.join(map(str, k)))
        c = None
        if b is not None:
            self.bytes += len(b)
            c = np.frombuffer(self.codec.decode(b) if self.codec else b, self.dtype).reshape(self.chunks, order=self.order)
        self.fetched += 1
        with self.lock:
            self.cache[k] = c
            while len(self.cache) > self.cap:
                self.cache.popitem(last=False)
        return c

    def read(self, lo, hi):
        """dense box [lo, hi) in zyx; outside the volume = fill"""
        lo, hi = np.asarray(lo, int), np.asarray(hi, int)
        out = np.full(hi - lo, self.fill, self.dtype)
        c = np.array(self.chunks)
        a = np.maximum(lo, 0) // c
        b = (np.minimum(hi, self.shape) - 1) // c + 1
        if (b <= a).any():
            return out
        keys = [(i, j, k) for i in range(a[0], b[0]) for j in range(a[1], b[1]) for k in range(a[2], b[2])]
        for key, q in zip(keys, self.pool.map(self._chunk, keys)):
            if q is None:
                continue
            o = np.array(key) * c
            s, e = np.maximum(lo, o), np.minimum(np.minimum(hi, o + c), self.shape)
            out[tuple(slice(x - y, z - y) for x, y, z in zip(s, lo, e))] = q[tuple(slice(x - y, z - y) for x, y, z in zip(s, o, e))]
        return out


def voxel_um(path):
    """voxel size of level 0: OME-NGFF metadata if it carries micrometres, else the '-9.362um-' in the name"""
    m = re.search(r"-(\d+(?:\.\d+)?)um", path)
    if m:
        return float(m.group(1))
    b = Store(path).get(".zattrs")
    try:
        ms = json.loads(b)["multiscales"][0]
        s = ms["datasets"][0]["coordinateTransformations"][0]["scale"][-1]
        if ms["axes"][-1].get("unit", "").startswith("micro") and s > 0.05:
            return float(s)
    except Exception:
        pass
    return None


def read_tifxyz(path):
    """-> P (h, w, 3) float32 in zyx, valid (h, w), meta"""
    import io, tifffile
    st = Store(path)
    a = []
    for c in "zyx":
        b = st.get(f"{c}.tif")
        if b is None:
            raise FileNotFoundError(f"{path}/{c}.tif")
        a.append(tifffile.imread(io.BytesIO(b)).astype(np.float32))
    P = np.stack(a, -1)
    ok = np.isfinite(P).all(-1) & (P > 0).all(-1)
    b = st.get("mask.tif")
    if b is not None:
        k = tifffile.imread(io.BytesIO(b))
        k = k[..., 0] if k.ndim == 3 else k
        if k.shape[0] % ok.shape[0] == 0 and k.shape[1] % ok.shape[1] == 0:
            ok &= k[:: k.shape[0] // ok.shape[0], :: k.shape[1] // ok.shape[1]] > 0
    b = st.get("meta.json")
    return np.where(ok[..., None], P, 0), ok, json.loads(b) if b else {}


def write_tifxyz(path, P, ok, step, meta, channels):
    """P zyx in level-0 voxels; invalid vertices are -1; extra channels are 2-D arrays of the same shape"""
    import tifffile
    os.makedirs(path, exist_ok=True)
    Q = np.where(ok[..., None], P, -1).astype(np.float32)
    for i, c in enumerate("zyx"):
        tifffile.imwrite(f"{path}/{c}.tif", Q[..., i], compression="zlib")
    for k, a in channels.items():
        tifffile.imwrite(f"{path}/{k}.tif", a, compression="zlib")
    q = P[ok][:, ::-1] if ok.any() else np.zeros((1, 3))
    m = {k: v for k, v in meta.items() if k not in ("bbox", "scale", "area_vx2", "area_cm2")}
    m.update(format="tifxyz", type="seg", uuid=os.path.basename(path.rstrip("/")), scale=[1 / step, 1 / step],
             bbox=[q.min(0).tolist(), q.max(0).tolist()], extra_channels=sorted(channels))
    with open(f"{path}/meta.json", "w") as f:
        json.dump(m, f, indent=1)
