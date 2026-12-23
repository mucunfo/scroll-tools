"""tifxyz sheets: load, orient, flatten, and render the flattened layer stack."""
import json, os
import numpy as np
from scipy import ndimage as ni
from vol import Store


def load(path):
    """-> P [h, w, 3] = x, y, z in voxels; valid mask; step = voxels between neighbouring grid points."""
    import io, tifffile
    s = Store(path); xyz = []
    for c in 'xyz':
        b = s(f'{c}.tif')
        if b is None: raise FileNotFoundError(f'{path}: not a tifxyz folder ({c}.tif is missing)')
        xyz.append(tifffile.imread(io.BytesIO(b)))
    P = np.stack(xyz, -1).astype(np.float32); ok = np.isfinite(P).all(-1) & (P > 0).all(-1); m = json.loads(s('meta.json') or b'{}')
    sc = m.get('scale', .05); sc = sc[0] if isinstance(sc, (list, tuple)) else sc
    return P, ok, 1 / float(sc)


def save(path, P, ok, step, name, um=None):
    import tifffile
    os.makedirs(path, exist_ok=True); Q = np.where(ok[..., None], P, -1).astype(np.float32); q = Q[ok]
    for k, c in enumerate('xyz'): tifffile.imwrite(f'{path}/{c}.tif', Q[..., k], compression='zlib')
    m = {'format': 'tifxyz', 'type': 'seg', 'uuid': name, 'scale': [1 / step, 1 / step], 'bbox': [q.min(0).tolist(), q.max(0).tolist()]}
    if um: m['area_cm2'] = area(P, ok) * (um * 1e-4) ** 2
    json.dump(m, open(f'{path}/meta.json', 'w'), indent=1)


def quads(ok): return ok[:-1, :-1] & ok[1:, :-1] & ok[:-1, 1:] & ok[1:, 1:]


def area(P, ok):
    """voxel^2"""
    a, b, c, d = P[:-1, :-1], P[:-1, 1:], P[1:, :-1], P[1:, 1:]
    return float(((np.linalg.norm(np.cross(b - a, c - a), axis=-1) + np.linalg.norm(np.cross(b - d, c - d), axis=-1)) / 2)[quads(ok)].sum())


def stretch(P, ok, step):
    """Singular values of the flat -> space map per cell, as ratios to the nominal step: 1 and 1 = no distortion."""
    u = (P[:-1, 1:] - P[:-1, :-1] + P[1:, 1:] - P[1:, :-1]) / (2 * step); v = (P[1:, :-1] - P[:-1, :-1] + P[1:, 1:] - P[:-1, 1:]) / (2 * step); q = quads(ok)
    a, b, c = (u * u).sum(-1)[q], (u * v).sum(-1)[q], (v * v).sum(-1)[q]; t = (a + c) / 2; d = np.sqrt(((a - c) / 2) ** 2 + b * b)
    return np.sqrt(np.maximum(t - d, 0)), np.sqrt(t + d)


def flatten(P, ok, step, axis=2, iters=30):
    """As-rigid-as-possible flattening, then resampling on a square grid whose rows run around the scroll and whose columns follow
    the scroll axis (`axis` 2 = z). Returns (P, ok, step). Handedness is kept, so writing never gets mirrored here."""
    from scipy.sparse import coo_matrix, diags
    from scipy.sparse.linalg import splu
    lb, n = ni.label(quads(ok))
    if n == 0: raise ValueError('the sheet has no complete cell')
    if n > 1: lb = lb == 1 + np.argmax(np.bincount(lb.ravel())[1:])                       # one connected piece
    q = np.argwhere(lb); h, w = ok.shape; I = lambda di, dj: (q[:, 0] + di) * w + q[:, 1] + dj
    a, b, c, d = I(0, 0), I(0, 1), I(1, 0), I(1, 1); T = np.r_[np.c_[a, b, d], np.c_[a, d, c], np.c_[a, b, c], np.c_[b, d, c]]   # both diagonals
    used, T = np.unique(T, return_inverse=True); T = T.reshape(-1, 3); X = P.reshape(-1, 3)[used].astype(float) / step; N = len(X)
    e1 = X[T[:, 1]] - X[T[:, 0]]; e2 = X[T[:, 2]] - X[T[:, 0]]; l1 = np.maximum(np.linalg.norm(e1, axis=1), 1e-6)
    x2 = (e1 * e2).sum(1) / l1; y2 = np.linalg.norm(np.cross(e1, e2), axis=1) / l1; Z = np.zeros(len(T))
    L = np.stack([np.c_[Z, Z], np.c_[l1, Z], np.c_[x2, y2]], 1)                            # each triangle laid flat, orientation kept
    E = [(1, 2, 0), (2, 0, 1), (0, 1, 2)]; W = []
    for i, j, k in E:
        u, v = L[:, i] - L[:, k], L[:, j] - L[:, k]; W.append(np.clip((u * v).sum(1) / np.maximum(np.abs(u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0]), 1e-3), .02, 20))
    r = np.concatenate([T[:, i] for i, j, k in E]); s = np.concatenate([T[:, j] for i, j, k in E]); ww = np.concatenate(W)
    A = coo_matrix((ww, (r, s)), (N, N)); A = (A + A.T).tocsr(); K = diags(np.asarray(A.sum(1)).ravel() + 1e-9) - A; F = splu(K.tocsc())
    U = np.c_[used % w, used // w].astype(float)
    for _ in range(iters):
        M = np.zeros((len(T), 2, 2))
        for (i, j, k), wt in zip(E, W): M += wt[:, None, None] * ((U[T[:, i]] - U[T[:, j]])[:, :, None] * (L[:, i] - L[:, j])[:, None, :])
        t = np.arctan2(M[:, 1, 0] - M[:, 0, 1], M[:, 0, 0] + M[:, 1, 1]); co, si = np.cos(t), np.sin(t); B = np.zeros((N, 2))
        for (i, j, k), wt in zip(E, W):
            dl = L[:, i] - L[:, j]; f = wt[:, None] * np.c_[co * dl[:, 0] - si * dl[:, 1], si * dl[:, 0] + co * dl[:, 1]]
            np.add.at(B, T[:, i], f); np.add.at(B, T[:, j], -f)
        V = F.solve(B); V -= V.mean(0); done = np.abs(V - (U - U.mean(0))).max() < 1e-3; U = V
        if done: break
    G = np.linalg.lstsq(np.c_[U, np.ones(N)], X[:, axis], rcond=None)[0][:2]; t = np.arctan2(G[0], G[1]); R = np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]])
    U = U @ R.T; U -= U.min(0)                                                              # scroll axis -> +rows
    Q, hit = _resample(U, X, T, np.ceil(U.max(0)).astype(int) + 1)
    return (Q * step).astype(np.float32), hit, step


def _resample(U, X, T, size):
    """Barycentric interpolation of X over the flat triangles T on the integer grid."""
    w, h = size; Q = np.zeros((h, w, 3)); hit = np.zeros((h, w), bool)
    a, b, c = U[T[:, 0]], U[T[:, 1]], U[T[:, 2]]; D = (b[:, 0] - a[:, 0]) * (c[:, 1] - a[:, 1]) - (b[:, 1] - a[:, 1]) * (c[:, 0] - a[:, 0]); k = np.abs(D) > 1e-9
    a, b, c, D, T = a[k], b[k], c[k], D[k], T[k]; lo = np.floor(np.minimum(np.minimum(a, b), c)).astype(int); r = int((np.ceil(np.maximum(np.maximum(a, b), c)).astype(int) - lo).max()) + 1
    for i in range(min(r, 8)):
        for j in range(min(r, 8)):
            g = lo + (i, j); p = g - a; v = (p[:, 0] * (c[:, 1] - a[:, 1]) - p[:, 1] * (c[:, 0] - a[:, 0])) / D; u = ((b[:, 0] - a[:, 0]) * p[:, 1] - (b[:, 1] - a[:, 1]) * p[:, 0]) / D
            m = (v >= -1e-6) & (u >= -1e-6) & (u + v <= 1 + 1e-6) & (g[:, 0] < w) & (g[:, 1] < h)
            Q[g[m, 1], g[m, 0]] = (1 - u - v)[m, None] * X[T[m, 0]] + v[m, None] * X[T[m, 1]] + u[m, None] * X[T[m, 2]]; hit[g[m, 1], g[m, 0]] = True
    return Q, hit


def normals(P, ok):
    """Unit normal of the grid, d(row) x d(column), from the valid neighbours only. Layers of the published surface volumes go up this way."""
    def diff(ax):
        a = np.zeros(P.shape, np.float64); f = [slice(None)] * 2; g = [slice(None)] * 2; f[ax] = slice(0, -1); g[ax] = slice(1, None); f, g = tuple(f), tuple(g)
        d = np.where((ok[f] & ok[g])[..., None], P[g].astype(np.float64) - P[f], 0); a[f] += d; a[g] += d; return a
    n = np.cross(diff(0), diff(1)); k = np.linalg.norm(n, axis=-1, keepdims=True); return np.where(k > 1e-9, n / np.maximum(k, 1e-9), 0).astype(np.float32)


def render(P, ok, step, vol, half=16, offset=None, tile=128, roi=None, flip=False):
    """Layer stack uint8 [2*half+1, H, W] at one pixel per voxel, and the pixel mask. Layer half + k is k voxels along the normal.
    offset: None, a number, or a grid [h, w] of voxels to move the surface along its normal first."""
    n = -normals(P, ok) if flip else normals(P, ok); F = P; h, w = ok.shape; q = quads(ok); H, W = int(round(h * step)), int(round(w * step))
    r0, r1, c0, c1 = roi or (0, H, 0, W); r1, c1 = min(r1, H), min(c1, W); out = np.zeros((2 * half + 1, r1 - r0, c1 - c0), np.uint8); mask = np.zeros(out.shape[1:], bool)
    if offset is not None: F = F + n * (offset[..., None] if np.ndim(offset) else np.float32(offset))
    lay = np.arange(-half, half + 1, dtype=np.float32)
    for y in range(r0, r1, tile):
        for x in range(c0, c1, tile):
            gy = (np.arange(y, min(y + tile, r1)) + .5) / step; gx = (np.arange(x, min(x + tile, c1)) + .5) / step      # pixel centres
            iy = np.minimum(gy.astype(int), h - 2); ix = np.minimum(gx.astype(int), w - 2); m = q[iy][:, ix] & (gy <= h - 1)[:, None] & (gx <= w - 1)[None]
            if not m.any(): continue
            fy = (gy - iy)[:, None, None].astype(np.float32); fx = (gx - ix)[None, :, None].astype(np.float32)
            bl = lambda A: (A[iy][:, ix] * (1 - fx) + A[iy][:, ix + 1] * fx) * (1 - fy) + (A[iy + 1][:, ix] * (1 - fx) + A[iy + 1][:, ix + 1] * fx) * fy
            p, nn = bl(F), bl(n); nn /= np.maximum(np.linalg.norm(nn, axis=-1, keepdims=True), 1e-6)
            out[:, y - r0:y - r0 + len(gy), x - c0:x - c0 + len(gx)] = vol.sample(p[..., ::-1], nn[..., ::-1], lay, m); mask[y - r0:y - r0 + len(gy), x - c0:x - c0 + len(gx)] = m
    return out, mask
