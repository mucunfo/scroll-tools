#!/usr/bin/env python3
"""One whole turn of a scroll on several meshes: flattened, and in a slice.    needs matplotlib

    python bench/whole_turn.py --ct VOLUME.zarr --um 9.362 --out FIG.jpg 'spiral fit=fit/PHerc0814' 'restack=out/PHerc0814'

Without --turn it takes the turn with the largest area in the FIRST mesh.  Top: the scan on that turn, one picture per mesh; the same pixel is the same node of the grid on each.  One pixel is one voxel of --level, and only
the chunks of the scan that the turn touches are downloaded, once (--cache).  Bottom: slice --z (default: the middle of the turn) with the turn drawn on it, then the window of --size voxels of that slice where the last
mesh moved the turn farthest from the first, with every turn in its colour and this one thicker.  Nothing is chosen by how well a mesh does."""
import argparse, concurrent.futures as cf, os, sys
import numpy as np
from scipy import ndimage as ni
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from restacklib import io
from figure import cut, grids


class Sparse:
    """trilinear values of a zarr at scattered points; keeps only the chunks it needs"""
    def __init__(self, path, level, cache):
        self.v, self.k, self.cache = io.Zarr(path, level), 2. ** level, cache; self.at, self.data = {}, []
        if cache: os.makedirs(cache, exist_ok=True)

    def chunk(self, i):
        f = self.cache and f'{self.cache}/{i[0]}_{i[1]}_{i[2]}.npy'
        if f and os.path.isfile(f): return np.load(f)
        lo = np.array(i) * self.v.chunks; d = self.v.read(lo, lo + self.v.chunks)
        if f: np.save(f'{f}.part.npy', d); os.replace(f'{f}.part.npy', f)
        return d

    def __call__(self, X):
        """X: (..., 3) z, y, x in voxels of level 0; nan stays nan"""
        s = X.shape[:-1]; X = X.reshape(-1, 3); ok = np.isfinite(X).all(1); q = (X[ok] + .5) / self.k - .5; b = np.floor(q).astype(np.int64); f = (q - b).astype(np.float32); c, n = np.array(self.v.chunks), np.array([-(-a // d) for a, d in zip(self.v.shape, self.v.chunks)]); out = np.zeros(len(q), np.float32)
        need = np.unique(np.concatenate([np.ravel_multi_index(((b + d) // c).T, n, mode='clip') for d in ((0, 0, 0), (1, 1, 1), (0, 0, 1), (0, 1, 0), (1, 0, 0), (0, 1, 1), (1, 0, 1), (1, 1, 0))])); new = [k for k in need if k not in self.at]
        with cf.ThreadPoolExecutor(8) as ex:
            for k, d in zip(new, ex.map(self.chunk, [tuple(int(j) for j in np.unravel_index(k, n)) for k in new])): self.at[k] = len(self.data); self.data.append(d)
        T = np.full(int(n.prod()), -1); T[list(self.at)] = list(self.at.values()); D = self.data
        for z in (0, 1):
            for y in (0, 1):
                for x in (0, 1):
                    p = b + (z, y, x); j = T[np.ravel_multi_index((p // c).T, n, mode='clip')]; r = p % c; w = np.abs(1 - z - f[:, 0]) * np.abs(1 - y - f[:, 1]) * np.abs(1 - x - f[:, 2]); o = np.argsort(j, kind='stable'); e = np.flatnonzero(np.diff(np.r_[-1, j[o]])); e = np.r_[e, len(o)]
                    for a, u in zip(e[:-1], e[1:]): i = o[a:u]; out[i] += w[i] * D[j[i[0]]][tuple(r[i].T)]
        V = np.full(len(X), np.nan, np.float32); V[ok] = out; return V.reshape(s)


def fine(P, ok, shape):
    """the same turn on a grid of that shape -> points and unit normals, z y x; nan where the mesh has a hole.  Same shape, same pixel, same node on every mesh."""
    P = np.where(ok[..., None], P, 0); w = ni.gaussian_filter(ok.astype(np.float32), 1.); S = np.stack([ni.gaussian_filter(P[..., j], 1.) for j in range(3)], -1) / np.maximum(w, 1e-6)[..., None]
    n = np.cross(np.gradient(S, axis=1), np.gradient(S, axis=0)); n /= np.maximum(np.linalg.norm(n, axis=-1, keepdims=True), 1e-6); r, c = np.meshgrid(*(np.linspace(0, a - 1, b) for a, b in zip(ok.shape, shape)), indexing='ij'); up = lambda A: np.stack([ni.map_coordinates(A[..., j].astype(np.float32), [r, c], order=1) for j in range(3)], -1)
    m = ni.map_coordinates(ok.astype(np.float32), [r, c], order=1) > .999; X, M = up(P), up(n); X[~m] = np.nan; return X[..., ::-1], M[..., ::-1]


def area(P, ok, um):
    q = ok[:-1, :-1] & ok[1:, :-1] & ok[:-1, 1:] & ok[1:, 1:]; return np.linalg.norm(np.cross(P[1:, :-1] - P[:-1, :-1], P[:-1, 1:] - P[:-1, :-1]), axis=-1)[q].sum() * (um * 1e-4) ** 2


if __name__ == '__main__':
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); a.add_argument('mesh', nargs='+', help='NAME=FOLDER'); a.add_argument('--ct', required=True); a.add_argument('--level', type=int, default=2); a.add_argument('--um', type=float, default=9.6); a.add_argument('--turn', type=int); a.add_argument('--z', type=int, help='default: the middle of the turn'); a.add_argument('--size', type=int, default=448); a.add_argument('--cache'); a.add_argument('--out', required=True); a = a.parse_args()
    F = [m.split('=', 1) for m in a.mesh]; L = [dict(io.fit_folders(d)) for _, d in F]; k = 2 ** a.level
    def load(d): P = io.read_tifxyz(d)[0].astype(np.float64); return P, (P > 0).all(-1)
    if a.turn is None: A = {w: area(*load(d), a.um) for w, d in L[0].items()}; a.turn = max(A, key=A.get); print(f'turn {a.turn} is the largest: {A[a.turn]:.1f} cm2; all turns {sum(A.values()):.0f} cm2')
    G = [load(l[a.turn]) for l in L]; ct = Sparse(a.ct, a.level, a.cache); P, ok = G[0]; q = np.nanmedian(np.linalg.norm(np.diff(P, axis=1), axis=-1)[ok[:, 1:] & ok[:, :-1]]); shape = [int((n - 1) * q / k) for n in ok.shape]; a.z = a.z or int((P[..., 2][ok].min() + P[..., 2][ok].max()) / 2); I = []
    for n, (P, ok) in enumerate(G):
        X, M = fine(P, ok, shape); I.append(sum(ct(X + M * d) for d in (-2, 0, 2)) / 3); D = X if n == 0 else D; print(f'{F[n][0]}: {area(P, ok, a.um):.1f} cm2, {len(ct.data)} chunks', flush=True)
    d = np.linalg.norm(X - D, axis=-1); d[~(np.abs(D[..., 0] - a.z) < k)] = np.nan; j = np.unravel_index(np.nanargmax(ni.generic_filter(np.nan_to_num(d), np.mean, (1, 25))), d.shape); y, x = (int(v) - a.size // 2 for v in D[j][1:]); print(f'slice {a.z}, window at x {x}, y {y}: the turn moved {d[j]:.0f} voxels there')
    m = np.isfinite(I[0]) | np.isfinite(I[-1]); r, c = np.flatnonzero(m.any(1)), np.flatnonzero(m.any(0)); r, c = slice(r[0], r[-1] + 1), slice(c[0], c[-1] + 1); v = np.nanpercentile(np.concatenate([i[r, c].ravel() for i in I]), [1, 99.7]); h, w = I[0][r, c].shape; col = plt.cm.tab10(np.arange(10)); e = w / (len(F) + 1)
    fig = plt.figure(figsize=(w / 200, (len(F) * (h + 60) + e + 60) / 200)); gs = fig.add_gridspec(len(F) + 1, 1, height_ratios=[h] * len(F) + [e]); g2 = gs[len(F)].subgridspec(1, len(F) + 1); T = [fig.add_subplot(gs[n]) for n in range(len(F))]; Z = [fig.add_subplot(g2[n]) for n in range(len(F) + 1)]
    for t, (name, _), i, g in zip(T, F, I, G): t.imshow(i[r, c], cmap='gray', vmin=v[0], vmax=v[1], aspect='auto', interpolation='antialiased'); t.set_title(f'{name}: turn {a.turn}, {area(*g, a.um):.1f} cm²', fontsize=11, loc='left'); t.plot([20, 20 + 1e4 / a.um / k], [h - 25] * 2, color='C1', lw=3); t.text(20, h - 40, '1 cm', color='C1', fontsize=9)
    s = io.Zarr(a.ct, a.level + 1); p = s.read((a.z // (2 * k), 0, 0), (a.z // (2 * k) + 1, *s.shape[1:]))[0]; big = p.shape[1] * 2 * k, p.shape[0] * 2 * k; Z[0].imshow(p, cmap='gray', vmax=np.percentile(p[p > 0], 99.7), extent=(0, big[0], big[1], 0))
    for (P, ok), o in zip((G[0], G[-1]), ('C1', 'C0')): cut(Z[0], {0: (P, ok)}, a.z, [o])
    y0, x0 = np.flatnonzero((p > 0).any(1)), np.flatnonzero((p > 0).any(0)); Z[0].set_xlim(x0[0] * 2 * k, x0[-1] * 2 * k); Z[0].set_ylim(y0[-1] * 2 * k, y0[0] * 2 * k); Z[0].add_patch(plt.Rectangle((x, y), a.size, a.size, fill=False, ec='r')); Z[0].set_title(f'slice {a.z}: turn {a.turn} on the {F[0][0]} (orange), {F[-1][0]} (blue)', fontsize=9, loc='left')
    p = io.Zarr(a.ct, 0).read((a.z, y, x), (a.z + 1, y + a.size, x + a.size))[0]
    for t, (name, d) in zip(Z[1:], F):
        t.imshow(p, cmap='gray', vmax=np.percentile(p, 99.7), extent=(x - .5, x + a.size - .5, y + a.size - .5, y - .5)); Q = grids(d, (a.z - 40, y, x), (a.z + 40, y + a.size, x + a.size)); cut(t, Q, a.z, col); cut(t, {n: g for n, g in Q.items() if n == a.turn}, a.z, ['r'] * 10); t.lines[-1].set_linewidth(3); t.set_xlim(x, x + a.size); t.set_ylim(y + a.size, y); t.set_title(f'{name}, inside the box: turn {a.turn} in red (bar: 1 mm)', fontsize=9, loc='left'); t.plot([x + 15, x + 15 + 1e3 / a.um], [y + a.size - 15] * 2, color='w', lw=4)
    for t in T + Z: t.set_xticks([]); t.set_yticks([])
    fig.tight_layout(pad=.4); fig.savefig(a.out, dpi=100, **(dict(pil_kwargs=dict(quality=80)) if a.out.endswith('jpg') else {}))
