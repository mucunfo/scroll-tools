#!/usr/bin/env python3
"""Fits side by side: XY cut over the tomography (top) and one turn flattened (bottom).    needs matplotlib

    python bench/figure.py --ct VOLUME.zarr [--level 0] --xy X Y --z Z --turn W --out FIG.png 'as published=fit/PHerc0814' 'restack=out/PHerc0814'

X Y Z: corner and middle slice of a window of --size voxels and --height slices, in the voxels of the fit (one tifxyz per turn)."""
import argparse, os, sys
import numpy as np
from scipy import ndimage as ni
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from restacklib import io


def grids(folder, lo, hi, pad=40):
    """-> {turn: (P, ok)} cropped to the window"""
    out = {}
    for w, d in io.fit_folders(folder):
        P, _ = io.read_tifxyz(d); ok = (P > 0).all(-1) & (P > np.array(lo[::-1]) - pad).all(-1) & (P < np.array(hi[::-1]) + pad).all(-1)
        if ok.sum() > 20: r, c = np.flatnonzero(ok.any(1)), np.flatnonzero(ok.any(0)); s = slice(max(0, r[0] - 1), r[-1] + 2), slice(max(0, c[0] - 1), c[-1] + 2); out[w] = P[s], ok[s]
    return out


def cut(ax, G, z, color):
    """where each grid crosses slice z, column by column"""
    for w, (P, ok) in G.items():
        Z = np.where(ok, P[..., 2], np.nan); up = (Z[:-1] - z) * (Z[1:] - z) <= 0; k = np.where(up.any(0), up.argmax(0), -1); c = np.arange(P.shape[1]); r = np.maximum(k, 0); d = Z[r + 1, c] - Z[r, c]
        f = np.where(np.abs(d) > 1e-3, (z - Z[r, c]) / np.where(np.abs(d) > 1e-3, d, 1), 0)[:, None]; X = P[r, c] * (1 - f) + P[r + 1, c] * f; X[k < 0] = np.nan; ax.plot(X[:, 0], X[:, 1], color=color[w % 10], lw=1.1)


def surface(P, ok, ct, lo, step=1.5):
    """tomography on the turn, mean of 5 voxels along the normal; one pixel = step voxels"""
    q = np.nanmedian(np.linalg.norm(np.diff(P, axis=1), axis=-1)[ok[:, 1:] & ok[:, :-1]]); n = np.cross(np.gradient(P, axis=1), np.gradient(P, axis=0)); n /= np.maximum(np.linalg.norm(n, axis=-1, keepdims=True), 1e-6); core = ni.binary_erosion(ok, np.ones((3, 3)), border_value=1)
    if core.any(): i = ni.distance_transform_edt(~core, return_indices=True)[1]; n = n[i[0], i[1]]
    r, c = np.meshgrid(np.arange(0, P.shape[0] - 1, step / q), np.arange(0, P.shape[1] - 1, step / q), indexing='ij'); up = lambda A: np.stack([ni.map_coordinates(np.where(ok, A[..., j], 0).astype(np.float32), [r, c], order=1) for j in range(3)], -1); m = ni.map_coordinates(ok.astype(np.float32), [r, c], order=1) > .999; X, M = up(P), up(n); a = 0
    for d in range(-2, 3): v = (X + M * d)[..., ::-1] - lo; a = a + ni.map_coordinates(ct, np.moveaxis(v, -1, 0), order=1, cval=np.nan) / 5
    return np.where(m, a, np.nan)


if __name__ == '__main__':
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); a.add_argument('fit', nargs='+', help='NAME=FOLDER'); a.add_argument('--ct', required=True); a.add_argument('--level', type=int, default=0); a.add_argument('--xy', nargs=2, type=int, required=True); a.add_argument('--z', type=int, required=True); a.add_argument('--turn', type=int, required=True); a.add_argument('--size', type=int, default=448); a.add_argument('--height', type=int, default=384); a.add_argument('--um', type=float, default=9.6); a.add_argument('--title', default=''); a.add_argument('--out', required=True); a = a.parse_args()
    x, y, s, h = *a.xy, a.size, a.height; lo, hi = (a.z - h // 2, y, x), (a.z + h - h // 2, y + s, x + s); p = np.array([0, 40, 40]); ct = io.Zarr(a.ct, a.level).read(lo - p, hi + p).astype(np.float32); v0, v1 = np.percentile(ct[ct > 0], [2, 99.5]); col = plt.cm.tab10(np.arange(10)); F = [f.split('=', 1) for f in a.fit]
    fig, A = plt.subplots(2, len(F), figsize=(5.2 * len(F), 10.6), squeeze=False); G = [grids(d, lo, hi) for _, d in F]; S = [surface(*g[a.turn], ct, np.array(lo) - p) for g in G]; m = np.isfinite(S[0]); bar = 2000 / a.um      # 2 mm
    for i, (name, _) in enumerate(F):
        t, b = A[:, i]; t.imshow(ct[a.z - lo[0]], cmap='gray', vmin=v0, vmax=v1, extent=(x - 40.5, x + s + 39.5, y + s + 39.5, y - 40.5)); cut(t, G[i], a.z, col); t.set_xlim(x, x + s); t.set_ylim(y + s, y); t.set_title(name, fontsize=13)
        r, c = np.flatnonzero(np.isfinite(S[i]).any(1)), np.flatnonzero(np.isfinite(S[i]).any(0)); b.imshow(S[i][r[0]:r[-1] + 1, c[0]:c[-1] + 1], cmap='gray', vmin=v0, vmax=v1); b.plot([8, 8 + bar / 1.5], [r[-1] - r[0] - 6] * 2, color='C1', lw=3); b.set_title(f'turn {a.turn}, flattened (bar: 2 mm)', fontsize=11)
        for q in (t, b): q.set_xticks([]); q.set_yticks([])
    fig.suptitle(a.title, fontsize=12); fig.tight_layout(); fig.savefig(a.out, dpi=80)
