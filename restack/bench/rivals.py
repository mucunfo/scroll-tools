#!/usr/bin/env python3
"""The two point-by-point repairs restack is compared with, on the same mesh nodes.

    python bench/rivals.py --fit FIT --pred PREDICTION.zarr --z 4480 4864 --out OUT        -> OUT/snap  OUT/snap_unstack

snap          every node alone goes to the nearest predicted sheet along its normal, 16 voxels at most, then a 5 x 5 median filter
snap_unstack  after that, of two turns closer than 3 voxels one goes back towards the room between its neighbours (our reading of the usual stacking repair)
Same prediction, same mesh density as restack.  One tifxyz per turn comes out, for a one-grid fit too."""
import argparse, os, sys
import numpy as np
from scipy import ndimage as ni
from scipy.spatial import cKDTree
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from restacklib import core as C, fit as F, io, native as N, run


def snap(S, grids, reach=16., med=5):
    t = cKDTree(S['c']); out = []
    for g in grids:
        ok = g['ok']; p, n = g['P0'][ok][:, ::-1], g['N'][ok][:, ::-1]; best = np.full(len(p), np.nan)
        for a in range(0, len(p), 100000):
            q, m = p[a:a + 100000], n[a:a + 100000]; _, j = t.query(q, k=16, distance_upper_bound=reach + 8, workers=2); f = j < len(S['c']); j = np.minimum(j, len(S['c']) - 1); v = S['c'][j] - q[:, None]; s = (v * m[:, None]).sum(-1); lat = np.sqrt(np.maximum((v ** 2).sum(-1) - s ** 2, 0)); sn = S['n'][j] / 127.
            dot = (sn * m[:, None]).sum(-1); s = (v * sn).sum(-1) / np.where(np.abs(dot) > .5, dot, np.nan); c = np.where(~f | (lat > 9) | ~(np.abs(s) <= reach), 1e9, np.abs(s)); b = c.argmin(1); r = np.arange(len(q)); best[a:a + len(q)] = np.where(c[r, b] < 1e8, s[r, b], np.nan)
        s = np.zeros(ok.shape, np.float32); s[ok] = np.nan_to_num(best); out.append(np.where(ok, ni.median_filter(s, med), 0)[ok])
    return np.concatenate(out)


def unstack(X, M, psi, s, gmin=4., rounds=3):
    w = np.arange(len(s))
    for _ in range(rounds):
        P = (X + M * s[:, None]).astype(np.float32); a, b = N.gap(P, M, psi, w, 1), N.gap(P, M, psi, w, -1); a, b = np.where(np.isfinite(a), a, 99), np.where(np.isfinite(b), b, 99); q = (a < 3) | (b < 3)
        if not q.any(): break
        s = s + np.where(q, .6 * np.where(a < 3, np.where(b < 3, (a - b) / 2, np.maximum(a - gmin, -np.maximum(b - gmin, 0))), np.where(b < 3, np.minimum(gmin - b, np.maximum(a - gmin, 0)), 0)), 0)
    return s


if __name__ == '__main__':
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); a.add_argument('--fit', required=True); a.add_argument('--pred', required=True); a.add_argument('--z', nargs=2, type=int, required=True); a.add_argument('--out', required=True); a.add_argument('--work', help='the --work folder of a restack run on the same slices: its blocks are used again'); a.add_argument('--hand', type=int, choices=(1, -1)); a.add_argument('--umbilicus'); a = a.parse_args()
    frame = F.Frame(a.fit, F.Axis.load(a.umbilicus) if a.umbilicus else None, a.hand); fit = F.load(frame, *a.z); vol = io.Zarr(a.pred); S = C.pieces(vol.read, fit, *a.z, cache=run.folder(a.work, frame, vol) if a.work else None); m = len(S['tile'])
    G = C.seat(S, dict(strain=np.ones(m), K=np.zeros(len(S['c']), int), off=0.), fit, gmin=-99., verbose=False); X, M, psi = C.nodes([{k: v for k, v in g.items() if k != 'P'} for g in G]); s = snap(S, G)      # no papyrus given to seat: the fit itself, on the finer grid
    for name, v in (('snap', s), ('snap_unstack', unstack(X, M, psi, s))):
        p = 0
        for g, h in zip(fit['grids'], G):
            n = int(h['ok'].sum()); d = np.zeros(h['ok'].shape, np.float32); d[h['ok']] = v[p:p + n]; p += n; P = np.where(h['ok'][..., None], h['P0'] + h['N'] * d[..., None], -1); w = g['w']
            if w is None: c = slice(g['core'][0] * h['f'], g['core'][1] * h['f'] + 1); P = P[:, c]; w = int(np.floor(np.median(h['psi'][:, c][h['ok'][:, c]]))) if h['ok'][:, c].any() else None      # one turn of a one-grid fit, without the columns it shares with the next
            if w is not None: io.write_tifxyz(f'{a.out}/{name}/w{w:03d}', P, dict(winding=w, scale=[h['f'] / g['step']] * 2))
