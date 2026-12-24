#!/usr/bin/env python3
"""How much of a reference surface does a spiral fit carry on ONE turn?

    python bench/score.py --ref SEGMENTS --z 3712 4096 FIT [FIT ...]        e.g. the fit before and after restack

SEGMENTS: folder with published tifxyz segments, in the voxels of the fit (bench/fetch_segments.py).  A piece is a connected part of a segment.  The turn of the fit that
carries most of a piece is the turn of that piece; only points within 3 voxels of that one turn count.  All reference points stay in the denominator.

own3     share of all reference points within 3 voxels of the turn their piece follows (the score)
any3     ... of any turn: what a point-by-point measure would say
pure     share of points whose nearest turn is the turn of their piece
chance   own3 after every piece is pushed 0 to 40 voxels along the normal of the fit: what a random surface scores
stacked  share of mesh nodes less than 3 voxels from the next turn"""
import argparse, json, os, sys
import numpy as np
from scipy import ndimage as ni, sparse as sp
from scipy.sparse.csgraph import breadth_first_order
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from restacklib import fit as F, io, native as N


def regular(P, ok, step, tol=.35):
    """drop crumpled grid: both edges at a node must have about the nominal length"""
    k = ok.copy()
    for ax in (0, 1):
        d = np.linalg.norm(np.diff(P, axis=ax), axis=-1); g = np.abs(d / step - 1) < tol; a = np.ones(ok.shape, bool); s = [slice(None)] * 2; s[ax] = slice(0, -1); a[tuple(s)] &= g; s[ax] = slice(1, None); b = np.ones(ok.shape, bool); b[tuple(s)] &= g; k &= a & b
    return k


def pieces(folder, z0, z1, fit, want=10.):
    """-> points z, y, x; piece; whole turns made along the piece"""
    X, I, T, n = [], [], [], 0
    for _, d in io.fit_folders(folder):
        P = io.read_tifxyz(d)[0]; ok = (P > 0).all(-1); e = np.linalg.norm(np.diff(P, axis=1), axis=-1)[ok[:, 1:] & ok[:, :-1]]
        if len(e) < 50: continue
        k = max(1, round(20 / np.median(e))); Q, o = P[::k, ::k], ok[::k, ::k]; st = float(np.median(e)) * k; o = regular(Q, o, st); k = max(1, round(want / st)); Q, o = Q[::k, ::k], o[::k, ::k]; o = o & (Q[..., 2] >= z0) & (Q[..., 2] < z1)
        if not o.any(): continue
        q = Q[o][:, ::-1].astype(np.float32); a = F.angle(fit, q); id = np.full(o.shape, -1); id[o] = np.arange(len(q)); E = [np.stack([u, v])[:, (u >= 0) & (v >= 0)] for u, v in ((id[:-1], id[1:]), (id[:, :-1], id[:, 1:]))]; E = np.concatenate(E, 1); g = sp.coo_matrix((np.ones(E.shape[1]), E), (len(q),) * 2).tocsr(); left = np.ones(len(q), bool)
        for r in range(len(q)):
            if not left[r]: continue
            w, p = breadth_first_order(g, r, directed=False); left[w] = False
            if len(w) < 20: continue
            t = {r: float(a[r])}
            for z in w[1:]: s = a[z] - a[p[z]]; t[z] = t[p[z]] + s - np.rint(s)
            X.append(q[w]); I.append(np.full(len(w), n)); T.append(np.rint(np.array([t[z] for z in w]) - a[w]).astype(int)); n += 1
    if not X: raise SystemExit('score: no reference surface in these slices')
    return np.concatenate(X), np.concatenate(I), np.concatenate(T)


def own(M, fit, x, i, t):
    fx = F.angle(fit, x); _, d, k = N.phase(*M, x, fx, radius=48.); K = np.where(k >= 0, np.rint(M[2][np.maximum(k, 0)] - fx) - t, -9999).astype(int); ok = K > -9999; main = np.full(i.max() + 1, -9999); u, c = np.unique(np.c_[i[ok], K[ok]], axis=0, return_counts=True); o = np.lexsort((c, u[:, 0])); main[u[o, 0]] = u[o, 1]
    s, lat, _ = N.locate(*M, x, (main[i] + t + fx).astype(np.float32), rmax=48.); return (np.abs(s) <= 3) & (lat < 14), np.abs(d) <= 3, (K == main[i])[ok]


if __name__ == '__main__':
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); a.add_argument('fit', nargs='+'); a.add_argument('--ref', required=True); a.add_argument('--z', nargs=2, type=int, required=True); a.add_argument('--umbilicus'); a.add_argument('--hand', type=int, choices=(1, -1), help='as in restack.py; default: what a restack output among the fits was made with, or read from the first fit'); a = a.parse_args(); ax = F.Axis.load(a.umbilicus) if a.umbilicus else None; ref = None
    hand = a.hand or next((json.load(open(f'{d}/report.json'))['hand'] for d in a.fit if os.path.isfile(f'{d}/report.json')), None)
    for d in a.fit:
        f = F.load(F.Frame(d, ax, hand), *a.z); ax, hand = f['axis'], f['hand']; M = f['pos'], f['nor'], f['psi']
        if ref is None: ref = pieces(a.ref, *a.z, f); x, i, t = ref; g = np.random.default_rng(0); far = g.uniform(-40, 40, i.max() + 1)[i][:, None]; k = N.phase(*M, x, F.angle(f, x))[2]; y = (x + far * np.where(k[:, None] >= 0, M[1][np.maximum(k, 0)], 0)).astype(np.float32); print(f'{len(x)} points, {i.max() + 1} pieces')
        h, n, p = own(M, f, x, i, t); gap = N.gap(*M, np.arange(0, len(M[0]), 7), 1); print(f'{d}: own3 {h.mean():.3f}  any3 {n.mean():.3f}  pure {p.mean():.3f}  chance {own(M, f, y, i, t)[0].mean():.3f}  stacked {np.nanmean(gap < 3):.3f}', flush=True)
