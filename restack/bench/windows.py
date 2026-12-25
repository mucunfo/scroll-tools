#!/usr/bin/env python3
"""bench/score.py over a whole scroll: window after window, then all of them together.

    python bench/windows.py --ref PATCHES --umbilicus AXIS.json --windows 4096 4352 4352 4608 --out windows.json fit=FIT snap=DIR restack=DIR

--windows takes pairs of slices.  The ruler, its 3 voxels and its rule for the turn of a piece are those of bench/score.py, applied inside every window.
A window that is finished is kept in OUT.parts, so a run that was stopped goes on; several runs may share the work (--part K N: every Nth window from K).
The interval of a total draws whole reference surfaces again (a patch counts once, however many windows it crosses); the interval over windows draws windows again."""
import argparse, json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [os.path.dirname(HERE), HERE]
from restacklib import fit as F, io, native as N
import score as S


def boxes(folder):
    """slices every reference surface touches, kept next to them: [(folder, first, last)]"""
    f = f'{folder}/boxes.json'
    if os.path.isfile(f): return json.load(open(f))
    out = []
    for _, d in io.fit_folders(folder):
        z = io.read_grid(f'{d}/z.tif'); k = z > 0
        if k.any(): out.append((os.path.basename(d), float(z[k].min()), float(z[k].max())))
    json.dump(out, open(f + f'.{os.getpid()}', 'w')); os.replace(f + f'.{os.getpid()}', f); return out


def reference(folder, B, z0, z1, fit):
    """points, piece, whole turns along the piece, surface; the pieces of score.py, one surface at a time"""
    X, I, T, U, n = [], [], [], [], 0
    for j, (d, a, b) in enumerate(B):
        if b < z0 or a >= z1: continue
        try: x, i, t = S.pieces(f'{folder}/{d}', z0, z1, fit)
        except SystemExit: continue
        X.append(x); I.append(i + n); T.append(t); U.append(np.full(len(x), j, np.int32)); n += i.max() + 1
    return [np.concatenate(v) for v in (X, I, T, U)] if X else None


def window(a, B, z0, z1, axis, frames):
    ref, out, hits = None, {}, {}
    for name, frame in frames.items():
        f = F.load(frame, z0, z1); M = f['pos'], f['nor'], f['psi']
        if ref is None:
            ref = reference(a.ref, B, z0, z1, f)
            if ref is None: return None
            x, i, t, u = ref; far = np.random.default_rng(0).uniform(-40, 40, i.max() + 1)[i][:, None]; k = N.phase(*M, x, F.angle(f, x))[2]; y = (x + far * np.where(k[:, None] >= 0, M[1][np.maximum(k, 0)], 0)).astype(np.float32)
        hits[name], near, _ = S.own(M, f, x, i, t); gap = N.gap(*M, np.arange(0, len(M[0]), 7), 1); out[name] = dict(any3=float(near.mean()), chance=float(S.own(M, f, y, i, t)[0].mean()), stacked=float(np.nanmean(gap < 3)), nodes=len(M[0])); del f, M
    return dict(surface=u, radius=np.hypot(*(x[:, [2, 1]] - axis(x[:, 0])).T).astype(np.float32), z=x[:, 0], info=json.dumps(out), **{'hit_' + n: h for n, h in hits.items()})


def again(num, den, group, rounds=2000):
    """95% interval of sum(num) / sum(den) when whole groups are drawn again"""
    n = group.max() + 1; s, c = np.bincount(group, num, n), np.bincount(group, den, n); k = np.flatnonzero(c > 0); s, c = s[k], c[k]; g = np.random.default_rng(0); r = []
    for _ in range(rounds): w = np.bincount(g.integers(len(k), size=len(k)), minlength=len(k)); r.append((w @ s) / max(w @ c, 1e-9))
    return [round(float(v), 4) for v in np.percentile(r, (2.5, 97.5))]


def summary(D, names):
    """D: finished windows.  Shares, gains over the first mesh with intervals, what stayed right"""
    h = {n: np.concatenate([d['hit_' + n] for d in D]) for n in names}; u = np.concatenate([d['surface'] for d in D]); one = np.ones(len(u)); w = np.concatenate([np.full(len(d['surface']), i) for i, d in enumerate(D)]); f = h[names[0]]; out = dict(points=len(u), surfaces=len(np.unique(u)), own3={n: round(float(v.mean()), 4) for n, v in h.items()})
    out['kept'] = {n: round(float(h[n][f].mean()), 4) for n in names[1:]}; out['mended'] = {n: round(float(h[n][~f].mean()), 4) for n in names[1:]}; out['broken_of_all'] = {n: round(float((f & ~h[n]).mean()), 4) for n in names[1:]}
    out['kept_interval'] = {n: again((h[n] & f) * 1., f * 1., u) for n in names[1:]}
    out['gain'] = {f'{b}-{a}': dict(mean=round(float(h[b].mean() - h[a].mean()), 4), surfaces=again(h[b] * 1. - h[a], one, u), windows=again(h[b] * 1. - h[a], one, w) if len(D) > 1 else None) for a, b in [(names[0], n) for n in names[1:]] + ([(names[1], names[-1])] if len(names) > 2 else [])}
    for k in ('any3', 'chance', 'stacked'): I = [json.loads(str(d['info'])) for d in D]; c = [len(d['surface']) if k != 'stacked' else 1 for d in D]; out[k] = {n: round(float(np.average([v[n][k] for v in I], weights=c)), 4) for n in names}
    return out


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); p.add_argument('mesh', nargs='+', help='NAME=FOLDER; the first one is the untouched fit'); p.add_argument('--ref', required=True); p.add_argument('--umbilicus', required=True); p.add_argument('--hand', type=int, default=1, choices=(1, -1)); p.add_argument('--windows', nargs='+', type=int, required=True); p.add_argument('--out', default='windows.json'); p.add_argument('--part', nargs=2, type=int, default=(0, 1), metavar=('K', 'N')); a = p.parse_args()
    meshes = dict(m.split('=', 1) for m in a.mesh); names = list(meshes); W = list(zip(a.windows[::2], a.windows[1::2])); axis = F.Axis.load(a.umbilicus); B = boxes(a.ref); frames = {n: F.Frame(d, axis, a.hand) for n, d in meshes.items()}; keep = a.out + '.parts'; os.makedirs(keep, exist_ok=True); file = lambda w: f'{keep}/{w[0]}_{w[1]}.npz'
    for w in W[a.part[0]::a.part[1]]:
        if os.path.isfile(file(w)): continue
        d = window(a, B, *w, axis, frames)
        if d is None: print(w, 'no reference surface', flush=True); continue
        np.savez_compressed(file(w) + f'.{os.getpid()}.npz', **d); os.replace(file(w) + f'.{os.getpid()}.npz', file(w)); print(w, len(d['surface']), ' '.join(f'{n} {d["hit_" + n].mean():.3f}' for n in names), flush=True)
    if all(os.path.isfile(file(w)) for w in W):
        D = [dict(np.load(file(w))) for w in W]; R = dict(windows=[dict(z=list(w), **summary([d], names)) for w, d in zip(W, D)], all=summary(D, names)); json.dump(R, open(a.out, 'w'), indent=1); print(json.dumps(R['all'], indent=1))
