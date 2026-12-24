"""Share of the patch area that lies on the surface prediction. It needs no reference, so it also sees patches where no published mesh exists. Added after the freeze.

usage: support.py NAME... [--role measure]        reads WORK/out/BLOCK/NAME/tifxyz (block voxels) and WORK/input/BLOCK/pred.zarr

A sample is on the prediction if a predicted voxel lies within 3 voxels along the normal. A patch that cuts across the sheets meets the prediction only where it crosses it.
Patches of 0.1 cm2 or more. "sheet area" is the unique area times that share.
"""
import argparse
from common import *
from crop import load
from score import duplicates, patches


def measure(b, m, V):
    B = block(b); n = B['n']; cm2 = (SCROLLS[B['scroll']]['um'] * 1e-4) ** 2; X, N, W, I, A = [], [], [], [], []
    for _, P, ok in patches(f'{WORK}/out/{b}/{m}/tifxyz'):
        x, q, w, _ = sample(P, ok, 6.); i = ((x >= 0) & (x <= n - 1)).all(1)
        if w[i].sum() * cm2 >= .1: X.append(x[i]); N.append(q[i]); W.append(w[i] * cm2); I.append(np.full(i.sum(), len(A))); A.append(w[i].sum() * cm2)
    if not A: return dict(patches=0, share=None, bad=0, unique=0, sheet=0)
    X, N, W, I = map(np.concatenate, (X, N, W, I)); on = np.zeros(len(X), bool)
    for h in range(-3, 4): p = np.clip(np.rint(X + h * N).astype(int), 0, n - 1); on |= V[p[:, 0], p[:, 1], p[:, 2]] > 0
    s = np.bincount(I, W * on) / np.bincount(I, W); d = duplicates(X, N, W, I, np.array(A)); return dict(patches=len(A), share=(W * on).sum() / W.sum(), bad=int((s < .7).sum()), unique=W[~d].sum(), sheet=(W * on)[~d].sum())


if __name__ == '__main__':
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); a.add_argument('names', nargs='+'); a.add_argument('--role', default='measure'); a = a.parse_args(); R = {m: [] for m in a.names}
    for b in blocks(a.role):
        V = load(b['id'], b['n'])
        for m in a.names: r = measure(b['id'], m, V); R[m].append(r); print(f"{b['id']:9s} {m:12s} patches {r['patches']:4d} on the prediction {-1 if r['share'] is None else r['share']:.3f} patches under 70 %: {r['bad']:3d} unique {r['unique']:6.2f} sheet area {r['sheet']:6.2f} cm2", flush=True)
    json.dump(R, open(f'{WORK}/results/support_{a.role}.json', 'w'), default=float, indent=1)
    print('\n| | patch area on the prediction | patches with less than 70 % of it there | area on the prediction, repeats counted once |\n|---|---|---|---|')
    for m, r in R.items(): print(f"| {m} | {100 * np.mean([x['share'] for x in r if x['share'] is not None]):.1f} % | {sum(x['bad'] for x in r)} of {sum(x['patches'] for x in r)} | {np.mean([x['sheet'] for x in r]):.1f} cm² |")
