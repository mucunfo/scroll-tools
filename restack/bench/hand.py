#!/usr/bin/env python3
"""Which way does a scroll wind?  Asks reference segments that go round more than once: one turn further along the angle, is the sheet further out?

    python bench/hand.py --ref SEGMENTS --fit FIT [--umbilicus AXIS.json] [--step 512]

SEGMENTS: folder with tifxyz segments in the voxels of the fit (bench/fetch_segments.py).  The answer goes to restack.py --hand."""
import argparse, collections, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from restacklib import fit as F
from score import pieces


def pairs(x, u, axis, zbin=8, abin=72):
    """radius one turn further on minus radius here, for points of one piece in the same slices and direction.  x z y x, u angle in turns followed along the piece"""
    r = np.hypot(*(x[:, [2, 1]] - axis(x[:, 0])).T); d = collections.defaultdict(lambda: collections.defaultdict(list)); out = []
    for z, a, w, q in zip((x[:, 0] // zbin).astype(int), np.floor(u % 1 * abin).astype(int), np.floor(u).astype(int), r): d[z, a][w].append(q)
    for v in d.values(): out += [np.mean(v[w + 1]) - np.mean(v[w]) for w in v if w + 1 in v]
    return out


if __name__ == '__main__':
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); a.add_argument('--ref', required=True); a.add_argument('--fit', required=True); a.add_argument('--umbilicus'); a.add_argument('--step', type=int, default=512, help='slices per line of the answer'); a = a.parse_args()
    f = F.Frame(a.fit, F.Axis.load(a.umbilicus) if a.umbilicus else None, hand=1); fit = dict(axis=f.axis, hand=1.); tot = []
    for z in np.arange(int(f.z[0]), int(f.z[1]), a.step):
        try: x, i, t = pieces(a.ref, z, z + a.step, fit)
        except SystemExit: continue
        u = F.angle(fit, x) + t; D = np.array(sum([pairs(x[i == k], u[i == k], f.axis) for k in range(i.max() + 1)], []))
        if len(D): tot.append(D); print(f'z {z}..{z + a.step}: {len(D)} pairs, further out in {100 * (D > 0).mean():.0f}%, by {np.median(D):.1f} voxels')
    D = np.concatenate(tot) if tot else np.zeros(0)
    if len(D) < 30 or abs(2 * (D > 0).mean() - 1) < .2: print(f'not decided: {len(D)} pairs')
    else: print(f'--hand {1 if (D > 0).mean() > .5 else -1}   ({len(D)} pairs, {100 * max((D > 0).mean(), (D < 0).mean()):.0f}% agree)')
