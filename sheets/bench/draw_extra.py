"""Draws the extra blocks: scrolls with published meshes that the main draw left out, and one PHercParis4 block that holds the axis. Run once, after the program was
finished; the result is in blocks.json with role `extra`. Same size, lattice and least published area (3 cm2) as draw_blocks.py; the first of each draw is taken.

usage: draw_extra.py            prints the draw; needs WORK/cache of the PHercParis4 references for the last block
"""
from common import *
from reference import P4, cached, meshes, umbilicus
from draw_blocks import LATTICE, MIN_PUBLISHED, N, SEEN, cross
from collections import defaultdict

SEED = 20261225


def by_meshes(sc, g):
    um = SCROLLS[sc]['um']; A = defaultdict(float); shape = prediction(sc).shape; out = []
    for _, _, P, ok in meshes(sc):
        v = quads(ok); c = np.floor(((P[:-1, :-1] + P[1:, 1:]) / 2)[v] / LATTICE).astype(int); a = quad_area(P, v) * (um * 1e-4) ** 2; u, i = np.unique(c, axis=0, return_inverse=True)
        for k, t in zip(map(tuple, u), np.bincount(i.ravel(), np.minimum(a, 9 * np.median(a)))): A[k] += t
    for k in {(z - i, y - j, x - l) for z, y, x in A for i in (0, 1) for j in (0, 1) for l in (0, 1)}:
        o = tuple(int(q) * LATTICE for q in k)
        if min(o) >= 0 and all(a + N <= s for a, s in zip(o, shape)) and sum(A.get((k[0] + i, k[1] + j, k[2] + l), 0) for i in (0, 1) for j in (0, 1) for l in (0, 1)) >= MIN_PUBLISHED: out.append(o)
    out.sort(); return [out[i] for i in g.permutation(len(out))]


def with_axis(g, sc='PHercParis4'):
    b = np.load(f'{WORK}/cache/{sc}/verified_boxes.npz')['box']; c = b.mean(1); e = np.sort(b[:, 1] - b[:, 0], 1); w = e[:, 2] * e[:, 1] * (9.6e-4) ** 2 * .5; A = defaultdict(float); q = umbilicus(sc); out = []; used = [b['o'] for b in blocks() if b['scroll'] == sc and b['role'] != 'extra']
    for k, a in zip(map(tuple, np.floor(c / LATTICE).astype(int)), w): A[k] += a
    for z in range(4096, 17000, LATTICE):
        if held_out(prediction_path(sc), z, z + N, 2): continue
        y, x = np.interp(z + N / 2, q[:, 0], q[:, 1]), np.interp(z + N / 2, q[:, 0], q[:, 2])
        for yy in range(0, 8000, LATTICE):
            for xx in range(0, 8000, LATTICE):
                o = (z, yy, xx)
                if not (yy + 150 < y < yy + N - 150 and xx + 150 < x < xx + N - 150) or any(cross(o, u) for u in used) or any(s == sc and cross(o, p, m=m) for s, p, m in SEEN): continue
                if sum(A.get((z // LATTICE + i, yy // LATTICE + j, xx // LATTICE + k), 0) for i in (0, 1) for j in (0, 1) for k in (0, 1)) >= MIN_PUBLISHED: out.append(o)
    return [out[i] for i in g.permutation(len(out))]


if __name__ == '__main__':
    g = np.random.default_rng(SEED)
    for sc in ('PHerc0009B', 'PHerc0800', 'PHerc0841'): o = by_meshes(sc, g); print(sc, len(o), 'candidates, in the order of the draw', o[:5], flush=True)
    o = with_axis(np.random.default_rng(SEED)); print('PHercParis4 with the axis', len(o), 'candidates, in the order of the draw', o[:5])
