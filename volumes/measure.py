"""Measure where points of one volume of a scroll are in another volume made from the same X-rays.

    python volumes/measure.py PHerc1447 OUT [--heights 96] [--points 6]

Small cubes of the old volume are looked for in the new one, at many heights and in all directions around the axis. The
result, OUT/PHerc1447.npz, holds the centre of every cube in the old volume, the place where it was found in the new one,
and how well the two agree. Nothing is thrown away here: volumes/fit.py decides what to use.
"""

import argparse
import concurrent.futures as cf
import json
import os
import sys
import time

import numpy as np
from scipy import fft, ndimage

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, '..', 'ink')]
from vol import Volume

BUCKET = 'https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/'
CUBE = 64  # voxels on a side
REACH = (8, 4, 4)  # farthest move looked for around the first guess, z y x


def correlate(cube, field):
    """Normalised correlation of `cube` at every place inside `field`."""
    n = cube.size
    cube = cube - cube.mean()
    shape = [fft.next_fast_len(s, real=True) for s in field.shape]
    keep = tuple(slice(0, f - c + 1) for f, c in zip(field.shape, cube.shape))

    F = fft.rfftn(field, shape)
    top = fft.irfftn(F * np.conj(fft.rfftn(cube, shape)), shape)[keep]
    ones = np.conj(fft.rfftn(np.ones(cube.shape, np.float32), shape))
    mean = fft.irfftn(F * ones, shape)[keep]
    square = fft.irfftn(fft.rfftn(field * field, shape) * ones, shape)[keep]
    spread = np.sqrt(np.maximum(square - mean**2 / n, 1e-3) * (cube**2).sum())
    return top / spread


def refine(cube, field, at, rounds=12):
    """Move `at` (place of the cube in the field) to a fraction of a voxel by least squares. -> place, correlation"""
    grid = np.stack(np.meshgrid(*[np.arange(s, dtype=np.float32) for s in cube.shape], indexing='ij'))
    inner = (slice(2, -2),) * 3
    slopes = np.stack(np.gradient(cube))[(slice(None),) + inner].reshape(3, -1)
    slopes = slopes - slopes.mean(1, keepdims=True)
    fixed = cube[inner].ravel()
    fixed = (fixed - fixed.mean()) / fixed.std()
    slopes = slopes / cube[inner].std()
    solve = np.linalg.inv(slopes @ slopes.T)

    at, r = np.asarray(at, float), 0.0
    for _ in range(rounds):
        moved = ndimage.map_coordinates(field, (grid + at[:, None, None, None])[(slice(None),) + inner], order=3)
        moved = moved.ravel() - moved.mean()
        moved /= moved.std()
        r = float(moved @ fixed / fixed.size)
        step = solve @ (slopes @ (fixed * r - moved))
        at = at + np.clip(step, -0.5, 0.5)
        if np.abs(step).max() < 0.002:
            break
    return at, r


def locate(old, new, centre, guess, cube=CUBE, reach=REACH):
    """Centre of a cube in `old` (z y x) -> its place in `new`, correlation at the best whole voxel and after refining."""
    lo = np.round(centre).astype(int) - cube // 2
    a = old.box(lo, lo + cube).astype(np.float32)
    near = np.round(lo + np.asarray(guess)).astype(int)
    reach = np.asarray(reach) + 3
    b = new.box(near - reach, near + reach + cube).astype(np.float32)
    if (a == 0).mean() > 0.02 or (b == 0).mean() > 0.02 or a.std() < 4:
        return None
    a, b = ndimage.gaussian_filter(a, 1.0), ndimage.gaussian_filter(b, 1.0)
    score = correlate(a, b)
    peak = np.array(np.unravel_index(score.argmax(), score.shape))
    edge = bool((peak == 0).any() or (peak == np.array(score.shape) - 1).any())
    place, r = refine(a, b, peak)
    if np.abs(place - peak).max() > 1.5:
        edge = True
    return near - reach + place + cube / 2 - 0.5, float(score.max()), r, edge


def spots(volume, level, heights, points, seed, margin=0.02):
    """Places to measure, z y x at level 0: `points` directions at each of `heights` heights, inside the papyrus."""
    rng = np.random.default_rng(seed)
    f = 2**level
    small = volume.box((0, 0, 0), volume.shape) > 0
    small = ndimage.binary_erosion(small, iterations=max(2, int(np.ceil(CUBE * 0.75 / f))))
    rows = np.flatnonzero(small.any((1, 2)))
    first, last = rows[0], rows[-1]
    out = []
    for k, z in enumerate(np.linspace(first + margin * (last - first), last - margin * (last - first), heights)):
        layer = small[int(round(z))]
        y, x = np.nonzero(layer)
        if not len(y):
            continue
        cy, cx = y.mean(), x.mean()
        angle = np.arctan2(y - cy, x - cx)
        turn = rng.uniform(0, 2 * np.pi)
        for j in range(points):
            part = np.flatnonzero((angle - turn - 2 * np.pi * j / points) % (2 * np.pi) < 2 * np.pi / points)
            if len(part):
                i = rng.choice(part)
                out.append((k, (z + 0.5) * f - 0.5, (y[i] + rng.random()) * f, (x[i] + rng.random()) * f))
    return np.array(out)


def rough(old, new, places, level, reach=16):
    """Rough z shift at a dozen heights, in voxels of level 0, from big cubes of a coarse level."""
    f, found = 2**level, []

    def one(p):
        return p, locate(old, new, (p[1:] + 0.5) / f - 0.5, (0, 0, 0), 48, (reach, 2, 2))

    with cf.ThreadPoolExecutor(8) as pool:
        for p, hit in pool.map(one, places):
            if hit and hit[2] > 0.6 and not hit[3]:
                found.append((p[1], (hit[0][0] - np.round((p[1] + 0.5) / f - 0.5) + 0.5) * f))
    return np.array(sorted(found))


def volumes_of(scroll):
    with open(os.path.join(HERE, 'scrolls.json')) as f:
        return json.load(f)[scroll]


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('scroll')
    p.add_argument('out')
    p.add_argument('--heights', type=int, default=96)
    p.add_argument('--points', type=int, default=6)
    p.add_argument('--seed', type=int, default=0)
    p.add_argument('--threads', type=int, default=8)
    p.add_argument('--old', help='name of the old volume (default: from scrolls.json)')
    p.add_argument('--new', help='name of the new volume (default: from scrolls.json)')
    p.add_argument('--name', help='name of the output (default: the scroll)')
    o = p.parse_args()

    start = time.time()
    about = {**(volumes_of(o.scroll) if not (o.old and o.new) else {})}
    names = o.old or about['old'], o.new or about['new']
    paths = [f'{BUCKET}{o.scroll}/volumes/{n}-fast-q1-c64-v0.3.2.vcd3d.zarr' for n in names]

    places = spots(Volume(paths[0], 5), 5, o.heights, o.points, o.seed)
    coarse = [Volume(path, 3, cache_mb=300) for path in paths]
    some = places[np.isin(places[:, 0], np.unique(places[:, 0])[:: max(1, o.heights // 16)])]
    guide = rough(*coarse, some, 3)
    zs = np.unique(guide[:, 0])
    shift = np.array([np.median(guide[guide[:, 0] == z, 1]) for z in zs])
    print(o.scroll, 'rough z shift:', ' '.join(f'{z:.0f}:{s:+.0f}' for z, s in zip(zs, shift)), f'{time.time() - start:.0f} s', flush=True)

    old, new = [Volume(path, 0, cache_mb=600) for path in paths]

    def one(p):
        return p, locate(old, new, p[1:], (np.interp(p[1], zs, shift), 0, 0))

    rows = []
    with cf.ThreadPoolExecutor(o.threads) as pool:
        for p, hit in pool.map(one, places):
            if hit:
                centre = np.round(p[1:]) - 0.5  # middle of the cube, between two voxels
                rows.append((p[0], *centre, *hit[0], hit[1], hit[2], hit[3]))
    rows = np.array(rows)
    os.makedirs(o.out, exist_ok=True)
    np.savez(
        f'{o.out}/{o.name or o.scroll}.npz',
        height=rows[:, 0].astype(int), old=rows[:, 1:4], new=rows[:, 4:7], peak=rows[:, 7], r=rows[:, 8], edge=rows[:, 9] > 0,
        names=np.array(names), shapes=np.array([old.shape, new.shape]),
    )
    print(o.scroll, len(rows), 'of', len(places), 'places,', f'median correlation {np.median(rows[:, 8]):.3f},',
          f'{(old.store.bytes + new.store.bytes) >> 20} MB, {time.time() - start:.0f} s', flush=True)


if __name__ == '__main__':
    main()
