"""From the measured places (volumes/measure.py) to the transform of a scroll and its error.

    python volumes/measure.py PHerc1447 FIT --heights 240 --points 4
    python volumes/measure.py PHerc1447 TEST --heights 130 --points 4 --seed 1
    python volumes/fit.py PHerc1447 FIT TEST

The transform is fitted to the first set of places and its error is measured on the second, which are other places at other
heights and take no part in the fit. Another check goes with it: the same fit with every third band of 512 slices left
out, measured on the first set, in those bands. Writes
transforms/PHerc1447.json, which volumes/move.py reads, and the best plain matrix in the format of the transforms
published in the open data bucket, transforms/PHerc1447/NEW-to-OLD-r1/.
"""

import argparse
import json
import os

import numpy as np

from transform import HERE, TERMS, Transform, above, terms, waves

BAND, EVERY = 512, 3  # slices; the second check leaves out one band in three
GOOD = 0.9  # correlation below which a cube is not trusted, in the fit or in the test
WIDTH = 64  # voxels over which one side of a seam passes into the other
SHORT = 1500  # voxels: a piece between two seams is not shorter than this
RING = 500  # voxels between the rings
CORE = 300  # voxels from the axis within which the helix fades out
GAIN = 0.8  # a seam or a helix is kept only if it leaves less than this part of the squared error in z


def solve(A, b, rounds=20, soft=0.5):
    """Least squares in which a far point pulls no harder than one at `soft` voxels. -> coefficients, mean squared error"""
    w = np.ones(len(b))
    for _ in range(rounds):
        c = np.linalg.lstsq(A * w[:, None], b * w, rcond=None)[0]
        w = np.sqrt(np.minimum(1, soft / np.maximum(np.abs(b - A @ c), 1e-9)))
    return c, float((np.minimum(np.abs(b - A @ c), soft) ** 2).mean())


def columns(p, axis, seams=(), period=None):
    T = terms(p, axis)
    steps = [np.ones(len(p))] + [above(p[:, 0], z, WIDTH) for z in seams] + [np.zeros(len(p))]
    parts = [T * (low - high)[:, None] for low, high in zip(steps, steps[1:])]  # each piece where it holds
    parts.append(ring_columns(p, axis)[1])
    if period:
        parts.append(np.stack(waves(p, axis, period, CORE), 1))
    return np.concatenate(parts, 1)


def ring_columns(p, axis):
    """Distances of the rings and a column for each but the first, which is the axis itself and does not move."""
    r = np.hypot(p[:, 1] - axis[0], p[:, 2] - axis[1])
    knots = np.r_[0, np.arange(CORE, np.percentile(r, 99), RING)]  # further out it stays as in the last ring
    return knots, np.stack([np.interp(r, knots, row) for row in np.eye(len(knots))[1:]], 1)


def find_seam(p, b, axis, seams, period):
    """The best place for one more seam, at least SHORT voxels from the others and from the ends; None when there is no room."""
    z = p[:, 0]
    walls = [z.min(), *seams, z.max()]
    free = lambda at: min(abs(at - w) for w in walls) > SHORT
    cost = lambda at: solve(columns(p, axis, sorted([*seams, at]), period), b, 4)[1]
    first = [at for at in np.linspace(z.min(), z.max(), 81) if free(at)]
    if not first:
        return None
    at = min(first, key=cost)
    return round(float(min((a for a in at + np.linspace(-1, 1, 33) * np.ptp(z) / 80 if free(a)), key=cost)))


def find_period(p, b, axis, seams):
    cost = lambda f: solve(columns(p, axis, seams, 1 / f), b, 3)[1]
    fine = 0.12 / np.ptp(p[:, 0])
    best = min((s * f for s in (1, -1) for f in np.arange(1 / 5000, 1 / 400, fine)), key=cost)
    best = min(best + np.linspace(-1, 1, 41) * fine, key=cost)
    return round(float(1 / best), 1)


def fit(new, old, axis):
    """-> the parameters of a Transform"""
    d = old - new
    cost = lambda seams, period: solve(columns(new, axis, seams, period), d[:, 0])[1]
    seams, period = [], None
    while True:
        found = find_period(new, d[:, 0], axis, seams)
        period = found if cost(seams, found) < GAIN * cost(seams, None) else None
        found = find_seam(new, d[:, 0], axis, seams, period)
        if found is None or cost(sorted([*seams, found]), period) >= GAIN * cost(seams, period):
            break
        seams = sorted([*seams, found])
    for k in range(len(seams)):  # each once more, now that the others are known
        others = seams[:k] + seams[k + 1 :]
        seams = sorted([*others, find_seam(new, d[:, 0], axis, others, period)])
    n = len(TERMS) * (len(seams) + 1)
    knots, H = ring_columns(new, axis)
    z = solve(columns(new, axis, seams, period), d[:, 0])[0]
    # y and x together, because the rings move both
    A = columns(new, axis, seams)[:, :n]
    out = (new[:, 1:] - axis) / np.maximum(np.hypot(*(new[:, 1:] - axis).T), 1e-6)[:, None]
    both = np.block([[A, np.zeros_like(A), H * out[:, :1]], [np.zeros_like(A), A, H * out[:, 1:]]])
    yx = solve(both, np.r_[d[:, 1], d[:, 2]])[0]
    moves = np.stack([z[:n], yx[:n], yx[n : 2 * n]]).reshape(3, -1, len(TERMS)).transpose(1, 0, 2)
    m = len(knots) - 1
    rings = dict(r=knots.tolist(), z=[0, *z[n : n + m].tolist()], outward=[0, *yx[2 * n :].tolist()])
    helix = dict(period=period, core=CORE, cos=float(z[n + m]), sin=float(z[n + m + 1])) if period else None
    return dict(axis_yx=list(axis), seams=seams, seam_width=WIDTH, moves=moves.tolist(), rings=rings, helix=helix)


def line(new, old):
    """The plain matrix alone, for programs that read nothing else."""
    A = np.c_[new / 1000, np.ones(len(new))]
    return np.stack([solve(A, old[:, k])[0] for k in range(3)]) / [1000, 1000, 1000, 1]


def error(there, truth):
    d = there - truth
    out = {n: np.abs(d[:, k]) for k, n in enumerate('zyx')}
    out['distance'] = np.linalg.norm(d, axis=1)
    r = lambda v: round(float(v), 3)
    return {k: dict(median=r(np.median(v)), p95=r(np.percentile(v, 95)), worst=r(v.max())) for k, v in out.items()}


def places(file):
    """-> names and shapes of the volumes (old, new), trusted places in the old and in the new one, how many"""
    d = np.load(file)
    good = (d['r'] >= GOOD) & ~d['edge']
    count = dict(measured=len(good), trusted=int(good.sum()))
    return [str(n) for n in d['names']], d['shapes'].tolist(), d['old'][good], d['new'][good], count


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('scroll')
    p.add_argument('fit')
    p.add_argument('test')
    p.add_argument('--out', default=os.path.join(HERE, 'transforms'))
    o = p.parse_args()

    names, shapes, old, new, count = places(f'{o.fit}/{o.scroll}.npz')
    names2, _, old_test, new_test, count_test = places(f'{o.test}/{o.scroll}.npz')
    assert names == names2, 'the two sets were measured in different volumes'
    axis = [(n - 1) / 2 for n in shapes[1][1:]]
    t = Transform(fit(new, old, axis))
    matrix = line(new, old)
    flat = lambda p: p @ matrix[:, :3].T + matrix[:, 3]
    out = (old[:, 0] // BAND).astype(int) % EVERY == 1
    without = Transform(fit(new[~out], old[~out], axis))

    # the highest third of the old volume, seen from the new one: the cut is not quite a plane there
    third = 2 * shapes[0][0] / 3
    turn = np.linspace(0, 2 * np.pi, 73)
    ring = [(third, axis[0] + r * np.sin(a), axis[1] + r * np.cos(a)) for r in np.linspace(0, shapes[1][1] / 2, 9) for a in turn]
    cut = t.to_new(np.array(ring))[:, 0]

    away = np.hypot(*(old_test[:, 1:] - axis).T)
    rim = away >= np.percentile(away, 80)  # the outer turns
    errors = dict(
        unit='voxels of level 0, new -> old',
        test=error(t.to_old(new_test), old_test),
        test_outer_fifth=error(t.to_old(new_test[rim]), old_test[rim]),
        fit=error(t.to_old(new), old),
        test_matrix_only=error(flat(new_test), old_test),
        bands_left_out=error(without.to_old(new[out]), old[out]),
    )
    about = dict(
        scroll=o.scroll,
        new=names[1],
        old=names[0],
        voxel_um=float(names[0].split('-')[1][:-2]),
        new_shape_zyx=shapes[1],
        old_shape_zyx=shapes[0],
        formula=f'old - new = moves . ({", ".join(TERMS)}) + rings + helix; see volumes/transform.py',
        **t.about,
        cubes=dict(fit=count, test=count_test),
        measured_from_to_z=[round(float(new[:, 0].min())), round(float(new[:, 0].max()))],
        error=errors,
        highest_third=dict(old_from_z=round(third, 1), new_from_z=[round(float(cut.min()), 1), round(float(cut.max()), 1)]),
    )
    os.makedirs(o.out, exist_ok=True)
    with open(f'{o.out}/{o.scroll}.json', 'w') as f:
        json.dump(about, f, indent=1)

    # the format of the bucket: points x y z and a matrix
    stamp = [n[:14] for n in names]
    folder = f'{o.out}/{o.scroll}/{stamp[1]}-to-{stamp[0]}-r1'
    os.makedirs(f'{folder}/fit', exist_ok=True)
    root = lambda p, q: round(float(np.sqrt(np.mean(np.sum((p - q) ** 2, 1)))), 4)
    content = dict(
        schema_version='1.1.0',
        fixed_volume=f'{names[0]}.zarr',
        transformation_matrix=matrix[::-1][:, [2, 1, 0, 3]].tolist(),
        fixed_landmarks=np.round(old[:, ::-1], 3).tolist(),
        moving_landmarks=np.round(new[:, ::-1], 3).tolist(),
        fit=dict(
            method='affine-least-squares',
            model='affine',
            parameters=12,
            landmark_pairs=len(old),
            in_sample_rms=root(flat(new), old),
            held_out_rms=root(flat(new_test), old_test),
            source='correlation of 64^3 cubes at level 0; held out: a second set of places at other heights',
            note=f'made by scroll-tools, not by the Vesuvius Challenge team; volumes/transforms/{o.scroll}.json is closer than this matrix',
        ),
    )
    with open(f'{folder}/fit/transform.json', 'w') as f:
        json.dump(content, f, separators=(',', ':'))
    with open(f'{folder}/provenance.json', 'w') as f:
        json.dump(dict(source='scroll-tools: volumes/measure.py, volumes/fit.py', moving_volume=names[1]), f, indent=1)

    e, m, b = errors['test'], errors['test_matrix_only'], errors['bands_left_out']
    three = '%(median).2f %(p95).2f %(worst).2f'
    print(
        f'{o.scroll}  {len(old)}+{len(old_test)} | seams {t.seams} | helix {t.helix and t.helix["period"]}',
        f'| z {three % e["z"]} | y {three % e["y"]} | x {three % e["x"]} | distance {three % e["distance"]} | bands {three % b["distance"]} | matrix {three % m["distance"]}',
        f'| third {third:.0f} -> {cut.min():.1f}..{cut.max():.1f}',
    )


if __name__ == '__main__':
    main()
