"""Move everything that is published on the first volumes of the ten scrolls: python volumes/ready.py [OUT]

Meshes (segments/*/mesh/*-on-FIRST_VOLUME*.tifxyz and segments/raw/*) and scroll axes (representations/umbilicus) of the
open data bucket are listed, moved to the new volumes and written to OUT (default: volumes/ready), with a table of what is
there. Coordinates are rounded to 1/8 of a voxel, which makes the files small.

A name does not prove that a mesh lies on a volume. So each one is first laid over the published surface prediction of the
first volume and shifted along its normal: on the right volume more cells lie on a predicted surface without the shift than
with it, on a wrong one it makes no difference. Meshes that fail are listed and left out.
"""

import io
import json
import os
import re
import shutil
import sys
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import tifffile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import move
from transform import Transform
from vol import Store, Volume

BUCKET = 'https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/'


def listing(prefix, folders=False):
    """Keys under a prefix, or the folders directly in it."""
    out, more = [], ''
    while more is not None:
        ask = f'{BUCKET}?list-type=2&prefix={urllib.parse.quote(prefix)}{"&delimiter=/" if folders else ""}{more}'
        with urllib.request.urlopen(ask, timeout=60) as r:
            text = r.read().decode()
        out += re.findall(r'<CommonPrefixes><Prefix>([^<]*)' if folders else r'<Key>([^<]*)</Key>', text)
        token = re.search(r'<NextContinuationToken>([^<]*)', text)
        more = f'&continuation-token={urllib.parse.quote(token[1])}' if token else None
    return out


def shrink(folder):
    for c in 'zyx':
        a = tifffile.imread(f'{folder}/{c}.tif')
        a = np.where(a > 0, np.round(a * 8) / 8, -1).astype(np.float32)
        tifffile.imwrite(f'{folder}/{c}.tif', a, compression='zlib', predictor=3, compressionargs={'level': 9})
    return tifffile.imread(f'{folder}/z.tif')


SHIFTS = np.arange(-12, 13, 2)
LEAST = 0.02  # set after seeing the numbers: the meshes fall in two groups, up to 0.010 and from 0.030


def follows(mesh, prediction, windows=120):
    """Share of cells on a predicted surface with the mesh in its place (shift of at most 2 voxels) less the share 6 to
    12 voxels away along the normal, over random windows of the mesh. -> difference, lower and upper end of 95 %"""
    grid = np.stack([tifffile.imread(io.BytesIO(Store(mesh)(f'{c}.tif'))) for c in 'zyx'], -1).astype(float)
    ok = (grid > 0).all(-1)
    grid[~ok] = np.nan
    normal = np.cross(np.gradient(grid, axis=0), np.gradient(grid, axis=1))
    with np.errstate(invalid='ignore', divide='ignore'):
        normal /= np.linalg.norm(normal, axis=-1, keepdims=True)
    ok &= np.isfinite(normal).all(-1)
    points, normal, size = grid[ok], normal[ok], np.array(prediction.shape)
    draw = np.random.default_rng(0)
    rows = []
    for i in draw.choice(len(points), windows, False):
        near = (abs(points - points[i]) < 100).all(-1)
        p, n = points[near], normal[near]
        lo = np.maximum((p.min(0) - 44) // 4, 0).astype(int)
        hi = np.minimum((p.max(0) + 44) // 4 + 2, size).astype(int)
        if (hi <= lo).any():
            continue
        box = np.asarray(prediction.box(tuple(lo), tuple(hi))) > 0
        if box.mean() < 0.03:  # nothing was predicted here
            continue
        at = lambda s: box[tuple(np.clip(np.floor((p + s * n) / 4 - lo).astype(int), 0, np.array(box.shape) - 1).T)].sum()
        hits = np.array([at(s) for s in SHIFTS])
        rows.append((hits[abs(SHIFTS) <= 2].mean() - hits[abs(SHIFTS) >= 6].mean(), len(p)))
    if len(rows) < 10:
        return 0.0, -1.0, 1.0
    rows = np.array(rows)
    again = rows[draw.integers(len(rows), size=(4000, len(rows)))].sum(1)
    return rows[:, 0].sum() / rows[:, 1].sum(), *np.percentile(again[:, 0] / again[:, 1], (2.5, 97.5))


def main():
    out = sys.argv[1] if len(sys.argv) > 1 else f'{HERE}/ready'
    with open(f'{HERE}/scrolls.json') as f:
        scrolls = json.load(f)
    rows, left = [], []
    for scroll in scrolls:
        about = Transform.load(scroll).about
        first, cut = about['old'][:14], about['highest_third']['new_from_z'][0]
        segments = listing(f'{scroll}/segments/', True)
        found = [k for s in segments if not s.endswith('/raw/') for k in listing(f'{s}mesh/') if f'-on-{first}' in k]
        raw = [k for k in listing(f'{scroll}/segments/raw/') if k.count('/') == 4]
        raw = [k for k in raw if not any(k.split('/')[3] in s for s in segments)]  # not those published again as a segment
        meshes = sorted(k[: -len('/x.tif')] for k in found + raw if k.endswith('/x.tif'))
        if meshes:
            where = [k for k in listing(f'{scroll}/representations/predictions/surfaces/', True) if f'/{first}' in k]
            prediction = Volume(BUCKET + next(k for k in where if k.endswith('th0.2.zarr/')).rstrip('/'), level=2)
            with ThreadPoolExecutor(4) as pool:
                shares = list(pool.map(lambda k: follows(BUCKET + k, prediction), meshes))
        for key, share in zip(meshes, shares if meshes else []):
            ratio = f'{share[0]:+.3f} [{share[1]:+.3f}, {share[2]:+.3f}]'
            print(key, ratio, flush=True)
            if share[0] < LEAST or share[1] <= 0:
                left.append(f'| {scroll} | `{key.split("/segments/")[1]}` | {ratio} |')
                continue
            name = os.path.basename(key).replace(first, about['new'][:14])
            if '/raw/' in key:
                name = f'{name}-on-{about["new"][:14]}.tifxyz'
            target = f'{out}/{scroll}/{name}'
            shutil.rmtree(target, ignore_errors=True)
            move.main([scroll, 'old-to-new', BUCKET + key, target])
            with open(f'{target}/meta.json') as f:
                meta = json.load(f)
            meta.pop('vc_gsfs_params', None)  # settings and paths of the program that traced it
            with open(f'{target}/meta.json', 'w') as f:
                json.dump(meta, f, indent=1)
            z = shrink(target)
            z = z[z > 0]
            where = 'inside' if z.min() >= cut else 'partly' if z.max() >= cut else 'no'
            rows.append(f'| {scroll} | [`{name}`]({scroll}/{name}) | {z.min():.0f} to {z.max():.0f} | {where} | {ratio} |')
        for key in listing(f'{scroll}/representations/umbilicus/'):
            if key.endswith('.json') and first in key:
                name = os.path.basename(key).replace(first, about['new'][:14])
                os.makedirs(f'{out}/{scroll}', exist_ok=True)
                move.main([scroll, 'old-to-new', BUCKET + key, f'{out}/{scroll}/{name}'])
                rows.append(f'| {scroll} | [`{name}`]({scroll}/{name}) (axis) | | | |')
    with open(f'{out}/README.md', 'w') as f:
        f.write(TEXT.replace('@ROWS@', '\n'.join(rows)).replace('@LEFT@', '\n'.join(left)))


TEXT = """# Published meshes and axes, moved to the new volumes

Meshes and scroll axes that the open data bucket has on the first volume of the ten scrolls, in voxels of level 0 of the
reconstruction of December 2026: the segments, and the traces in `segments/raw/` that were not published again as a segment
(only their last version). Made by `python volumes/ready.py`; how far off they are is in [the README above](../README.md).
Coordinates are rounded to 1/8 of a voxel. The number after `-on-` in a name, or the first number in the name of an axis, is the
new volume. Nobody has corrected the meshes: a mistake of the original is still there. The files are deflate TIFF with predictor 3.

Meshes, axes and these copies: Vesuvius Challenge open data and its contributors,
[CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/) ([text](LICENSE.txt)). Changed: the coordinates, and `meta.json`, where `moved` is new
and the seed, the list of channels and the settings of the tracing program are gone.

"Highest third" says whether the mesh enters the part of the scroll that is reserved for the evaluation of the
3D Ink Detection Prize, which may not be used for training.

"On a surface" is a check that the mesh really belongs to the first volume: the share of its cells on the published surface prediction,
less the same share with the mesh shifted 6 to 12 voxels along its normal, and the 95 % interval. The meshes fall in two
groups, up to 0.010 (left out, below) and from 0.030 (kept); the form of the check and its limit of 0.02 were chosen after looking at them.
It says nothing about how good the trace is.

| Scroll | File | z in the new volume | In the highest third? | On a surface: difference [95 %] |
|---|---|---|---|---|
@ROWS@

## Left out

These carry the name of the first volume or lie in `segments/raw/`, but the check does not show that they follow a surface there.
We do not know why; they may have been traced on another reconstruction, and then moving them from the first volume would be wrong.

| Scroll | Mesh in the bucket | On a surface: difference [95 %] |
|---|---|---|
@LEFT@
"""


if __name__ == '__main__':
    main()
