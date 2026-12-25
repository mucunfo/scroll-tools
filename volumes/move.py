"""Move a sheet, or a list of points, from one volume of a scroll to the other.

    python volumes/move.py PHerc1447 old-to-new SHEET.tifxyz OUT.tifxyz
    python volumes/move.py PHerc1447 new-to-old SHEET.tifxyz OUT.tifxyz
    python volumes/move.py PHerc1447 old-to-new points.txt moved.txt        three numbers per line: z y x

"old" is the first volume of the scroll and "new" the reconstruction of December 2026 (volumes/README.md has their names).
Coordinates are voxels of level 0, as in the published segments. SHEET can be a folder or a web address. The grid of the
sheet does not change, so labels and masks drawn on it stay in place. A JSON file can stand in place of the scroll's name.
"""

import argparse
import io
import json
import os
import re
import shutil
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, '..', 'ink')]
from transform import Transform

WAYS = {'old-to-new': ('old', 'new'), 'new-to-old': ('new', 'old')}


def check(path, transform, source):
    """A published mesh says in its name on which volume it lies; stop if that is not the volume it is moved from."""
    said = re.findall(r'-on-(\d{14})', path.rstrip('/').rsplit('/', 1)[-1])
    want = transform.about[source][:14]
    if said and said[-1] != want:
        raise SystemExit(f'{path} lies on volume {said[-1]}, not on {want}, the {source} volume of {transform.about["scroll"]}')


def grid(P, move, rows=256):
    """Moves a grid [h, w, 3] of z y x in place. Cells that are not above 0 are empty and stay empty. -> cells, cells lost"""
    cells = lost = 0
    for r in range(0, len(P), rows):
        part = P[r : r + rows]
        ok = np.isfinite(part).all(-1) & (part > 0).all(-1)
        there = move(part[ok])
        out = ~(there > 0).all(-1)
        there[out] = -1
        part[ok] = there
        part[~ok] = -1
        cells, lost = cells + int(ok.sum()), lost + int(out.sum())
    return cells, lost


def sheet(source, target, move, note):
    import tifffile

    from vol import Store

    store = Store(source)
    files = {c: store(f'{c}.tif') for c in 'zyx'}
    if None in files.values():
        raise SystemExit(f'{source}: no x.tif, y.tif and z.tif there')
    P = np.stack([tifffile.imread(io.BytesIO(files[c])).astype(np.float32) for c in 'zyx'], -1)
    cells, lost = grid(P, move)

    os.makedirs(target, exist_ok=True)
    if os.path.isdir(source):  # what is drawn on the grid goes along: mask, labels, windings
        for name in os.listdir(source):
            if name not in ('x.tif', 'y.tif', 'z.tif', 'meta.json') and os.path.isfile(f'{source}/{name}'):
                shutil.copy(f'{source}/{name}', f'{target}/{name}')
    elif (mask := store('mask.tif')) is not None:
        with open(f'{target}/mask.tif', 'wb') as f:
            f.write(mask)
    for k, c in enumerate('zyx'):
        tifffile.imwrite(f'{target}/{c}.tif', P[..., k], compression='zlib')

    meta = json.loads(store('meta.json') or b'{}')
    good = P[P[..., 0] > 0]
    if len(good):
        meta['bbox'] = [good.min(0)[::-1].tolist(), good.max(0)[::-1].tolist()]
    meta.update(format='tifxyz', type=meta.get('type', 'seg'), moved=note)
    with open(f'{target}/meta.json', 'w') as f:
        json.dump(meta, f, indent=1)
    return cells, lost


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('scroll')
    p.add_argument('way', choices=WAYS)
    p.add_argument('source')
    p.add_argument('target')
    o = p.parse_args(argv)
    if os.path.abspath(o.source) == os.path.abspath(o.target):
        p.error('SOURCE and TARGET are the same')

    t = Transform.load(o.scroll)
    here, there = WAYS[o.way]
    move = t.to_new if there == 'new' else t.to_old
    if os.path.isfile(o.source):
        points = np.loadtxt(o.source, ndmin=2, delimiter=',' if ',' in open(o.source).readline() else None)
        np.savetxt(o.target, move(points[:, :3]), fmt='%.3f')
        print(f'{len(points)} points, now in voxels of {t.about[there]}')
        return
    check(o.source, t, here)
    note = {'from': t.about[here], 'to': t.about[there], 'by': 'scroll-tools volumes/move.py'}
    cells, lost = sheet(o.source.rstrip('/'), o.target.rstrip('/'), move, note)
    print(f'{cells} cells, now in voxels of {t.about[there]}' + (f'; {lost} fell outside and are empty' if lost else ''))


if __name__ == '__main__':
    main()
