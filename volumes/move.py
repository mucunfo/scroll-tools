"""Move a sheet, a scroll axis or a list of points, from one volume of a scroll to the other.

    python volumes/move.py PHerc1447 old-to-new SHEET.tifxyz OUT.tifxyz
    python volumes/move.py PHerc1447 new-to-old SHEET.tifxyz OUT.tifxyz
    python volumes/move.py PHerc0125 old-to-new umbilicus.json moved.json      a published scroll axis
    python volumes/move.py PHerc1447 old-to-new points.txt moved.txt        three numbers per line: z y x

"old" is the first volume of the scroll and "new" the reconstruction of December 2026 (volumes/README.md has their names).
Coordinates are voxels of level 0, as in the published segments. SHEET can be a folder or a web address. The grid of the
sheet does not change, so labels and masks drawn on it stay in place; the other files of a local folder are copied along. A JSON file can stand in place of the scroll's name.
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


def check(path, meta, about, here):
    """Stop if the sheet says that it lies on another volume than the one it is moved from. A sheet that was moved says
    so in its meta.json; a published one in its meta.json or in its name."""
    name = path if '://' in path else os.path.normpath(path)
    places = (meta.get('moved') or {}).get('to'), meta.get('source_volume'), *re.findall(r'-on-(\d{14})', name)[-1:]
    said = [re.search(r'(?<!\d)\d{14}(?!\d)', str(p)) for p in places if p]
    said = [m[0] for m in said if m]
    want = about[here][:14]
    if said and said[0] != want:
        raise SystemExit(f'{path} lies on volume {said[0]}, not on {want}, the {here} volume of {about["scroll"]}')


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


def sheet(source, target, move, about, here, there):
    import tifffile

    from vol import Store

    store = Store(source)
    files = {c: store(f'{c}.tif') for c in 'zyx'}
    if None in files.values():
        raise SystemExit(f'{source}: no x.tif, y.tif and z.tif there')
    meta = json.loads(store('meta.json') or b'{}')
    check(source, meta, about, here)
    if os.path.exists(target) and (not os.path.isdir(target) or os.listdir(target)):
        raise SystemExit(f'{target} exists already; delete it or give another name')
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

    good = P[P[..., 0] > 0]
    if len(good):
        meta['bbox'] = [good.min(0)[::-1].tolist(), good.max(0)[::-1].tolist()]
    if 'source_volume' in meta:
        meta['source_volume'] = about[there]
    note = {'from': about[here], 'to': about[there], 'by': 'scroll-tools volumes/move.py'}
    meta.pop('seed', None)  # a point of the other volume
    if not os.path.isdir(source):
        meta.pop('channels', None)  # files that were not copied
    meta.update(format='tifxyz', type=meta.get('type', 'seg'), moved=note)
    with open(f'{target}/meta.json', 'w') as f:
        json.dump(meta, f, indent=1)
    return cells, lost


def read_points(path):
    """z y x on every line, with spaces, tabs or commas between them; a first line of names and # comments are skipped"""
    rows = []
    with open(path) as f:
        for n, text in enumerate(f, 1):
            words = text.split('#')[0].replace(',', ' ').replace(';', ' ').split()
            if not words:
                continue
            try:
                row = [float(w) for w in words]
            except ValueError:
                if not rows and n == 1:
                    continue
                row = []
            if len(row) != 3:
                raise SystemExit(f'{path}, line {n}: expected three numbers, z y x')
            rows.append(row)
    if not rows:
        raise SystemExit(f'{path}: no points in it')
    return np.array(rows)


def axis(source, target, move, about, here, there):
    """An umbilicus.json as published: control points x, y, z and the volume they were drawn on."""
    from vol import Store

    folder, name = os.path.split(source)
    raw = Store(folder or '.')(name)
    if raw is None:
        raise SystemExit(f'{source}: no such file')
    if os.path.exists(target):
        raise SystemExit(f'{target} exists already; delete it or give another name')
    try:
        data = json.loads(raw)
        points = data['control_points']
        zyx = np.array([[p['z'], p['y'], p['x']] for p in points], float)
        meta = data['metadata'] = dict(data.get('metadata') or {})
        um = float(re.search(r'-([0-9.]+)um', about[here])[1])
        size = float(meta.get('voxelsize_um') or um)
        if not np.isfinite(zyx).all():
            raise ValueError
    except (ValueError, KeyError, TypeError):
        raise SystemExit(f'{source}: not a file with control_points, each with x, y and z, and metadata') from None
    named = re.match(r'\d{14}(?=-umbilicus)', name)
    drawn = str(meta.get('volume') or meta.get('source_volume') or (named[0] if named else ''))
    if abs(size / um - 1) > 0.01:
        raise SystemExit(f'{source}: drawn in voxels of {meta["voxelsize_um"]} um, and the volume has {um} um')
    check(source, {'moved': meta.get('moved'), 'source_volume': drawn}, about, here)
    if points:
        for p, q in zip(points, move(zyx)):
            p['z'], p['y'], p['x'] = (round(float(v), 2) for v in q)
    depth, height, width = about[f'{there}_shape_zyx']
    meta.pop('source_volume', None)
    meta.update(volume=f'{about[there]}.zarr', volume_width=width, volume_height=height, volume_slices=depth)
    meta['moved'] = {'from': about[here], 'to': about[there], 'by': 'scroll-tools volumes/move.py'}
    os.makedirs(os.path.dirname(target) or '.', exist_ok=True)
    with open(target, 'w') as f:
        json.dump(data, f, indent=1)
    return len(points)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('scroll')
    p.add_argument('way', choices=WAYS)
    p.add_argument('source')
    p.add_argument('target')
    o = p.parse_args(argv)
    if os.path.realpath(o.source) == os.path.realpath(o.target):
        p.error('SOURCE and TARGET are the same')

    t = Transform.load(o.scroll)
    here, there = WAYS[o.way]
    move = t.to_new if there == 'new' else t.to_old
    if o.source.endswith('.json'):
        if os.path.isdir(o.target):
            raise SystemExit(f'{o.target} is a folder; the axis needs the name of a file')
        print(f'{axis(o.source, o.target, move, t.about, here, there)} points, now in voxels of {t.about[there]}')
        return
    if os.path.isfile(o.source):
        points = read_points(o.source)
        if os.path.isdir(o.target):
            raise SystemExit(f'{o.target} is a folder; the points need the name of a file')
        np.savetxt(o.target, move(points), fmt='%.3f')
        print(f'{len(points)} points, now in voxels of {t.about[there]}')
        return
    cells, lost = sheet(o.source.rstrip('/'), o.target.rstrip('/'), move, t.about, here, there)
    print(f'{cells} cells, now in voxels of {t.about[there]}' + (f'; {lost} fell outside and are empty' if lost else ''))


if __name__ == '__main__':
    main()
