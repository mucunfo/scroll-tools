"""One traced sheet per labelled page, read from the side that the tool picks and from the other one, next to the label.

python eval/two_sides.py run  WINDOW ...            trace the papyrus around the label, pick the side, read both
python eval/two_sides.py draw FILE.png WINDOW ...   the picture, and the AUC of both sides against the label

A window is a page of windows.json. The scroll is cut into sheets with ../sheets in a cube of 1024 voxels around the
middle of the label. The written side is settled for all sheets of the cube at once, from their geometry and the scan,
without an umbilicus and without the published mesh. The sheet with most labelled points is the one that is read.
"""

import argparse
import glob
import json
import os
import subprocess
import sys

import numpy as np
from scipy import ndimage as ni

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import face
import figure
import labels
import sheet as sheets
from ink import voxel_um
from vol import Volume

CUBE = 1024
NEAR = 8  # voxels: a labelled point further than this from the sheet is not on it


def prediction(window):
    """Address of the published surface prediction of a scan."""
    root, name = window['volume'].rstrip('/').split('/volumes/')
    made = '20260413222639'
    return f'{root}/representations/predictions/surfaces/{name[:14]}-surface-{made}-surface-m7-L{window["level"]}-th0.2.zarr'


def cube(window, points, shape):
    """-> [(from, to)] for z, y, x; stops if it would touch slices that are kept for a final test."""
    middle = np.median(points, 0)[::-1]
    low = [int(np.clip(m - CUBE / 2, 0, n - CUBE)) for m, n in zip(middle, shape)]
    for text in window.get('hold_out', []):
        first, last = (float(z) / 2 ** window['level'] for z in text.split(':'))
        if low[0] - 128 < last and low[0] + CUBE + 128 > first:
            sys.exit(f'{window["name"]}: the cube would touch slices that are held out')
    return [(a, a + CUBE) for a in low]


def on_sheet(points, ink, tree):
    distance, index = tree.query(points, distance_upper_bound=NEAR)
    return np.isfinite(distance), index


def run(o, window):
    from scipy.spatial import cKDTree

    out = f'{o.out}/{window["name"]}'
    os.makedirs(out, exist_ok=True)
    points, ink, _ = labels.labelled_points(window)
    volume = Volume(window['volume'], window['level'], cache_mb=500)
    box = cube(window, points, volume.shape)
    if not os.path.isfile(f'{out}/sheets/index.json'):
        slices = [part for axis, (a, b) in zip('zyx', box) for part in (f'--{axis}', f'{a}:{b}')]
        command = [sys.executable, f'{HERE}/../../sheets/sheets.py', prediction(window), f'{out}/sheets', *slices]
        subprocess.run([*command, '--coords', 'prediction', '--threads', str(o.threads), '--clean'], check=True)

    paths = sorted(os.path.dirname(p) for p in glob.glob(f'{out}/sheets/sheets/*/x.tif'))
    traced = [sheets.load(path) for path in paths]
    count = [on_sheet(points, ink, cKDTree(face.samples(s, 4)[0]))[0].sum() for s in traced]
    best = int(np.argmax(count))
    um = voxel_um(window['volume'], window['level'])
    side = face.decide(traced, um, volume)[best]
    about = dict(window=window['name'], sheet=os.path.basename(paths[best]), box=box, um=um, traced=len(paths))
    about.update(label_points=len(points), on_this_sheet=int(count[best]), front=side.front, decided=side.decided)
    about.update(evidence=side.evidence, area_cm2=round(traced[best].area_cm2(um), 3))
    with open(f'{out}/about.json', 'w') as f:
        json.dump(about, f, indent=1)
    print(about, flush=True)
    level = str(window['level'])
    for name in ('front', 'back'):
        command = [sys.executable, f'{HERE}/../ink.py', 'read', paths[best], window['volume'], '--face', name]
        command += ['--level', level, '--mesh-level', level, '--um', str(um), '--threads', str(o.threads)]
        subprocess.run([*command, '--no-layers', '-o', f'{out}/{name}'], check=True)


def side_map(o, window, about, name, points, ink):
    """The value of one reading at every labelled point, and the page itself."""
    from scipy.spatial import cKDTree

    page, value, seen = labels.load_page(f'{o.out}/{window["name"]}/{name}', about['sheet'], window['level'])
    there, row, col = labels.page_points(page, seen)
    found, index = on_sheet(points, ink, cKDTree(there))
    index = np.where(found, index, 0)
    return value, seen, row[index], col[index], found


def up(path):
    """Does z grow down the rows of this grid?"""
    grid = sheets.load(path)
    step = np.diff(grid.points[..., 2], axis=0)
    return np.median(step[grid.valid[1:] & grid.valid[:-1]]) > 0


def draw(o):
    tiles, um = [], None
    for name in o.windows:
        window = labels.windows([name])[0]
        with open(f'{o.out}/{name}/about.json') as f:
            about = json.load(f)
        points, ink, _ = labels.labelled_points(window)
        picked = 'front' if about['front'] else 'back'
        read = {}
        for side in ('front', 'back'):
            value, seen, row, col, found = side_map(o, window, about, side, points, ink)
            if side != picked:  # seen from behind, left and right change places: put it back over the other map
                value, seen, col = value[:, ::-1], seen[:, ::-1], value.shape[1] - 1 - col
            score = labels.auc(value[row[found], col[found]], ink[found])[0]
            read[side] = value, seen, row[found], col[found], ink[found], score
        value, seen, row, col, dark, right = read.pop(picked)
        other = next(iter(read.values()))
        drawn = np.zeros(seen.shape, np.uint8)
        for shade, chosen in ((70, ~dark), (255, dark)):
            for dy in range(-1, 2):
                for dx in range(-1, 2):
                    y, x = np.clip(row[chosen] + dy, 0, seen.shape[0] - 1), np.clip(col[chosen] + dx, 0, seen.shape[1] - 1)
                    drawn[y, x] = shade
        maps = [other[0], other[1], value, seen, drawn]
        if up(window['mesh']) != up(f'{o.out}/{name}/{picked}/{about["sheet"]}.tifxyz'):  # stand it as the label stands
            maps = [m[::-1, ::-1] for m in maps]
        other_ink, other_seen, value, seen, drawn = maps
        written = ni.uniform_filter((drawn == 255).astype(np.float32), o.side, mode='constant')
        middle = np.unravel_index(written.argmax(), written.shape)
        crop = tuple(slice(low, low + o.side) for low in (max(0, min(m - o.side // 2, n - o.side)) for m, n in zip(middle, seen.shape)))
        window_ = figure.ink_window(value, seen)
        scroll = window['scroll'] + ('' if window['trained'] else '*')
        tiles += [
            (f'{scroll}, other side: {other[5]:.2f}', figure.grey(other_ink, other_seen, *window_)[crop]),
            (f'side {"picked" if about["decided"] else "guessed"}: AUC {right:.2f}', figure.grey(value, seen, *window_)[crop]),
            ('published label', drawn[crop]),
        ]
        um = about['um']
        print(f'{name}: sheet {about["sheet"]}, {about["area_cm2"]} cm2, {len(dark)} of {len(points)} labelled points')
        print(f'  picked {picked}, decided {about["decided"]}: AUC {right:.3f}, other side {other[5]:.3f}')
    square = [(title, np.pad(t, ((0, o.side - t.shape[0]), (0, o.side - t.shape[1])))) for title, t in tiles]
    figure.panel(square, um, 3, o.width, size=30).save(o.file, quality=90)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('command', choices=['run', 'draw'])
    p.add_argument('names', nargs='+')
    p.add_argument('--out', default='out/two_sides')
    p.add_argument('--threads', type=int, default=2)
    p.add_argument('--side', type=int, default=900, help='pixels of a tile')
    p.add_argument('--width', type=int, default=560)
    o = p.parse_args()
    if o.command == 'draw':
        o.file, o.windows = o.names[0], o.names[1:]
        return draw(o)
    for window in labels.windows(o.names):
        run(o, window)


if __name__ == '__main__':
    main()
