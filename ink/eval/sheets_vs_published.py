"""Is a sheet traced on a processor good enough to read? Its ink against the ink of the published mesh, in space.

  python eval/sheets_vs_published.py cut     BLOCK --sheets OUT_OF_SHEETS_PY   published meshes and traced sheets of a block
  python eval/sheets_vs_published.py sides   BLOCK                             the written side without an umbilicus
  python eval/sheets_vs_published.py read    BLOCK [ink.py batch options]      ink on both, same model and settings
  python eval/sheets_vs_published.py compare BLOCK...                          numbers for every sheet, and the table

Blocks, published meshes and which layer of papyrus is which come from ../sheets/bench (frozen there before any method
ran). The blocks with role "measure" in its blocks.json were never used to tune ../sheets or this tool.
"""

import argparse
import glob
import json
import os
import subprocess
import sys

import numpy as np

import labels
from labels import HERE
import face
import sheet as sheets
from sheet import Sheet
from vol import Volume

BENCH = os.path.abspath(f'{HERE}/../../sheets/bench')
EVERY = 4  # pixels between compared points
TOUCH = 6  # voxels: closer than this, a point lies on a published surface
SEEN = 25  # voxels: how far the published ink is looked up when the whole sheet is compared
SMOOTH = 1.5  # points
WRITTEN = 0.03  # sheets where the published surface has less ink than this say nothing about ink
CELL = 1e-4


def bench(work):
    os.environ.setdefault('SHEETS_BENCH_WORK', work)
    sys.path.insert(0, BENCH)
    import common
    import reference

    return common, reference


def cut(o):
    common, reference = bench(o.bench_work)
    block = common.block(o.block)
    scroll = common.SCROLLS[block['scroll']]
    origin, size = np.float32(block['o']), block['n']
    folder = f'{o.out}/{o.block}'
    if not os.path.isfile(f'{common.WORK}/ref/{o.block}.npz'):
        reference.build(block)
    os.makedirs(folder, exist_ok=True)
    ref = np.load(f'{common.WORK}/ref/{o.block}.npz')
    np.savez(f'{folder}/layers.npz', points=(ref['x'] + origin)[:, ::-1], layer=ref['s'], different=ref['rel'])

    pieces = dict(wraps=reference.wraps, verified=reference.verified, meshes=reference.plain)[scroll['kind']]
    axis = None
    if scroll['kind'] == 'verified':  # these patches were not turned to the written side by their authors
        axis = face.load_axis(f'{common.BUCKET}{reference.P4}umbilicus.json', scroll['vol'], scroll['um'], scroll['um'])
    count, area = 0, 0.0
    for name, _, points, valid in pieces(block['scroll'], origin, size):
        at = np.argwhere(valid)
        if len(at) < 9:
            continue
        rows, cols = (slice(a, b + 1) for a, b in zip(at.min(0), at.max(0)))
        points, valid = np.array(points[rows, cols][..., ::-1]), valid[rows, cols]
        edge = np.linalg.norm(np.diff(points, axis=1), axis=-1)[valid[:, 1:] & valid[:, :-1]]
        sheet = Sheet(points, valid, float(np.median(edge)))
        if sheet.area_cm2(scroll['um']) < 0.1:
            continue
        if axis:
            looks = face.facing(*face.samples(sheet), axis)
            if abs(looks) < face.CLEAR_AXIS:
                continue
            sheet = sheet if looks > 0 else sheet.turned_over()
        sheets.save(f'{folder}/published/{name}.tifxyz', sheet, name, scroll['um'])
        count, area = count + 1, area + sheet.area_cm2(scroll['um'])
    print(f'{count} published pieces, {area:.1f} cm2')

    count = 0
    for path in glob.glob(f'{o.sheets}/**/x.tif', recursive=True):
        path = os.path.dirname(path)
        sheet = sheets.load(path)
        sheet.points = sheet.points + origin[::-1]  # traced in the block, read in the scan
        name = os.path.basename(path).removesuffix('.tifxyz')
        sheets.save(f'{folder}/traced/{name}.tifxyz', sheet, name, scroll['um'])
        count += 1
    print(f'{count} traced sheets')
    about = dict(block=o.block, scroll=block['scroll'], role=block['role'], um=scroll['um'], level=scroll['lvl'])
    about['volume'] = common.BUCKET + common.volume_path(block['scroll']).rstrip('/')
    published = reference.keys(f'{block["scroll"]}/representations/umbilicus/')
    about['umbilicus'] = next((common.BUCKET + key for key in published if key.endswith('.json')), None)
    with open(f'{folder}/block.json', 'w') as f:
        json.dump(about, f)


def read(o, options):
    folder = f'{o.out}/{o.block}'
    with open(f'{folder}/block.json') as f:
        about = json.load(f)
    volume = o.volume or about['volume']
    level = str(about['level'])
    common = [volume, '--level', level, '--mesh-level', level, '--um', str(about['um'])]
    axis = ['--umbilicus', about['umbilicus']] if about['umbilicus'] else []
    for kind, extra in (('published', ['--face', 'front', '--min-cm2', '0.1']), ('traced', axis)):
        command = [sys.executable, f'{HERE}/../ink.py', 'batch', f'{folder}/{kind}', *common]
        subprocess.run([*command, '-o', f'{folder}/ink_{kind}', *extra, *options], check=True)


def sides(o):
    """Which side is written, decided without an umbilicus, against the front of the published meshes."""
    from scipy.spatial import cKDTree

    folder = f'{o.out}/{o.block}'
    with open(f'{folder}/block.json') as f:
        about = json.load(f)
    published = [face.samples(sheets.load(path), 12) for path in glob.glob(f'{folder}/published/*.tifxyz')]
    points, fronts = (np.concatenate(part) for part in zip(*published))
    tree = cKDTree(points)
    paths = sorted(glob.glob(f'{folder}/traced/*.tifxyz'))
    traced = [sheets.load(path) for path in paths]
    kept = [i for i, sheet in enumerate(traced) if sheet.area_cm2(about['um']) >= 0.3]
    paths, traced = [paths[i] for i in kept], [traced[i] for i in kept]
    volume = Volume(o.volume or about['volume'], about['level'], cache_mb=500)
    count = dict(right=0, wrong=0, open=0, no_reference=0)
    alone = dict(right=0, wrong=0, open=0, open_with_right_guess=0)
    lines = []
    for path, sheet, side in zip(paths, traced, face.decide(traced, about['um'], volume)):
        place, normal = face.samples(sheet, 12)
        distance, index = tree.query(place, distance_upper_bound=8)
        near = np.isfinite(distance)
        agree = np.sign((normal[near] * fronts[index[near]]).sum(1)).mean() if near.sum() >= 5 else 0
        verdict = 'open' if not side.decided else 'right' if (agree > 0) == side.front else 'wrong'
        verdict = verdict if abs(agree) > 0.5 else 'no_reference'
        count[verdict] += 1
        lines.append(dict(sheet=os.path.basename(path), verdict=verdict, evidence=side.evidence))
        if verdict != 'no_reference':  # and what it would have been without its neighbours
            single = face.decide([sheet], about['um'], volume)[0]
            same = (agree > 0) == single.front
            alone['open' if not single.decided else 'right' if same else 'wrong'] += 1
            alone['open_with_right_guess'] += int(same and not single.decided)
    with open(f'{folder}/sides.json', 'w') as f:
        json.dump(dict(count=count, alone=alone, sheets=lines), f, indent=1)
    print(o.block, count, 'each sheet alone:', alone, lines[0]['evidence'] if lines else '')


def correlation(a, b):
    return float(np.corrcoef(a, b)[0, 1]) if len(a) > 50 and a.std() > 0 and b.std() > 0 else None


def compare(o, block):
    from scipy import ndimage as ni
    from scipy.spatial import cKDTree

    folder = f'{o.out}/{block}'
    with open(f'{folder}/block.json') as f:
        about = json.load(f)
    um, level = about['um'], about['level']
    ref = np.load(f'{folder}/layers.npz')
    layers, layer_of, different = cKDTree(ref['points']), ref['layer'], ref['different']

    # every point of every published page: place, ink, layer, direction of the written side
    place, ink, front = [], [], []
    for file in sorted(glob.glob(f'{folder}/ink_published/*/report.json')):
        name = os.path.basename(os.path.dirname(file))
        page, value, seen = labels.load_page(os.path.dirname(file), name, level)
        points, row, col = labels.page_points(page, seen, EVERY)
        place.append(points)
        ink.append(value[row, col])
        front.append(page.normals()[(row / page.step).astype(int), (col / page.step).astype(int)])
    place, ink, front = map(np.concatenate, (place, ink, front))
    distance, index = layers.query(place, distance_upper_bound=TOUCH)
    known = np.isfinite(distance)
    place, ink, front, on_layer = place[known], ink[known], front[known], layer_of[index[known]]

    out = []
    for file in sorted(glob.glob(f'{folder}/ink_traced/*/report.json')):
        with open(file) as f:
            report = json.load(f)
        name = report['sheet']
        page, value, seen = labels.load_page(os.path.dirname(file), name, level)
        points, row, col = labels.page_points(page, seen, EVERY)
        line = dict(block=block, role=about['role'], sheet=name, area_cm2=report['area_cm2'], score=report['score'])
        line.update(decided=report['face_decided'], side_agrees=None, layer=None)
        out.append(line)
        distance, index = layers.query(points, distance_upper_bound=20)
        line['no_reference'] = round(float((~np.isfinite(distance)).mean()), 3)
        on = distance < TOUCH
        line['off_it'] = round(float((np.isfinite(distance) & ~on).mean()), 3)
        if on.mean() < 0.15:
            continue
        touched = layer_of[index[on]]
        main = int(np.bincount(touched).argmax())
        line['layer'] = main
        line['on_it'] = round(float((touched == main).sum() / len(points)), 3)
        line['on_another'] = round(float((different[main, touched] > 0).sum() / len(points)), 3)

        # published ink of the main layer at every point of the sheet
        mine = np.flatnonzero(on_layer == main)
        if not len(mine):
            continue
        distance, index = cKDTree(place[mine]).query(points, distance_upper_bound=SEEN)
        found = np.isfinite(distance)
        index = mine[np.where(found, index, 0)]
        shape = value.shape[0] // EVERY + 1, value.shape[1] // EVERY + 1
        maps = {k: np.zeros(shape, np.float32) for k in ('traced', 'published')}
        at = row // EVERY, col // EVERY
        maps['traced'][at], maps['published'][at] = value[row, col], np.where(found, ink[index], 0)
        touch, whole = np.zeros(shape, bool), np.zeros(shape, bool)
        whole[at], touch[at] = found, distance < TOUCH
        if touch.sum() < 200:
            continue

        normals = page.normals()[(row / page.step).astype(int), (col / page.step).astype(int)]
        same = (normals * front[index]).sum(1)[distance < TOUCH] > 0
        line['side_agrees'] = round(float(same.mean()), 3)
        line['compared_cm2'] = round(float(touch.sum()) * (EVERY * um * CELL) ** 2, 3)
        line['ink_published'] = round(float((maps['published'][touch] > 0.5).mean()), 3)
        line['ink_traced'] = round(float((maps['traced'][touch] > 0.5).mean()), 3)
        smooth = {k: ni.gaussian_filter(m * touch, SMOOTH) for k, m in maps.items()}
        line['r_touching'] = correlation(smooth['traced'][touch], smooth['published'][touch])
        wide = {k: ni.gaussian_filter(m * whole, SMOOTH) for k, m in maps.items()}
        line['r_whole'] = correlation(wide['traced'][whole], wide['published'][whole])
        line['r_slid'] = slid(smooth['traced'], smooth['published'], touch, um)
        np.savez_compressed(f'{os.path.dirname(file)}/compared.npz', touch=touch, whole=whole, **maps)
    for line in out:
        print(json.dumps(line, default=float), flush=True)
    with open(f'{folder}/compared.json', 'w') as f:
        json.dump(out, f, indent=1, default=float)
    return out


def slid(a, b, mask, um):
    """95th percentile of the correlation when one of the two maps is slid by 1.5 mm or more: what chance gives."""
    random, found = np.random.default_rng(0), []
    height, width = mask.shape
    for _ in range(60):
        shift = random.integers(-height // 2, height // 2), random.integers(-width // 2, width // 2)
        if max(abs(s) for s in shift) * EVERY * um < 1500:
            continue
        both = mask & np.roll(mask, shift, (0, 1))
        r = correlation(a[both], np.roll(b, shift, (0, 1))[both])
        if r is not None:
            found.append(r)
    return float(np.percentile(found, 95)) if found else None


def table(lines):
    """One row for each block, and one for all of them."""
    print(
        '\n| Block | Sheets, cm2 | Compared: sheets, cm2 | On the same sheet | On another winding | 6 to 20 voxels off '
        '| Ink, r where they touch: median, worst | Ink, r whole sheet: median, worst | Better than chance |'
    )
    print('|---' * 9 + '|')
    blocks = list(dict.fromkeys(line['block'] for line in lines))
    for title in [*blocks, 'all']:
        rows = [r for r in lines if title in (r['block'], 'all')]
        seen = [r for r in rows if r['side_agrees'] is not None]
        inked = [r for r in seen if r['ink_published'] >= WRITTEN and r['r_touching'] is not None]
        row = [title, f'{len(rows)}, {sum(r["area_cm2"] for r in rows):.1f}']
        if seen:  # shares of the papyrus that has a published mesh within 20 voxels
            area = sum(r['area_cm2'] * (1 - r['no_reference']) for r in seen)
            row.append(f'{len(seen)}, {area:.1f}')
            for key in ('on_it', 'on_another', 'off_it'):
                row.append(f'{sum(r[key] * r["area_cm2"] for r in seen) / area:.0%}')
        else:
            row += ['none', '', '', '']
        if inked:
            touching, whole = ([r[key] for r in inked] for key in ('r_touching', 'r_whole'))
            beat = [r['r_touching'] > r['r_slid'] for r in inked if r['r_slid'] is not None]
            row.append(f'{np.median(touching):.2f}, {min(touching):.2f} ({len(inked)})')
            row.append(f'{np.median(whole):.2f}, {min(whole):.2f}')
            row.append(f'{sum(beat)} of {len(beat)}')
        else:
            row += ['', '', '']
        print('| ' + ' | '.join(row) + ' |')
    verdicts = [r['side_agrees'] > 0.5 if r['decided'] else None for r in lines if r['side_agrees'] is not None]
    right, wrong, undecided = (verdicts.count(v) for v in (True, False, None))
    print(f'\nwritten side: {right} right, {wrong} wrong, {undecided} not decided')


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('step', choices=['cut', 'sides', 'read', 'compare'])
    p.add_argument('block', nargs='+')
    p.add_argument('--sheets', help='cut: the output folder of ../sheets/sheets.py on this block')
    p.add_argument('--out', default='out/blocks')
    p.add_argument('--bench-work', default=f'{BENCH}/work', help='where ../sheets/bench keeps its downloads')
    p.add_argument('--volume', help='read: address of the scan, when it is not the one in the open data bucket')
    o, rest = p.parse_known_args()
    if o.step == 'compare':
        table([line for block in o.block for line in compare(o, block)])
        return
    for block in o.block:
        o.block = block
        if o.step == 'cut':
            cut(o)
        elif o.step == 'sides':
            sides(o)
        else:
            read(o, rest)


if __name__ == '__main__':
    main()
