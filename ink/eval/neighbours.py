"""Where is the next winding, and does a control half a winding away show its letters?

  python eval/neighbours.py spacing STRIP [--count 15]   distance between windings: density against geometry
  python eval/neighbours.py leak    STRIP [--count 40]   ink maps half a winding away against the labels on both sides
  python eval/neighbours.py table   [--out FOLDER]       the two tables, from everything that was run

STRIP is the unzipped *_tifxyz_labels.zip of one scroll of huggingface.co/datasets/GreenTomato5/herculaneum-strips: every
winding of the scroll side by side, with letters drawn on them (labels MIT). So for a page on one winding the letters of
the winding above and below it are known, and so is the distance. The scan is read from the open data bucket.
"""

import argparse
import glob
import json
import os

import numpy as np

import labels
import controls
import sheet as sheets
from models import HALF, model_file, read_ink
from sheet import Sheet
from ink import voxel_um
from vol import Volume

HOLD_OUT = {'PHerc0139': [(5229, 6341)]}  # kept unread, in voxels of the scan the strips lie on
EVERY = 5  # nodes of the strip, 4 voxels apart, for one point of the grid used here
STEP = 4.0 * EVERY
AROUND = 26  # grid points on each side of a letter that make a page
LEAK = 0.65  # AUC against the labels of a winding from which a map shows its letters


class Strip:
    def __init__(self, folder):
        import tifffile

        with open(f'{folder}/meta.json') as f:
            meta = json.load(f)
        self.scroll, self.volume = meta['volume'].split('.com/')[1].split('/')[0], meta['volume']
        self.um, self.hold = voxel_um(self.volume, 0), HOLD_OUT.get(self.scroll, [])
        kept = f'{folder}/strip.npz'
        if not os.path.isfile(kept):
            points = np.stack([tifffile.imread(f'{folder}/{a}.tif')[::EVERY, ::EVERY] for a in 'xyz'], -1)
            valid = np.isfinite(points).all(-1) & (points > 0).all(-1)
            for low, high in self.hold:
                valid &= ~((points[..., 2] >= low - 40) & (points[..., 2] < high + 40))
            np.savez(kept, points=np.where(valid[..., None], points, -1).astype(np.float32), valid=valid)
        d = np.load(kept)
        self.sheet = Sheet(d['points'], d['valid'], STEP)
        self.normals = self.sheet.normals()
        self.at = np.argwhere(self.sheet.valid)
        self.points = self.sheet.points[self.sheet.valid]

        from scipy.spatial import cKDTree

        self.tree = cKDTree(self.points)
        self.ink, self.known = (glob.glob(f'{folder}/*_complete_{k}.tif')[0] for k in ('inklabels', 'supervision'))
        with open(f'{folder}/boxes.json') as f:
            boxes = [b for b in json.load(f)['boxes'] if b['cls'] == 'char']
        self.letters = []
        for b in boxes:
            x0, y0, x1, y1 = b['strip_box']
            row, col = (min(int(v / STEP), n - 1) for v, n in zip(((y0 + y1) / 2, (x0 + x1) / 2), d['valid'].shape))
            if self.sheet.valid[row, col]:
                self.letters.append(dict(b, row=row, col=col, place=self.sheet.points[row, col]))

    def drawn(self, letter, every=3):
        """Labelled points of a letter in space, and which of them are ink"""
        x0, y0, x1, y1 = letter['strip_box']
        ink, known = (read_box(path, y0, y1, x0, x1)[::every, ::every] > 0 for path in (self.ink, self.known))
        row, col = np.nonzero(known)
        points, good = labels.interpolate(self.sheet, (y0 + row * every + 0.5) / STEP, (x0 + col * every + 0.5) / STEP)
        return points[good], ink[row, col][good]

    def page(self, row, col):
        rows, cols = (slice(max(0, i - AROUND), i + AROUND + 1) for i in (row, col))
        return Sheet(self.sheet.points[rows, cols].copy(), self.sheet.valid[rows, cols].copy(), STEP)

    def next_points(self, row, col, side, reach=45, beside=14):
        """Points of other windings straight above (side 1) or below: -> distance along the normal, index in self.at"""
        place, normal = self.sheet.points[row, col], self.normals[row, col] * side
        near = np.array(self.tree.query_ball_point(place, reach), int)
        near = near[np.abs(self.at[near, 1] - col) > 2 * AROUND]
        away = self.points[near] - place
        along = away @ normal
        aside = np.linalg.norm(away - along[:, None] * normal, axis=1)
        good = (aside < beside) & (along > 3)
        return along[good], near[good], aside[good]

    def distance(self, row, col, side):
        """Median distance to the next winding over a page, or None"""
        found = []
        for i in range(row - AROUND, row + AROUND + 1, 6):
            for j in range(col - AROUND, col + AROUND + 1, 6):
                inside = 0 <= i < self.sheet.valid.shape[0] and 0 <= j < self.sheet.valid.shape[1]
                if inside and self.sheet.valid[i, j]:
                    along = self.next_points(i, j, side)[0]
                    found += [along.min()] if len(along) else []
        return float(np.median(found)) if len(found) > 8 else None


def read_box(path, row0, row1, col0, col1):
    """Part of a tiled TIFF, without reading the rest."""
    import tifffile

    out = np.zeros((row1 - row0, col1 - col0), np.uint8)
    with tifffile.TiffFile(path) as tif:
        page, file = tif.pages[0], tif.filehandle
        high, wide = page.tilelength, page.tilewidth
        across = -(-page.imagewidth // wide)
        for i in range(max(row0, 0) // high, min(-(-row1 // high), -(-page.imagelength // high))):
            for j in range(max(col0, 0) // wide, min(-(-col1 // wide), across)):
                number = i * across + j
                if not page.databytecounts[number]:
                    continue
                file.seek(page.dataoffsets[number])
                tile = page.decode(file.read(page.databytecounts[number]), number)[0]
                if tile is None:
                    continue
                tile = tile.reshape(tile.shape[-3], tile.shape[-2])
                top, left = max(row0, i * high), max(col0, j * wide)
                bottom, right = min(row1, i * high + tile.shape[0]), min(col1, j * wide + tile.shape[1])
                if bottom > top and right > left:
                    part = tile[top - i * high : bottom - i * high, left - j * wide : right - j * wide]
                    out[top - row0 : bottom - row0, left - col0 : right - col0] = part
    return out


def spacing(o, strip, random):
    """Pages anywhere on the strip that have a winding on both sides"""
    volume, found = Volume(strip.volume, 0, cache_mb=500, hold=strip.hold), 0
    while found < o.count:
        row, col = strip.at[random.integers(len(strip.at))]
        both = [strip.distance(row, col, side) for side in (1, -1)]
        page = strip.page(row, col)
        if None in both or page.valid.mean() < 0.8:
            continue
        found += 1
        profile = controls.look_across(page, volume, strip.um)[0]
        yield dict(true=float(np.mean(both)), density=int(controls.winding_spacing(profile, strip.um)))


def straight_above(points, page, seen, far=36, beside=2.5):
    """Labelled points of other windings -> page pixel on the same normal, distance along it, bool: is there one?"""
    from scipy.spatial import cKDTree

    there, row, col = labels.page_points(page, seen, 2)
    distance, index = cKDTree(there).query(points, distance_upper_bound=far)
    found = np.isfinite(distance)
    index = np.where(found, index, 0)
    normal = page.normals()[(row / page.step).astype(int), (col / page.step).astype(int)][index]
    away = points - there[index]
    along = (away * normal).sum(1)
    aside = np.linalg.norm(away - along[:, None] * normal, axis=1)
    return row[index], col[index], along, found & (aside < beside)


def leak(o, strip, random):
    """Pages on a letter and on the windings above and below it. Every map is compared with the letters it may show."""
    from net import Net

    net = Net(model_file('argus-v3', o.weights), 256, o.threads)
    volume, used, pages = Volume(strip.volume, 0, cache_mb=700, hold=strip.hold), [], 0
    for i in random.permutation(len(strip.letters)):
        letter = strip.letters[i]
        if any(w == letter['winding'] and np.linalg.norm(p - letter['place']) < 250 for p, w in used):
            continue
        used.append((letter['place'], letter['winding']))
        places = [(letter['row'], letter['col'])]
        for side in (1, -1):
            along, near, aside = strip.next_points(letter['row'], letter['col'], side, 34)
            good = along > 7
            if good.any():
                places.append(tuple(strip.at[near[good][aside[good].argmin()]]))
        for row, col in places:
            page = strip.page(row, col)
            if page.valid.mean() < 0.8:
                continue
            height, width = sheets.page_size(page)
            maps, _, _ = controls.run(page, volume, [net], None, None, strip.um, 0.25, window=(0, height, 0, width))
            yield from compare(strip, page, maps)
            pages += 1
            if pages == o.count:
                return


def compare(strip, page, maps):
    """One line for each map half a winding away: likeness to the maps of the two windings, AUC against their letters"""
    by_name = {title: (ink, mask) for title, ink, mask in maps}
    middle = page.points[page.valid].mean(0)
    drawn = [strip.drawn(b) for b in strip.letters if np.linalg.norm(b['place'] - middle) < 700]
    drawn = [d for d in drawn if len(d[0])]
    if not drawn:
        return
    points, ink = (np.concatenate(part) for part in zip(*drawn))
    row, col, along, good = straight_above(points, page, by_name['this sheet'][1])
    table = {line['map']: line for line in controls.table(maps, strip.um)}
    shown = lambda values, use: labels.auc(np.round(values[row[use], col[use]] * 254).astype(int), ink[use])[0]
    for title, line in table.items():
        beyond = next((name for end, name in controls.BEYOND.items() if title.endswith(end)), None)
        side = -1 if title.endswith('below') else 1
        sources = [('this sheet', good & (np.abs(along) < 4))]
        if beyond:
            sources.append((beyond, good & (along * side > 7) & (along * side < 22)))
        elif title != 'wrong side':
            continue
        for source, use in sources:
            if min(ink[use].sum(), (~ink[use]).sum()) >= 400:
                yield dict(
                    map='half' if beyond else title,
                    source='own' if source == 'this sheet' else 'next',
                    likeness=line['correlation'] if source == 'this sheet' else line['repeats_next'],
                    most_like=max(line['correlation'], line.get('repeats_next', -1)),
                    auc=round(shown(by_name[title][0], use), 3),
                    auc_source=round(shown(by_name[source][0], use), 3),
                )


def tables(o):
    lines = []
    for path in sorted(glob.glob(f'{o.out}/*.jsonl')):
        with open(path) as f:
            lines += [json.loads(line) for line in f]
    print('| Scroll | Pages | True distance, um | Density / true: median | within 25% |\n|---|---|---|---|---|')
    found = [r for r in lines if 'density' in r]
    for scroll in sorted({r['scroll'] for r in found}):
        here = [r for r in found if r['scroll'] == scroll]
        ratio = np.array([r['density'] / r['true'] for r in here])
        true = np.median([r['true'] * r['um'] for r in here])
        print(f'| {scroll} | {len(here)} | {true:.0f} | {np.median(ratio):.2f} | {(abs(ratio - 1) < 0.25).mean():.0%} |')
    print('\n| Map | Letters of | Comparisons | AUC: median | show them (AUC over 0.65) | likeness: least, median, most |')
    print('|---' * 6 + '|')
    found = [r for r in lines if 'auc' in r]
    for kind, source in (('half', 'own'), ('half', 'next'), ('wrong side', 'own')):
        here = [r for r in found if (r['map'], r['source']) == (kind, source)]
        if here:
            value, like = (np.array([r[k] for r in here]) for k in ('auc', 'most_like'))
            row = [kind, source, len(here), f'{np.median(value):.2f}', f'{(value > LEAK).mean():.0%}']
            print('| ' + ' | '.join(map(str, row)) + f' | {like.min():.2f}, {np.median(like):.2f}, {like.max():.2f} |')


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('what', choices=['spacing', 'leak', 'table'])
    p.add_argument('strip', nargs='?')
    p.add_argument('--count', type=int, default=15)
    p.add_argument('--seed', type=int, default=0)
    p.add_argument('--out', default='out/neighbours')
    p.add_argument('--weights', default=os.path.expanduser('~/.cache/scroll-ink'))
    p.add_argument('--threads', type=int, default=os.cpu_count())
    o = p.parse_args()
    if o.what == 'table':
        return tables(o)
    os.makedirs(o.out, exist_ok=True)
    strip = Strip(o.strip.rstrip('/'))
    with open(f'{o.out}/{o.what}-{strip.scroll}-{o.seed}.jsonl', 'w') as f:
        for line in dict(spacing=spacing, leak=leak)[o.what](o, strip, np.random.default_rng(o.seed)):
            line = dict(scroll=strip.scroll, um=strip.um, **line)
            print(json.dumps(line), file=f, flush=True)
            print(json.dumps(line), flush=True)


if __name__ == '__main__':
    main()
