"""The labelled pages of PHerc1447 read by ink/ in the old volume and in the new one.

    python volumes/bench/reading.py [--out out/volumes] [--threads 4]

The pages, the model and the settings are those of ink/eval, with nothing chosen again. Every page is read four times: in the
old volume; in the new one with the mesh moved by volumes/move.py; in the new one with the mesh moved by the plain matrix;
and in the new one with the mesh left as it was. The same labelled points are compared in all four. Intervals: the page
is cut in squares of 2.2 mm, and the squares are drawn again 4000 times.
"""

import argparse
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, p) for p in ('..', '../../ink', '../../ink/eval')]
import accuracy
import labels
import move as mover
from transform import Transform
from vol import Store

SCROLL = 'PHerc1447'
BUCKET = 'https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/'
SQUARE = 256  # pixels


def matrix_only(t):
    stamp = [t.about[k][:14] for k in ('new', 'old')]
    with open(f'{HERE}/../transforms/{SCROLL}/{stamp[0]}-to-{stamp[1]}-r1/fit/transform.json') as f:
        M = np.array(json.load(f)['transformation_matrix'])[::-1][:, [2, 1, 0, 3]]
    back = np.linalg.inv(M[:, :3])
    return lambda q: (np.asarray(q, float) - M[:, 3]) @ back.T


def keep(url, folder, names):
    """Copies files of a web folder once, so that the four readings do not ask for them again. -> the local folder"""
    store = Store(url)
    os.makedirs(folder, exist_ok=True)
    for name in names:
        if not os.path.isfile(f'{folder}/{name}'):
            data = store(name)
            with open(f'{folder}/{name}.part', 'wb') as f:
                f.write(data)
            os.replace(f'{folder}/{name}.part', f'{folder}/{name}')
    return folder


def histogram(value, ink, square):
    """[squares, ink or not, 255 levels]"""
    n = square.max() + 1
    flat = np.ravel_multi_index((square, ink.astype(int), value), (n, 2, 255))
    return np.bincount(flat, minlength=n * 510).reshape(n, 2, 255).astype(float)


def area(h):
    """AUC of histograms [..., ink or not, levels]"""
    no, yes = h[..., 0, ::-1], h[..., 1, ::-1]
    true = np.cumsum(yes, -1)
    return ((true - yes / 2) * no).sum(-1) / np.maximum(yes.sum(-1) * no.sum(-1), 1)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--out', default='out/volumes')
    p.add_argument('--threads', type=int, default=os.cpu_count())
    o = p.parse_args()

    t = Transform.load(SCROLL)
    same = lambda q: np.asarray(q, float)
    new = f'{BUCKET}{SCROLL}/volumes/{t.about["new"]}-fast-q1-c64-v0.3.2.vcd3d.zarr'
    ways = {'old volume': same, 'new volume': t.to_new, 'new volume, matrix only': matrix_only(t), 'new volume, mesh not moved': same}
    rng, base = np.random.default_rng(0), o.out
    draws, plain = {k: [] for k in ways}, {k: [] for k in ways}
    for window in [w for w in labels.windows() if w['scroll'] == SCROLL]:
        segment = window['mesh'].split('/')[-2]
        window['mesh'] = keep(window['mesh'], f'{base}/published/{segment}/tifxyz', ('x.tif', 'y.tif', 'z.tif', 'meta.json'))
        window['labels'] = keep(window['labels'], f'{base}/published/{segment}/labels', ('inklabels.png', 'mask.png'))
        points, ink, _ = labels.labelled_points(window)
        values, places = {}, {}
        for way, change in ways.items():
            o.out = f'{base}/{way.replace(" ", "_").replace(",", "")}'
            here = dict(window)
            if way != 'old volume':
                here['volume'] = new
            if change is not same:
                here['mesh'] = f'{o.out}/{segment}.tifxyz'
                if not os.path.isfile(here['mesh'] + '/meta.json'):
                    mover.sheet(window['mesh'], here['mesh'], change, t.about, 'old', 'new')
            folder, name = accuracy.read_window(here, o)
            page, read, seen = labels.load_page(folder, name, 0)
            there = change(points[:, ::-1].astype(float))[:, ::-1].astype(np.float32)
            row, col, found = labels.match(there, page, seen)
            values[way] = np.where(found, np.round(read[row, col] * 254).astype(int), -1)
            places[way] = row, col
        both = np.all([v >= 0 for v in values.values()], 0)
        row, col = places['old volume']
        square = np.unique(row // SQUARE * 10000 + col // SQUARE, return_inverse=True)[1]
        square = np.unique(square[both], return_inverse=True)[1]
        count = square.max() + 1
        pick = rng.multinomial(count, np.full(count, 1 / count), 4000).astype(float)
        line = dict(page=window['name'], points=int(both.sum()), points_lost=round(1 - float(both.mean()), 4), squares=int(count))
        for way in ways:
            h = histogram(values[way][both], ink[both], square)
            plain[way].append(float(area(h.sum(0))))
            draws[way].append(area(np.tensordot(pick, h, 1)))
            line[way] = round(plain[way][-1], 4)
            if way != 'old volume':
                low, high = np.percentile(draws[way][-1] - draws['old volume'][-1], (2.5, 97.5))
                line[f'{way} less old'] = [round(line[way] - line['old volume'], 4), round(float(low), 4), round(float(high), 4)]
        print(json.dumps(line), flush=True)
    line = dict(page='mean of the pages')
    for way in ways:
        line[way] = round(float(np.mean(plain[way])), 4)
        if way != 'old volume':
            d = np.mean(draws[way], 0) - np.mean(draws['old volume'], 0)
            low, high = np.percentile(d, (2.5, 97.5))
            line[f'{way} less old'] = [round(line[way] - line['old volume'], 4), round(float(low), 4), round(float(high), 4)]
    print(json.dumps(line), flush=True)


if __name__ == '__main__':
    main()
