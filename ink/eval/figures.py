"""The pictures of the README, from what accuracy.py and sheets_vs_published.py left behind.

python eval/figures.py label  WINDOW FILE.png [--crop R0:R1 C0:C1]    papyrus, ink and published label side by side
python eval/figures.py models WINDOW FILE.png --models A B ...        the same page read by several models
python eval/figures.py controls WINDOW FILE.png                        the page where its letters cannot be
python eval/figures.py traced B1,B2  FILE.png [--sheets S1 S2 ...]    published mesh above, traced sheet below
                                                                     (default: best, quarters, median and worst)
python eval/figures.py winding FOLDER FILE.jpg --width 1700           a long page that ink.py wrote, cut into strips
"""

import argparse
import json
import os

import numpy as np
from PIL import Image
from scipy import ndimage as ni

from labels import load_page, windows
import figure
from accuracy import with_models
from vol import Volume


def opened(o):
    window = windows([o.what])[0]
    folder = f'{o.accuracy}/{o.what}'
    name = os.path.basename(window['mesh'].rstrip('/')).removesuffix('.tifxyz')
    with open(f'{folder}/report.json') as f:
        um = json.load(f)['um']
    _, ink, seen = load_page(folder, name, window['level'])
    stack = Volume(f'{folder}/layers.zarr')
    layers = stack.box((0, 0, 0), stack.shape)
    rows, cols = (slice(*map(int, text.split(':'))) for text in o.crop or ('0:99999', '0:99999'))
    return folder, um, ink, seen, layers, (rows, cols)


def drawn_label(folder, shape):
    d = np.load(f'{folder}/labelled.npz')
    drawn = np.zeros((shape[0] // 2 + 1, shape[1] // 2 + 1), np.uint8)
    drawn[d['row'] // 2, d['col'] // 2] = np.where(d['ink'], 255, 60)
    return ni.maximum_filter(drawn, 3).repeat(2, 0).repeat(2, 1)[: shape[0], : shape[1]]


def controls(o):
    folder, um, ink, seen, _, crop = opened(o)
    names = (
        'wrong side',
        '75 um further in',
        '75 um further out',
        'shuffled papyrus',
        'half a winding in',
        'half a winding out',
        'next winding in',
        'next winding out',
    )
    maps = {name: np.load(f'{folder}/control {name}.npz')['ink'] / 254 for name in names}
    window = figure.ink_window(ink, seen)
    read = maps['wrong side'] > 0  # only the tiles that hold a label were read
    tiles = [
        ('published label', drawn_label(folder, seen.shape)[crop]),
        ('this sheet', figure.grey(ink, read, *window)[crop]),
    ]
    for title, ink in maps.items():
        tiles.append((title, figure.grey(ink, ink > 0, *window)[crop]))
    figure.panel(tiles, um, 4, o.width).save(o.file)


def label(o):
    folder, um, ink, seen, layers, crop = opened(o)
    drawn = drawn_label(folder, seen.shape)
    papyrus = figure.fibres(layers, layers.shape[0] // 2)
    tiles = [
        ('papyrus, flattened', figure.grey(papyrus, seen)[crop]),
        ('ink, this tool', figure.grey(ink, seen, *figure.ink_window(ink, seen))[crop]),
        ('published label (grey: labelled, no ink)', drawn[crop]),
    ]
    figure.panel(tiles, um, 3, o.width, size=max(17, o.width // 20)).save(o.file, quality=90)


def models(o):
    _, um, _, seen, layers, crop = opened(o)
    tiles = []
    for name, ink in with_models(o.models, layers, seen, o):
        title = os.path.basename(name).replace('-int8.onnx', ', INT8 file of vesuvius-lite')
        tiles.append((title, figure.grey(ink, seen, *figure.ink_window(ink, seen))[crop]))
    figure.panel(tiles, um, o.columns, o.width).save(o.file, quality=90)


def traced(o):
    lines = []
    for block in o.what.split(','):
        with open(f'{o.blocks}/{block}/compared.json') as f:
            lines += [r for r in json.load(f) if r.get('r_touching') and r['ink_published'] >= 0.03]
        with open(f'{o.blocks}/{block}/block.json') as f:
            um = json.load(f)['um'] * 4  # 9.4 and 9.6 um are drawn at one scale
    lines.sort(key=lambda r: -r['r_whole'])
    n = len(lines) - 1
    if o.sheets:
        chosen = [(r['sheet'], r) for name in o.sheets for r in lines if r['sheet'] == name]
    else:
        names = 'best', 'upper quarter', 'median', 'lower quarter', 'worst'
        chosen = [(name, lines[round(i * n / 4)]) for i, name in enumerate(names)]
    top, bottom = [], []
    for title, r in chosen:
        d = np.load(f'{o.blocks}/{r["block"]}/ink_traced/{r["sheet"]}/compared.npz')
        seen = d['whole']
        at = np.argwhere(seen)
        here = tuple(slice(a, b + 1) for a, b in zip(at.min(0), at.max(0)))
        published = figure.grey(d['published'], seen, *figure.ink_window(d['published'], seen))
        top.append((f'{title} ({r["block"]}): published', published[here]))
        ink = figure.grey(d['traced'], seen, *figure.ink_window(d['traced'], seen))
        bottom.append((f'traced, r {r["r_whole"]:.2f}, touching {r["r_touching"]:.2f}', ink[here]))
    figure.panel(top + bottom, um, len(chosen), o.width).save(o.file)


def winding(o, strips=4, gap=60):
    """A page much wider than high, cut into strips. `what` is the folder ink.py wrote."""
    Image.MAX_IMAGE_PIXELS = None
    with open(f'{o.what}/report.json') as f:
        report = json.load(f)
    height, width = report['page_px']
    page = Image.open(f'{o.what}/{report["sheet"]}_fibres.jpg')
    width //= strips
    out = Image.new('RGB', (width, strips * (height + gap) - gap), figure.BACKGROUND)
    for i in range(strips):
        out.paste(page.crop((i * width, 0, (i + 1) * width, height)), (0, i * (height + gap)))
    scale = o.width / width
    out = out.resize((o.width, int(out.height * scale)), Image.LANCZOS)
    figure.bar(out, report['um'] / scale).save(o.file)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('kind', choices=['label', 'controls', 'models', 'traced', 'winding'])
    p.add_argument('what')
    p.add_argument('file')
    p.add_argument('--accuracy', default='out/accuracy')
    p.add_argument('--blocks', default='out/blocks')
    p.add_argument('--crop', nargs=2)
    p.add_argument('--models', nargs='*', default=[])
    p.add_argument('--sheets', nargs='*')
    p.add_argument('--columns', type=int, default=3)
    p.add_argument('--width', type=int, default=620)
    p.add_argument('--weights', default=os.path.expanduser('~/.cache/scroll-ink'))
    p.add_argument('--threads', type=int, default=os.cpu_count())
    p.set_defaults(tile=None, overlap=None, views=1, precision=None)
    o = p.parse_args()
    dict(label=label, controls=controls, models=models, traced=traced, winding=winding)[o.kind](o)


if __name__ == '__main__':
    main()
