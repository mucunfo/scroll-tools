"""One published mesh drawn in the two volumes: python volumes/bench/picture.py OUT.jpg [--scroll ... --mesh ... --window ROW COL]

Three times the same piece of the same sheet: in the old volume, in the new one after volumes/move.py, and in the new one
with the coordinates left as they were. Every panel is one voxel thick, one pixel per voxel, with the same greys.
"""

import argparse
import os
import sys

import numpy as np
from PIL import Image, ImageDraw, ImageFont

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, p) for p in ('..', '../../ink')]
import sheet as sheets
from transform import Transform
from vol import Volume

BUCKET = 'https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/'
MESH = 'PHerc1447/segments/20260928183143-w058/mesh/20260928183143-on-20250521151220-8.64um.tifxyz'


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('out')
    p.add_argument('--scroll', default='PHerc1447')
    p.add_argument('--mesh', default=BUCKET + MESH)
    p.add_argument('--window', type=int, nargs=2, default=(2600, 4200), metavar=('ROW', 'COL'), help='first pixel of the page')
    p.add_argument('--size', type=int, default=640)
    p.add_argument('--greys', type=int, nargs=2, default=(40, 215))
    o = p.parse_args()

    t = Transform.load(o.scroll)
    old, new = [Volume(f'{BUCKET}{o.scroll}/volumes/{t.about[k]}-fast-q1-c64-v0.3.2.vcd3d.zarr') for k in ('old', 'new')]
    here = sheets.load(o.mesh)
    there = sheets.Sheet(here.points.copy(), here.valid, here.step)
    there.points[here.valid] = t.to_new(here.points[here.valid][:, ::-1])[:, ::-1]
    row, col = o.window
    panels, size = [], o.size
    for sheet, volume in ((here, old), (there, new), (here, new)):
        stack, mask = sheets.render(sheet, volume, half=0, roi=(row, row + size, col, col + size))
        print(f'{volume.path.rsplit("/", 1)[-1][:14]}: {mask.mean():.0%} on the sheet, standard deviation {stack[0][mask].std():.1f}')
        panels.append(stack[0].astype(float))
    alike = lambda a, b: np.corrcoef(a.ravel(), b.ravel())[0, 1]
    print(f'correlation with the first panel: moved {alike(panels[0], panels[1]):.3f}, not moved {alike(panels[0], panels[2]):.3f}')

    low, high = o.greys
    top, gap = 56, 10
    im = Image.new('RGB', (3 * size + 2 * gap, size + top), 'white')
    draw = ImageDraw.Draw(im)
    titles = 'old volume, mesh as published', 'new volume, mesh moved with move.py', 'new volume, mesh not moved'
    for k, (a, title) in enumerate(zip(panels, titles)):
        im.paste(Image.fromarray(np.clip((a - low) / (high - low) * 255, 0, 255).astype(np.uint8)), (k * (size + gap), top))
        draw.text((k * (size + gap) + 4, 14), title, 'black', ImageFont.load_default(25))
    mm = 1000 / t.about['voxel_um']
    draw.rectangle((16, top + size - 24, 16 + mm, top + size - 18), 'white')
    draw.text((16, top + size - 56), '1 mm', 'white', ImageFont.load_default(24), stroke_width=2, stroke_fill='black')
    im.save(o.out, quality=88)


if __name__ == '__main__':
    main()
