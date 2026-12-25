#!/usr/bin/env python3
"""From the scan of a closed scroll to letters, on a real scroll, without a GPU.

    python demo.py            a piece of PHerc0139 of 5 x 11 x 11 mm
    python demo.py --wide     a larger piece, and three rows of writing instead of one or two

1. sheets/ reads the published surface prediction of the piece and separates the papyrus into sheets.
2. ink/ takes one of these sheets, reads the scan along it and runs an open ink model on the processor.

Everything goes to out/demo (or out/demo-wide); start with demo.jpg there. A second run goes on where the first one stopped.
"""

import argparse
import glob
import json
import os
import shutil
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
SCROLL = 'https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0139'
PREDICTION = SCROLL + '/representations/predictions/surfaces/20250728140407-surface-20260413222639-surface-m7-L0-th0.2.zarr'
SCAN = SCROLL + '/volumes/20250728140407-9.362um-1.2m-113keV-masked.zarr'
BOXES = {'demo': ('3456:4608', '2816:3968', '3904:4480'), 'demo-wide': ('3456:4608', '2304:4224', '3456:4480')}  # z, y, x
POINT = (4340, 3413, 4011)  # x, y, z: a place on a sheet where the writing is known to be clear


def check():
    if sys.version_info < (3, 10):
        sys.exit('This needs Python 3.10 or newer.')
    if not shutil.which(os.environ.get('CXX', 'g++')):
        sys.exit('This needs g++ and zlib: sudo apt install g++ zlib1g-dev')
    try:
        import imagecodecs, numcodecs, numpy, openvino, PIL, scipy, tifffile, urllib3  # noqa: E401, F401
    except ImportError as e:
        sys.exit(f'{e}. Install the packages first: pip install -r requirements.txt')


def run(title, log, *command):
    """Runs one tool, keeps what it prints in a file and returns the seconds."""
    print(title, end=' ', flush=True)
    start = time.time()
    with open(log, 'w') as f:
        code = subprocess.run([sys.executable, *command], stdout=f, stderr=subprocess.STDOUT).returncode
    if code:
        with open(log) as f:
            sys.exit('failed:\n' + ''.join(f.readlines()[-12:]) + f'The whole log is in {log}')
    print(f'{time.time() - start:.0f} s')


def nearest_sheet(folder):
    """The sheet that passes closest to POINT."""
    import numpy as np
    import tifffile

    best = []
    for sheet in sorted(glob.glob(folder + '/s*')):
        x, y, z = (tifffile.imread(f'{sheet}/{c}.tif') for c in 'xyz')
        here = z > 0
        best.append((np.sqrt((x[here] - POINT[0]) ** 2 + (y[here] - POINT[1]) ** 2 + (z[here] - POINT[2]) ** 2).min(), sheet))
    return min(best)[1]


def picture(out, sheet, box, page, name):
    """Left: the scan with every sheet in its own colour. Right: the ink on the sheet drawn in white."""
    from PIL import Image, ImageDraw, ImageFont

    sys.path.insert(0, HERE + '/sheets')
    import view

    left = Image.open(out + '/section.png').convert('RGB')
    draw = ImageDraw.Draw(left)
    (y0, _), (x0, _) = ([int(v) for v in b.split(':')] for b in box[1:])
    for y, x in view.cut(sheet, POINT[2]):
        draw.rectangle([x - x0 - 2, y - y0 - 2, x - x0 + 2, y - y0 + 2], fill='white')
    height, top = 1000, 44
    left.thumbnail((10000, height))
    right = Image.open(page).convert('RGB')
    right.thumbnail((1900, height))
    both = Image.new('RGB', (left.width + 20 + right.width, height + top), 'black')
    both.paste(left, (0, top))
    both.paste(right, (left.width + 20, top))
    draw, font = ImageDraw.Draw(both), ImageFont.load_default(24)
    draw.text((8, 8), 'the scan, cut into sheets', 'white', font)
    draw.text((left.width + 28, 8), 'the ink on the white sheet', 'white', font)
    both.save(name, quality=88)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--wide', action='store_true')
    p.add_argument('--threads', type=int, default=min(4, os.cpu_count() or 2))
    o = p.parse_args()
    check()
    name = 'demo-wide' if o.wide else 'demo'
    out, box, threads = f'{HERE}/out/{name}', BOXES[name], ['--threads', str(o.threads)]
    os.makedirs(out, exist_ok=True)
    start = time.time()

    z, y, x = box
    run('1. separating the papyrus into sheets ...', out + '/sheets.log',
        HERE + '/sheets/sheets.py', PREDICTION, out + '/sheets', '--z', z, '--y', y, '--x', x, *threads)  # fmt: skip
    with open(out + '/sheets/index.json') as f:
        found = json.load(f)['sheets']
    print(f'   {len(found)} sheets, {sum(s["area_cm2"] for s in found):.1f} cm2')
    sheet = nearest_sheet(out + '/sheets/sheets')
    run('2. reading the ink on one of them (the first time this downloads the model, 273 MB) ...', out + '/ink.log',
        HERE + '/ink/ink.py', 'read', sheet, SCAN, '--umbilicus', out + '/sheets/index.json', '-o', out + '/ink', *threads)  # fmt: skip
    with open(out + '/ink/report.json') as f:
        report = json.load(f)
    print(f'   {report["area_cm2"]:.1f} cm2, {report["read_mb"]:.0f} MB of the scan read')
    run('3. drawing ...', out + '/view.log',
        HERE + '/sheets/view.py', out + '/sheets', str(POINT[2]), out + '/section.png', '--scale', '1', '--box', y, x, '--under', SCAN)  # fmt: skip
    picture(out, sheet, box, f'{out}/ink/{os.path.basename(sheet)}_fibres.jpg', out + '/demo.jpg')
    print(f'Done in {time.time() - start:.0f} s. Open {os.path.relpath(out)}/demo.jpg')


if __name__ == '__main__':
    main()
