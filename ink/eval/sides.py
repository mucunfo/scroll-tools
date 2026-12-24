"""How often is the written side right? The reference is the front of the published meshes, half of them turned over first.

  python eval/sides.py axis      pieces of 9 mm of the published windings of PHerc0139, with the published umbilicus.json
  python eval/sides.py groups    all windings in random blocks of PHerc0139, geometry alone (no scan, no umbilicus)
  python eval/sides.py single    one window of 7.5 mm of published meshes of 11 scrolls, scan but no umbilicus, on its own

Sheets traced on a processor, in groups and with the scan, are tested by sheets_vs_published.py.
"""

import argparse
import json
import sys

import numpy as np

from labels import HERE
import face
import sheet as sheets
from vol import Volume

BUCKET = 'https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com'
UMBILICUS = f'{BUCKET}/PHerc0139/representations/umbilicus/20260102150214-umbilicus-20260826112529.json'
SCAN = 'PHerc0139/volumes/20250728140407-9.362um-1.2m-113keV-masked.zarr'
HELD_OUT = 5229, 6341
UM = 9.362


class Count:
    def __init__(self):
        self.right = self.wrong = self.open = 0

    def add(self, side, turned):
        if not side.decided:
            self.open += 1
        elif side.front != turned:
            self.right += 1
        else:
            self.wrong += 1

    def __str__(self):
        return f'{self.right} right, {self.wrong} wrong, {self.open} not decided'


def windings():
    """Published windings of PHerc0139, without the held-out range."""
    with open(f'{HERE}/../../sheets/bench/references.json') as f:
        for name, _, path in json.load(f)['PHerc0139']:
            sheet = sheets.load(f'{BUCKET}/{path}')
            z = sheet.points[..., 2]
            sheet.valid &= ~((z >= HELD_OUT[0] - 40) & (z < HELD_OUT[1] + 40))
            yield name, sheet


def with_axis(o, random):
    axis, count = face.load_axis(o.umbilicus, SCAN, UM, o.umbilicus_um), Count()
    for _, sheet in windings():
        for _ in range(6):
            row, col = (int(random.integers(0, max(1, n - 50))) for n in sheet.valid.shape)
            piece = sheet.window(slice(row, row + 50), slice(col, col + 50))
            if piece.valid.mean() < 0.8:
                continue
            turned = random.random() < 0.5
            count.add(face.decide([piece.turned_over() if turned else piece], UM, axis=axis)[0], turned)
    print('pieces with the published axis:', count)


def in_groups(o, random):
    whole = [sheet for _, sheet in windings()]
    points = np.concatenate([s.points[s.valid][::50] for s in whole])
    for size in (1024, 2048, 3072):
        blocks, pieces = Count(), Count()
        for _ in range(o.blocks):
            corner = points[random.integers(len(points))] - random.integers(0, size, 3)
            group, turned = [], []
            for sheet in whole:
                inside = sheet.valid & ((sheet.points >= corner) & (sheet.points < corner + size)).all(-1)
                at = np.argwhere(inside)
                if len(at) < 30:
                    continue
                part = sheet.window(*(slice(a, b + 1) for a, b in zip(at.min(0), at.max(0))))
                part.valid = inside[tuple(slice(a, b + 1) for a, b in zip(at.min(0), at.max(0)))]
                if min(part.valid.shape) < 4 or not part.cells().any():
                    continue
                turned.append(random.random() < 0.5)
                group.append(part.turned_over() if turned[-1] else part)
            if not group:
                continue
            sides = face.decide(group, UM)
            wrong = [s.front == t for s, t in zip(sides, turned)]
            for side, over in zip(sides, turned):
                pieces.add(side, over)
            area = np.array([s.cell_areas().sum() for s in group])
            most = area[wrong].sum() > area.sum() / 2
            blocks.add(face.Side(not most, sides[int(area.argmax())].decided, {}), False)
        print(f'blocks of {size} voxels: {blocks};  sheets in them: {pieces}', flush=True)


def alone(o, random):
    with open(f'{HERE}/meshes.json') as f:
        meshes = json.load(f)
    count = Count()
    for mesh in meshes:
        scale = 2.0 ** -mesh['level']
        hold = [tuple(float(z) * scale for z in text.split(':')) for text in mesh.get('hold_out', [])]
        sheet = sheets.load(mesh['mesh']).scaled(scale)
        sheet = sheet.window(*(slice(*map(int, text.split(':'))) for text in mesh['cells']))
        for low, high in hold:
            z = sheet.points[..., 2]
            sheet.valid &= ~((z >= low - 40) & (z < high + 40))
        if not sheet.cells().any():
            continue
        turned = random.random() < 0.5
        volume = Volume(mesh['volume'], mesh['level'], cache_mb=300, hold=hold)
        side = face.decide([sheet.turned_over() if turned else sheet], mesh['um'], volume)[0]
        count.add(side, turned)
        verdict = 'open' if not side.decided else 'right' if side.front != turned else 'WRONG'
        print(mesh['scroll'], mesh['mesh'].split('/')[-2][:14], verdict, side.evidence, flush=True)
    print('single published sheets, no axis:', count)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('test', choices=['axis', 'groups', 'single'])
    p.add_argument('--umbilicus', default=UMBILICUS)
    p.add_argument('--umbilicus-um', type=float)
    p.add_argument('--blocks', type=int, default=40)
    o = p.parse_args()
    dict(axis=with_axis, groups=in_groups, single=alone)[o.test](o, np.random.default_rng(3))


if __name__ == '__main__':
    sys.exit(main())
