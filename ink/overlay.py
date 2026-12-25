#!/usr/bin/env python3
"""Puts ink maps back into the scan, as a volume that VC3D shows over the papyrus.

    python overlay.py out/w00 [more folders ...] -o ink.zarr

Each folder is one that ink.py wrote (NAME.tifxyz, NAME_ink.tif and report.json). The result is an OME-Zarr on the grid
of the scan: the ink probability, 1 to 255, in the voxels within --thick of the sheet and 0 everywhere else. Only the
chunks that a sheet touches are written.

In VC3D: File > Attach Volume..., the result, then choose it as the overlay volume. The ink shows on the flat sheet and
on every slice.
"""

import argparse
import glob
import json
import os
import shutil
import sys

import numcodecs
import numpy as np

import sheet as sheets
from vol import Volume

CHUNK = 128
TILE = 256
MARK = 'scroll-tools ink/overlay.py'


class Level:
    """One pyramid level, uint8, written to `folder` chunk by chunk. Only touched chunks exist, and only those that can
    still change are in memory. Two values for one voxel: the larger stays. `coarser` is the next level, fed from this one.
    """

    def __init__(self, folder, shape, coarser=None):
        self.folder, self.shape, self.coarser, self.chunks, self.count = folder, tuple(shape), coarser, {}, 0
        self.codec = numcodecs.Blosc('zstd', 3, numcodecs.Blosc.SHUFFLE)
        os.makedirs(folder)
        meta = dict(zarr_format=2, shape=self.shape, chunks=[CHUNK] * 3, dtype='|u1', fill_value=0, order='C')
        meta.update(compressor=self.codec.get_config(), filters=None, dimension_separator='/')
        with open(f'{folder}/.zarray', 'w') as f:
            json.dump(meta, f)

    def add(self, voxels, values):
        """voxels [n, 3] int, as z, y, x; values [n] uint8"""
        if not len(voxels):
            return
        if voxels.min() < 0 or (voxels.max(0) >= self.shape).any():
            inside = ((voxels >= 0) & (voxels < self.shape)).all(1)
            return self.add(voxels[inside], values[inside])
        index = voxels // CHUNK
        code = np.ravel_multi_index(index.T, [-(-n // CHUNK) for n in self.shape])
        order = np.argsort(code, kind='stable')
        cuts = np.flatnonzero(np.diff(code[order])) + 1
        for part in np.split(order, cuts):
            chunk = self.chunks.setdefault(tuple(index[part[0]].tolist()), np.zeros((CHUNK,) * 3, np.uint8))
            z, y, x = (voxels[part] % CHUNK).T
            np.maximum.at(chunk.reshape(-1), (z * CHUNK + y) * CHUNK + x, values[part])

    def add_finer(self, index, chunk):
        """A finished chunk of the finer level: every second voxel, each the largest of eight, so that a thin sheet does
        not fade out on the coarse levels."""
        small, n = np.maximum(chunk[::2], chunk[1::2]), CHUNK // 2
        small = np.maximum(small[:, ::2], small[:, 1::2])
        small = np.maximum(small[..., ::2], small[..., 1::2])
        target = self.chunks.setdefault(tuple(i // 2 for i in index), np.zeros((CHUNK,) * 3, np.uint8))
        target[tuple(slice(i % 2 * n, i % 2 * n + n) for i in index)] = small

    def finish(self, z=None):
        """Nothing more will come below slice z (None: nothing at all): writes the chunks that are done and forgets them."""
        layers = None if z is None else max(int(z), 0) // CHUNK
        for index in [i for i in self.chunks if layers is None or i[0] < layers]:
            chunk = self.chunks.pop(index)
            name = self.folder + '/' + '/'.join(map(str, index))
            os.makedirs(os.path.dirname(name), exist_ok=True)
            with open(name, 'wb') as f:
                f.write(self.codec.encode(chunk))
            self.count += 1
            if self.coarser:
                self.coarser.add_finer(index, chunk)
        if self.coarser:
            self.coarser.finish(None if z is None else layers * CHUNK // 2)


class Painter:
    """One page, painted tile by tile into the voxels within `thick` of its sheet."""

    def __init__(self, sheet, page, thick, depth=0.0):
        """page [H, W], 0 = no papyrus; depth: how far along the normal of the sheet the page was read"""
        self.sheet, self.page, self.thick = sheet, page, thick
        self.normals, self.cells = sheet.normals(), sheet.cells()
        self.surface = sheet.points + self.normals * np.float32(depth)

    def tiles(self):
        """(lowest slice it can touch, row, column) of every tile with papyrus"""
        h, w = self.sheet.valid.shape
        z = np.where(self.sheet.valid, self.surface[..., 2], np.inf)
        for row in range(0, self.page.shape[0], TILE):
            for col in range(0, self.page.shape[1], TILE):
                if self.page[row : row + TILE, col : col + TILE].any():
                    i, j = (min(int(a / self.sheet.step), n - 2) for a, n in ((row, h), (col, w)))
                    i1, j1 = (int((a + TILE) / self.sheet.step) + 2 for a in (row, col))
                    low = float(z[i:i1, j:j1].min())
                    if low < np.inf:
                        yield low - self.thick - 1, row, col

    def paint(self, target, row, col):
        h, w = self.sheet.valid.shape
        page = self.page[row : row + TILE, col : col + TILE]
        # two samples per pixel each way: one leaves holes where the sheet runs across the voxels
        y, x = (a + (np.arange(2 * n) + 0.5) / 2 for a, n in zip((row, col), page.shape))
        y, x = np.meshgrid(y, x, indexing='ij')
        values = page.repeat(2, 0).repeat(2, 1)
        y, x = y / self.sheet.step, x / self.sheet.step
        iy, ix = np.minimum(y.astype(int), h - 2), np.minimum(x.astype(int), w - 2)
        here = (values > 0) & self.cells[iy, ix]
        iy, ix, values = iy[here], ix[here], values[here]
        fy, fx = ((a[here] - i)[:, None].astype(np.float32) for a, i in ((y, iy), (x, ix)))

        def between(grid):
            top = grid[iy, ix] * (1 - fx) + grid[iy, ix + 1] * fx
            return top * (1 - fy) + (grid[iy + 1, ix] * (1 - fx) + grid[iy + 1, ix + 1] * fx) * fy

        p, n = between(self.surface), between(self.normals)
        n /= np.maximum(np.linalg.norm(n, axis=-1, keepdims=True), 1e-6)
        for depth in np.linspace(-self.thick, self.thick, 2 * int(np.ceil(2 * self.thick)) + 1, dtype=np.float32):
            target.add(np.rint(p + depth * n).astype(np.int64)[:, ::-1], values)


def fits(sheet, page):
    """Is the papyrus of the page where the grid of the sheet has cells?"""
    (h, w), (rows, cols) = sheet.valid.shape, page.shape
    y, x = (np.arange(rows) + 0.5) / sheet.step, (np.arange(cols) + 0.5) / sheet.step
    grid = sheet.cells()[np.minimum(y.astype(int), h - 2)][:, np.minimum(x.astype(int), w - 2)]
    grid &= (y <= h - 1)[:, None] & (x <= w - 1)[None]
    return np.count_nonzero((page > 0) & ~grid) <= 1e-3 * np.count_nonzero(page)


def read_folder(folder, other_side=False):
    """-> report, sheet in voxels of the level that was read, ink map"""
    import tifffile

    with open(f'{folder}/report.json') as f:
        report = json.load(f)
    name = report['sheet']
    sheet = sheets.load(f'{folder}/{name}.tifxyz').scaled(0.5 ** report['level'])
    if not report.get('face_decided', True):
        shown = 'the other side' if other_side else 'one side; --other-side shows the other'
        print(f'{name}: ink.py could not decide which side is written. This is {shown}')
    if other_side and not report.get('face_decided', True):
        page = tifffile.imread(f'{folder}/{name}_other_side_ink.tif')[:, ::-1]  # that picture is mirrored
    else:
        page = tifffile.imread(f'{folder}/{name}_ink.tif')
    if not fits(sheet, page):
        raise ValueError(
            f'{folder}: the ink map does not lie on its sheet. Pages read with --turn before 26 December 2026 were off by '
            'one cell of the grid: read the sheet again with ink.py'
        )
    return report, sheet, page


def shapes_of(volume):
    """Shape of every level of the scan, from its own files."""
    shapes = []
    while True:
        try:
            level = Volume(volume, len(shapes))
        except FileNotFoundError:
            break
        shapes.append(level.shape)
        if not level.prefix:  # one array without levels
            break
    if not shapes:
        raise FileNotFoundError(f'{volume}: no zarr levels')
    return shapes


def is_overlay(folder):
    """Did this program write it? Nothing else is ever replaced."""
    try:
        with open(f'{folder}/.zattrs') as f:
            return json.load(f).get('written_by') == MARK
    except (OSError, ValueError, AttributeError):
        return False


def build(folders, out, thick=3.0, overwrite=False, other_side=False):
    """Writes the overlay volume. -> the number of chunks of its finest level"""
    if os.path.lexists(out):
        if not overwrite:
            raise ValueError(f'{out} exists (--overwrite replaces it)')
        if not is_overlay(out):
            raise ValueError(f'{out} exists and was not written by overlay.py: it stays')
    pages = [read_folder(f, other_side) for f in folders]
    reports = [report for report, _, _ in pages]
    if len({(r['volume'].rstrip('/'), r['level']) for r in reports}) > 1:
        raise ValueError('these sheets were not all read from the same scan and level')
    volume, level = reports[0]['volume'].rstrip('/'), reports[0]['level']
    shapes = shapes_of(volume)
    part = f'{out}.{os.getpid()}.part'
    os.makedirs(part)
    try:
        ink = None
        for k in reversed(range(level, len(shapes))):
            ink = Level(f'{part}/{k}', shapes[k], ink)
        painters = [Painter(sheet, page, thick, report.get('depth', 0.0)) for report, sheet, page in pages]
        # from the lowest slice up, so that finished chunks can leave the memory
        for low, i, row, col in sorted((low, i, row, col) for i, p in enumerate(painters) for low, row, col in p.tiles()):
            ink.finish(low)
            painters[i].paint(ink, row, col)
        ink.finish()
        if not ink.count:
            raise ValueError('no ink map falls inside the scan')

        # the levels keep the numbers of the scan: a map made at level 2 has folders 2, 3, 4 ... and still lies on level 0
        scales = {k: [dict(type='scale', scale=[2.0**k] * 3)] for k in range(level, len(shapes))}
        sets = [dict(path=str(k), coordinateTransformations=scale) for k, scale in scales.items()]
        scan = dict(version='0.4', axes=[dict(name=a, type='space') for a in 'zyx'], datasets=sets)
        name = os.path.basename(out).removesuffix('.zarr')
        for file, content in (
            ('.zgroup', dict(zarr_format=2)),
            ('.zattrs', dict(multiscales=[scan], source=volume, written_by=MARK)),
            ('meta.json', dict(name=name, voxelsize=reports[0]['um'] / 2**level)),
        ):
            with open(f'{part}/{file}', 'w') as f:
                json.dump(content, f, indent=1)
        if os.path.lexists(out):
            shutil.rmtree(out)
        os.rename(part, out)
    finally:
        shutil.rmtree(part, ignore_errors=True)
    return ink.count


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('folder', nargs='+', help='a folder written by ink.py read, or a folder of them written by ink.py batch')
    p.add_argument('-o', '--out', required=True, help='the volume to write, NAME.zarr')
    p.add_argument('--thick', type=float, default=3, help='voxels painted on each side of the sheet, default 3')
    p.add_argument('--other-side', action='store_true', help='where ink.py did not decide the side, show the second map')
    p.add_argument('--overwrite', action='store_true', help='replace a volume that this program wrote')
    o = p.parse_args()
    out = o.out.rstrip('/')
    folders = []
    for f in o.folder:
        single = os.path.isfile(f'{f}/report.json')
        folders += [f] if single else sorted(map(os.path.dirname, glob.glob(f'{glob.escape(f)}/*/report.json')))
    if not folders:
        sys.exit('no report.json there: give a folder that ink.py wrote')
    try:
        count = build(folders, out, o.thick, o.overwrite, o.other_side)
    except (ValueError, FileNotFoundError) as e:
        sys.exit(str(e))
    print(f'{len(folders)} sheets, {count} chunks: {out}')


if __name__ == '__main__':
    main()
