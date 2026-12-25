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

import numpy as np

import sheet as sheets
from vol import Volume

CHUNK = 128


class Sparse:
    """A uint8 volume of which only the touched chunks are in memory. Writing keeps the larger value."""

    def __init__(self, shape):
        self.shape, self.chunks = tuple(shape), {}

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

    def half(self, shape):
        """Every second voxel, each the largest of eight, so that a thin sheet does not fade out on the coarse levels."""
        out, n = Sparse(shape), CHUNK // 2
        for index, chunk in self.chunks.items():
            small = np.maximum(chunk[::2], chunk[1::2])
            small = np.maximum(small[:, ::2], small[:, 1::2])
            small = np.maximum(small[..., ::2], small[..., 1::2])
            target = out.chunks.setdefault(tuple(i // 2 for i in index), np.zeros((CHUNK,) * 3, np.uint8))
            target[tuple(slice(i % 2 * n, i % 2 * n + n) for i in index)] = small
        return out

    def write(self, folder):
        import numcodecs

        codec = numcodecs.Blosc('zstd', 3, numcodecs.Blosc.SHUFFLE)
        os.makedirs(folder)
        meta = dict(zarr_format=2, shape=self.shape, chunks=[CHUNK] * 3, dtype='|u1', compressor=codec.get_config(),
                    fill_value=0, order='C', filters=None, dimension_separator='/')  # fmt: skip
        with open(f'{folder}/.zarray', 'w') as f:
            json.dump(meta, f)
        for (z, y, x), chunk in self.chunks.items():
            os.makedirs(f'{folder}/{z}/{y}', exist_ok=True)
            with open(f'{folder}/{z}/{y}/{x}', 'wb') as f:
                f.write(codec.encode(chunk))


def paint(target, sheet, ink, thick, tile=256):
    """The pixels of a page [H, W], 0 = no papyrus, into the voxels within `thick` of the sheet."""
    normals, cells = sheet.normals(), sheet.cells()
    h, w = sheet.valid.shape
    depths = np.linspace(-thick, thick, 2 * int(np.ceil(2 * thick)) + 1, dtype=np.float32)
    for row in range(0, ink.shape[0], tile):
        for col in range(0, ink.shape[1], tile):
            page = ink[row : row + tile, col : col + tile]
            if not page.any():
                continue
            # two samples per pixel each way: one leaves holes where the sheet runs across the voxels
            y, x = (a + (np.arange(2 * n) + 0.5) / 2 for a, n in zip((row, col), page.shape))
            y, x = np.meshgrid(y, x, indexing='ij')
            values = page.repeat(2, 0).repeat(2, 1)
            y, x = y / sheet.step, x / sheet.step
            iy, ix = np.minimum(y.astype(int), h - 2), np.minimum(x.astype(int), w - 2)
            here = (values > 0) & cells[iy, ix]
            iy, ix, values = iy[here], ix[here], values[here]
            fy, fx = ((a[here] - i)[:, None].astype(np.float32) for a, i in ((y, iy), (x, ix)))

            def between(grid):
                top = grid[iy, ix] * (1 - fx) + grid[iy, ix + 1] * fx
                return top * (1 - fy) + (grid[iy + 1, ix] * (1 - fx) + grid[iy + 1, ix + 1] * fx) * fy

            p, n = between(sheet.points), between(normals)
            n /= np.maximum(np.linalg.norm(n, axis=-1, keepdims=True), 1e-6)
            for depth in depths:
                target.add(np.rint(p + depth * n).astype(np.int64)[:, ::-1], values)


def read_folder(folder):
    """-> report, sheet in voxels of the level that was read, ink map"""
    import tifffile

    with open(f'{folder}/report.json') as f:
        report = json.load(f)
    name = report['sheet']
    sheet = sheets.load(f'{folder}/{name}.tifxyz').scaled(0.5 ** report['level'])
    return report, sheet, tifffile.imread(f'{folder}/{name}_ink.tif')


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


def build(folders, out, thick=3.0):
    """Writes the overlay volume. -> the number of chunks of its finest level"""
    pages = [read_folder(f) for f in folders]
    reports = [report for report, _, _ in pages]
    if len({(r['volume'].rstrip('/'), r['level']) for r in reports}) > 1:
        raise ValueError('these sheets were not all read from the same scan and level')
    volume, level = reports[0]['volume'].rstrip('/'), reports[0]['level']
    um = reports[0]['um'] / 2**level
    shapes = shapes_of(volume)
    ink = Sparse(shapes[level])
    for _, sheet, page in pages:
        paint(ink, sheet, page, thick)
    if not ink.chunks:
        raise ValueError('no ink map falls inside the scan')

    count = len(ink.chunks)
    os.makedirs(out)
    sets = [dict(path=str(k), coordinateTransformations=[dict(type='scale', scale=[2.0**k] * 3)]) for k in range(level, len(shapes))]
    axes = [dict(name=a, type='space') for a in 'zyx']
    # the levels keep the numbers of the scan: a map made at level 2 has folders 2, 3, 4 ... and still lies on level 0
    for name, content in (
        ('.zgroup', dict(zarr_format=2)),
        ('.zattrs', dict(multiscales=[dict(version='0.4', axes=axes, datasets=sets)], source=volume)),
        ('meta.json', dict(name=os.path.basename(out).removesuffix('.zarr'), voxelsize=um)),
    ):
        with open(f'{out}/{name}', 'w') as f:
            json.dump(content, f, indent=1)
    for k in range(level, len(shapes)):
        ink = ink if k == level else ink.half(shapes[k])
        ink.write(f'{out}/{k}')
    return count


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('folder', nargs='+', help='a folder written by ink.py read, or a folder of them written by ink.py batch')
    p.add_argument('-o', '--out', required=True, help='the volume to write, NAME.zarr')
    p.add_argument('--thick', type=float, default=3, help='voxels painted on each side of the sheet, default 3')
    p.add_argument('--overwrite', action='store_true')
    o = p.parse_args()
    out = o.out.rstrip('/')
    folders = []
    for f in o.folder:
        single = os.path.isfile(f'{f}/report.json')
        folders += [f] if single else sorted(map(os.path.dirname, glob.glob(f'{glob.escape(f)}/*/report.json')))
    if not folders:
        sys.exit('no report.json there: give a folder that ink.py wrote')
    if os.path.exists(out):
        if not o.overwrite or not os.path.isfile(f'{out}/.zgroup'):
            sys.exit(f'{out} exists' + ('' if o.overwrite else ' (--overwrite replaces it)'))
        shutil.rmtree(out)
    print(f'{len(folders)} sheets, {build(folders, out, o.thick)} chunks: {out}')


if __name__ == '__main__':
    main()
