"""Published ink labels, and the agreement of an ink map with them.

A label is drawn on the grid of a published tifxyz mesh. The page this tool writes has its own grid, so the two are
matched in space: every labelled point is put in 3-D through the published mesh and takes the value of the page pixel
that lies there.
"""

import io
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import sheet as sheets
from vol import Store

FAR = 2.5  # voxels: a labelled point further than this from every pixel of the page is not on the page
HERE = os.path.dirname(os.path.abspath(__file__))


def windows(names=(), role=None):
    with open(f'{HERE}/windows.json') as f:
        found = json.load(f)
    if names:
        found = [w for name in names for w in found if w['name'] == name]
    return [w for w in found if role in (None, w['role'])]


def read_mask(url, row0, row1, col0, col1):
    """Part of a published label: zarr v3, one shard for the whole array, blosc inside. -> bool array"""
    import numcodecs

    store = Store(url)
    meta = json.loads(store('0/zarr.json'))
    codec = meta['codecs'][0]
    assert codec['name'] == 'sharding_indexed'
    chunk = codec['configuration']['chunk_shape'][0]
    shard = meta['chunk_grid']['configuration']['chunk_shape']
    assert all(s >= n for s, n in zip(shard, meta['shape'])), 'expected a single shard'
    data = store('0/c/0/0')
    per = [s // chunk for s in shard]
    count = per[0] * per[1]
    index = np.frombuffer(data[-16 * count - 4 : -4], '<u8').reshape(per + [2])

    out = np.zeros((row1 - row0, col1 - col0), bool)
    for i in range(max(row0, 0) // chunk, min(-(-row1 // chunk), per[0])):
        for j in range(max(col0, 0) // chunk, min(-(-col1 // chunk), per[1])):
            offset, size = map(int, index[i, j])
            if offset == 2**64 - 1:
                continue
            part = np.frombuffer(numcodecs.blosc.decompress(data[offset : offset + size]), np.uint8)
            part = part.reshape(chunk, chunk)
            top, left = max(row0, i * chunk), max(col0, j * chunk)
            bottom, right = min(row1, (i + 1) * chunk), min(col1, (j + 1) * chunk)
            source = part[top - i * chunk : bottom - i * chunk, left - j * chunk : right - j * chunk]
            out[top - row0 : bottom - row0, left - col0 : right - col0] = source > 0
    return out


def read_picture(folder, name):
    from PIL import Image

    Image.MAX_IMAGE_PIXELS = None
    return np.array(Image.open(io.BytesIO(Store(folder)(name))).convert('L'))


def labelled_points(window):
    """-> points [n, 3] (x, y, z in voxels of the level that is read), ink [n], spacing of the points in voxels"""
    grid = sheets.load(window['mesh'])
    for text in window.get('hold_out', []):
        low, high = map(float, text.split(':'))
        margin = 40 * 2 ** window['level']
        z = grid.points[..., 2]
        grid.valid &= ~((z >= low - margin) & (z < high + margin))
    grid = grid.scaled(2.0 ** -window['level'])
    step = window['label_step']  # label pixels per cell of the grid
    rows, cols = (tuple(map(int, text.split(':'))) for text in window['cells'])
    r0, r1, c0, c1 = (int(v * step) for v in (rows[0], rows[1] - 1, cols[0], cols[1] - 1))
    if window['labels'].endswith('/labels'):  # two pictures
        folder = window['labels']
        load = lambda name: read_picture(folder, name)[r0:r1, c0:c1]
        ink, seen = load('inklabels.png') > 127, load('mask.png') > 0
    else:
        ink, seen = (
            read_mask(f'{window["labels"]}{name}.zarr', r0, r1, c0, c1) for name in ('inklabels', 'supervision')
        )
    every = max(1, round(2 * step / grid.step))  # one point for every 2 voxels
    ink, seen = ink[::every, ::every], seen[::every, ::every]
    row, col = np.nonzero(seen)
    y, x = (r0 + row * every + 0.5) / step, (c0 + col * every + 0.5) / step
    points, good = interpolate(grid, y, x)
    return points[good], ink[row[good], col[good]], every * grid.step / step


def interpolate(grid, y, x):
    """Points of a sheet at fractional rows and columns. -> [n, 3], bool [n]"""
    height, width = grid.valid.shape
    i = np.clip(np.floor(y).astype(int), 0, height - 2)
    j = np.clip(np.floor(x).astype(int), 0, width - 2)
    ok, p = grid.valid, grid.points
    good = ok[i, j] & ok[i + 1, j] & ok[i, j + 1] & ok[i + 1, j + 1]
    good &= (y >= 0) & (x >= 0) & (y <= height - 1) & (x <= width - 1)
    a, b = (y - i)[:, None], (x - j)[:, None]
    top = p[i, j] * (1 - b) + p[i, j + 1] * b
    bottom = p[i + 1, j] * (1 - b) + p[i + 1, j + 1] * b
    return (top * (1 - a) + bottom * a).astype(np.float32), good


def page_points(page, seen, every=1):
    """3-D point of every page pixel that was read. -> points, rows, cols"""
    row, col = np.nonzero(seen[::every, ::every])
    row, col = row * every, col * every
    points, good = interpolate(page, (row + 0.5) / page.step, (col + 0.5) / page.step)
    return points[good], row[good], col[good]


def match(points, page, seen):
    """For labelled points: the page pixel at the same place. -> rows, cols, bool: is there one?"""
    from scipy.spatial import cKDTree

    there, row, col = page_points(page, seen)
    low, high = points.min(0) - FAR, points.max(0) + FAR
    near = ((there >= low) & (there <= high)).all(1)
    there, row, col = there[near], row[near], col[near]
    if not len(there):
        return np.zeros(len(points), int), np.zeros(len(points), int), np.zeros(len(points), bool)
    distance, index = cKDTree(there).query(points, distance_upper_bound=FAR)
    found = np.isfinite(distance)
    index = np.where(found, index, 0)
    return row[index], col[index], found


def auc(value, ink):
    """Area under the ROC curve and average precision, exact for up to 65,536 different values."""
    levels, value = np.unique(value, return_inverse=True)
    yes = np.bincount(value[ink], minlength=len(levels))[::-1].astype(float)
    no = np.bincount(value[~ink], minlength=len(levels))[::-1].astype(float)
    true, false = np.cumsum(yes), np.cumsum(no)
    area = np.trapezoid(np.r_[0, true / true[-1]], np.r_[0, false / false[-1]])
    precision = true / np.maximum(true + false, 1)
    return float(area), float((yes / true[-1] * precision).sum())


def load_page(folder, name, level):
    """The sheet as it was read (voxels of the level that was read), its ink map in 0..1 and the pixels that were read."""
    import tifffile

    page = sheets.load(f'{folder}/{name}.tifxyz').scaled(2.0**-level)
    ink = tifffile.imread(f'{folder}/{name}_ink.tif')
    return page, (np.maximum(ink, 1) - 1) / 254, ink > 0
