"""tifxyz sheets: load, save, measure, and render the layer stack of a sheet from the scan."""

import dataclasses
import io
import json
import os

import numpy as np

from vol import Store


@dataclasses.dataclass
class Sheet:
    """A grid of points on the papyrus.

    points  [h, w, 3] = x, y, z in voxels
    valid   [h, w] bool
    step    nominal distance between neighbouring grid points, in voxels

    The front of a sheet is the side its grid normal d(row) x d(column) points to. Seen from the front, columns run
    to the right and rows run down.
    """

    points: np.ndarray
    valid: np.ndarray
    step: float

    def scaled(self, factor):
        return Sheet(self.points * factor, self.valid, self.step * factor)

    def window(self, rows, cols):
        return Sheet(self.points[rows, cols], self.valid[rows, cols], self.step)

    def turned_over(self):
        """The same papyrus seen from the other side."""
        return Sheet(self.points[:, ::-1].copy(), self.valid[:, ::-1].copy(), self.step)

    def upside_down(self):
        """The same side, turned by 180 degrees."""
        return Sheet(self.points[::-1, ::-1].copy(), self.valid[::-1, ::-1].copy(), self.step)

    def cells(self):
        """[h-1, w-1] bool: grid cells whose four corners are valid."""
        v = self.valid
        return v[:-1, :-1] & v[1:, :-1] & v[:-1, 1:] & v[1:, 1:]

    def cell_areas(self):
        """[h-1, w-1] area of each cell in voxel^2; 0 where a corner is missing."""
        p = self.points.astype(np.float64)
        a, b, c, d = p[:-1, :-1], p[:-1, 1:], p[1:, :-1], p[1:, 1:]
        first = np.linalg.norm(np.cross(b - a, c - a), axis=-1)
        second = np.linalg.norm(np.cross(b - d, c - d), axis=-1)
        return np.where(self.cells(), (first + second) / 2, 0)

    def area_cm2(self, um):
        return float(self.cell_areas().sum()) * (um * 1e-4) ** 2

    def edges(self):
        """Mean edge vectors of each cell: (along the columns, along the rows), [h-1, w-1, 3] each."""
        p = self.points
        a, b, c, d = p[:-1, :-1], p[:-1, 1:], p[1:, :-1], p[1:, 1:]
        return (b - a + d - c) / 2, (c - a + d - b) / 2

    def stretch(self):
        """Smallest and largest singular value of the flat -> space map, one pair per cell; 1 and 1 = no distortion."""
        u, v = (e[self.cells()] / self.step for e in self.edges())
        uu, uv, vv = (u * u).sum(-1), (u * v).sum(-1), (v * v).sum(-1)
        mean = (uu + vv) / 2
        spread = np.sqrt(((uu - vv) / 2) ** 2 + uv * uv)
        return np.sqrt(np.maximum(mean - spread, 0)), np.sqrt(mean + spread)

    def normals(self):
        """Unit normal at every grid point, from its valid neighbours only."""

        def difference(axis):
            total = np.zeros(self.points.shape, np.float64)
            low, high = [slice(None)] * 2, [slice(None)] * 2
            low[axis], high[axis] = slice(0, -1), slice(1, None)
            low, high = tuple(low), tuple(high)
            both = (self.valid[low] & self.valid[high])[..., None]
            step = np.where(both, self.points[high].astype(np.float64) - self.points[low], 0)
            total[low] += step
            total[high] += step
            return total

        n = np.cross(difference(0), difference(1))
        length = np.linalg.norm(n, axis=-1, keepdims=True)
        return np.where(length > 1e-9, n / np.maximum(length, 1e-9), 0).astype(np.float32)


def load(path):
    """Read a tifxyz folder (local or web address)."""
    import tifffile

    store = Store(path)
    axes = []
    for name in 'xyz':
        data = store(f'{name}.tif')
        if data is None:
            raise FileNotFoundError(f'{path}: not a tifxyz folder ({name}.tif is missing)')
        axes.append(tifffile.imread(io.BytesIO(data)))
    points = np.stack(axes, -1).astype(np.float32)
    valid = np.isfinite(points).all(-1) & (points > 0).all(-1)
    scale = json.loads(store('meta.json') or b'{}').get('scale', 0.05)
    scale = scale[0] if isinstance(scale, (list, tuple)) else scale
    return Sheet(points, valid, 1 / float(scale))


def noted_side(path):
    """What `save` was told about the written side of this sheet, {} when nothing"""
    return json.loads(Store(path)('meta.json') or b'{}').get('written_side') or {}


def save(path, sheet, name, um=None, written_side=None):
    import tifffile

    os.makedirs(path, exist_ok=True)
    points = np.where(sheet.valid[..., None], sheet.points, -1).astype(np.float32)
    for i, axis in enumerate('xyz'):
        tifffile.imwrite(f'{path}/{axis}.tif', points[..., i], compression='zlib')
    inside = points[sheet.valid]
    meta = {
        'format': 'tifxyz',
        'type': 'seg',
        'uuid': name,
        'scale': [1 / sheet.step, 1 / sheet.step],
        'bbox': [inside.min(0).tolist(), inside.max(0).tolist()],
    }
    if um:
        meta['area_cm2'] = sheet.area_cm2(um)
    if written_side:
        meta['written_side'] = written_side
    with open(f'{path}/meta.json', 'w') as f:
        json.dump(meta, f, indent=1)


def page_size(sheet):
    """Height and width of the rendered page, one pixel per voxel."""
    return tuple(int(round(n * sheet.step)) for n in sheet.valid.shape)


def render(sheet, volume, half=16, offset=None, roi=None, tile=128):
    """Layer stack uint8 [2 half + 1, H, W] at one pixel per voxel, and the pixel mask.

    Layer half + k lies k voxels along the normal, so the front is at the end of the stack, as in the published surface
    volumes. offset: a number, or a grid [h, w], of voxels to move the surface along its normal first. roi: (row0, row1,
    col0, col1) in pixels.
    """
    height, width = page_size(sheet)
    row0, row1, col0, col1 = roi or (0, height, 0, width)
    row1, col1 = min(row1, height), min(col1, width)
    stack = np.zeros((2 * half + 1, row1 - row0, col1 - col0), np.uint8)
    mask = np.zeros(stack.shape[1:], bool)

    normals = sheet.normals()
    surface = sheet.points
    if offset is not None:
        surface = surface + normals * (offset[..., None] if np.ndim(offset) else np.float32(offset))
    layers = np.arange(-half, half + 1, dtype=np.float32)
    cells = sheet.cells()
    h, w = sheet.valid.shape

    for row in range(row0, row1, tile):
        for col in range(col0, col1, tile):
            y = (np.arange(row, min(row + tile, row1)) + 0.5) / sheet.step  # pixel centres, in grid units
            x = (np.arange(col, min(col + tile, col1)) + 0.5) / sheet.step
            iy = np.minimum(y.astype(int), h - 2)
            ix = np.minimum(x.astype(int), w - 2)
            inside = cells[iy][:, ix] & (y <= h - 1)[:, None] & (x <= w - 1)[None]
            if not inside.any():
                continue
            fy = (y - iy)[:, None, None].astype(np.float32)
            fx = (x - ix)[None, :, None].astype(np.float32)

            def bilinear(grid):
                top = grid[iy][:, ix] * (1 - fx) + grid[iy][:, ix + 1] * fx
                bottom = grid[iy + 1][:, ix] * (1 - fx) + grid[iy + 1][:, ix + 1] * fx
                return top * (1 - fy) + bottom * fy

            p, n = bilinear(surface), bilinear(normals)
            n /= np.maximum(np.linalg.norm(n, axis=-1, keepdims=True), 1e-6)
            part = (slice(row - row0, row - row0 + len(y)), slice(col - col0, col - col0 + len(x)))
            stack[(slice(None),) + part] = volume.sample(p[..., ::-1], n[..., ::-1], layers, inside)
            mask[part] = inside
    return stack, mask
