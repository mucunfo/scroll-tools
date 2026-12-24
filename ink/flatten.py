"""Flattening: lay a curved sheet flat with as little distortion as possible (as-rigid-as-possible, ARAP).

Every connected piece of a sheet is flattened on its own, then the pieces are put back on one page near where they were.
The unknowns are the flat positions of the nodes of a coarse lattice laid over the grid, about 20 voxels apart, so a mesh
with a fine step costs no more memory than one with the usual step of 20.
"""

import numpy as np
from scipy import ndimage as ni
from scipy.signal import fftconvolve
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import splu

from sheet import Sheet

NODE_SPACING = 20.0  # voxels
MAX_NODES = 150_000  # a bigger piece gets a wider lattice, so the solver stays under 1 GB
GAP = 2  # free grid cells between two pieces on the page
BATCH = 400_000  # triangles drawn at once

# Corners of a cell: 0 = itself, 1 = next column, 2 = next row, 3 = both. Both diagonals are used, so none is preferred.
TRIANGLES = ((0, 1, 3), (0, 3, 2), (0, 1, 2), (1, 3, 2))
EDGES = ((1, 2, 0), (2, 0, 1), (0, 1, 2))  # two ends of an edge and the corner opposite to it


def flatten(sheet, min_area=0.0):
    """-> (flat Sheet, number of pieces kept, number left out). Pieces under min_area (voxel^2) are left out.

    Rows of the result follow the scroll axis (z). The front of the sheet stays its front.
    """
    labels, count = ni.label(sheet.cells())
    if not count:
        raise ValueError('the sheet has no complete cell')
    areas = ni.sum(sheet.cell_areas(), labels, np.arange(1, count + 1))
    order = np.argsort(-areas, kind='stable')
    kept = [i for i in order if areas[i] >= min_area] or [order[0]]
    boxes = ni.find_objects(labels)

    pieces = []
    for i in kept:
        rows, cols = boxes[i]
        cells = labels[rows, cols] == i + 1
        points = sheet.points[rows.start : rows.stop + 1, cols.start : cols.stop + 1].astype(np.float64)
        flat = lay_flat(points, cells, sheet.step)
        grid, valid = resample(flat, points, cells)
        centre = np.array([rows.start + rows.stop, cols.start + cols.stop]) / 2
        pieces.append((grid, valid, np.round(centre - np.array(valid.shape) / 2).astype(int)))
    grid, valid = arrange(pieces)
    return Sheet(grid.astype(np.float32), valid, sheet.step), len(kept), count - len(kept)


# ---------------------------------------------------------------- one piece
def lay_flat(points, cells, step):
    """Flat position (column, row; in grid cells of the nominal step) of every grid point of a piece."""
    k = max(1, round(NODE_SPACING / step), int(np.ceil(np.sqrt(cells.sum() / MAX_NODES))))
    corners, rest, weight, nodes, start = lattice_triangles(points, cells, step, k)
    position = solve(corners, rest, weight, start)

    height, width = (n // k + 2 for n in cells.shape)
    lattice = np.zeros((height * width, 2))
    lattice[nodes] = position
    rows, cols = np.meshgrid(*(np.arange(n + 1) / k for n in cells.shape), indexing='ij')
    flat = np.stack(
        [ni.map_coordinates(lattice[:, i].reshape(height, width), (rows, cols), order=1) for i in (0, 1)], -1
    )

    # turn the piece so that z grows down the page
    used = corner_points(cells)
    design = np.c_[flat[used], np.ones(used.sum())]
    across, down = np.linalg.lstsq(design, points[used][:, 2], rcond=None)[0][:2]
    angle = np.arctan2(across, down)
    turn = np.array([[np.cos(angle), -np.sin(angle)], [np.sin(angle), np.cos(angle)]])
    flat = flat @ turn.T
    return flat - flat[used].min(0)


def corner_points(cells):
    """Grid points that belong to at least one cell of the piece."""
    used = np.zeros((cells.shape[0] + 1, cells.shape[1] + 1), bool)
    for rows in (slice(0, -1), slice(1, None)):
        for cols in (slice(0, -1), slice(1, None)):
            used[rows, cols] |= cells
    return used


def lattice_triangles(points, cells, step, k):
    """Triangles of the lattice whose cells hold k x k grid cells, each with its true shape laid flat.

    -> corner nodes [m, 3]; flat shape [m, 3, 2]; edge weights [m, 3]; lattice number and starting position of each node
    """
    height, width = (-(-n // k) for n in cells.shape)

    def block_sum(a):
        full = np.zeros((height * k, width * k) + a.shape[2:])
        full[: a.shape[0], : a.shape[1]] = a
        return full.reshape((height, k, width, k) + a.shape[2:]).sum((1, 3))

    filled = block_sum(cells.astype(float))
    active = filled > 0
    count = np.maximum(filled, 1)[..., None]
    a, b, c, d = points[:-1, :-1], points[:-1, 1:], points[1:, :-1], points[1:, 1:]
    along = block_sum(np.where(cells[..., None], (b - a + d - c) / 2, 0)) / count * (k / step)
    down = block_sum(np.where(cells[..., None], (c - a + d - b) / 2, 0)) / count * (k / step)
    along, down, share = along[active], down[active], filled[active] / k**2

    # the cell as a parallelogram in the plane, orientation kept
    length = np.maximum(np.linalg.norm(along, axis=1), 1e-6)
    x = (along * down).sum(1) / length
    y = np.linalg.norm(np.cross(along, down), axis=1) / length
    zero = np.zeros(len(x))
    corner = np.stack([np.c_[zero, zero], np.c_[length, zero], np.c_[x, y], np.c_[length + x, y]], 1)

    # number the nodes: the lattice has one more row and column than cells/k, plus one so that map_coordinates never leaves it
    stride = cells.shape[1] // k + 2
    row, col = np.nonzero(active)
    number = np.stack(
        [row * stride + col, row * stride + col + 1, (row + 1) * stride + col, (row + 1) * stride + col + 1], 1
    )
    corners = np.concatenate([number[:, t] for t in TRIANGLES])
    rest = np.concatenate([corner[:, t] for t in TRIANGLES])

    weight = []
    for i, j, opposite in EDGES:
        u, v = rest[:, i] - rest[:, opposite], rest[:, j] - rest[:, opposite]
        cross = np.maximum(np.abs(u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0]), 1e-3)
        weight.append(np.clip((u * v).sum(1) / cross, 0.02, 20))
    weight = np.stack(weight, 1) * np.tile(share, len(TRIANGLES))[:, None]

    nodes, corners = np.unique(corners, return_inverse=True)
    start = np.c_[nodes % stride, nodes // stride] * float(k)
    return corners.reshape(-1, 3), rest, weight, nodes, start


def solve(corners, rest, weight, start, rounds=30, tolerance=1e-3):
    """ARAP: turn every triangle as well as it can be turned, then find the positions that fit all of them; repeat."""
    n = len(start)
    ends = np.concatenate([corners[:, i] for i, _, _ in EDGES]), np.concatenate([corners[:, j] for _, j, _ in EDGES])
    adjacency = coo_matrix((weight.T.ravel(), ends), (n, n))
    adjacency = (adjacency + adjacency.T).tocsr()
    laplacian = diags(np.asarray(adjacency.sum(1)).ravel() + 1e-9) - adjacency
    options = dict(SymmetricMode=True)  # with the ordering below: a third of the memory of the default
    factor = splu(laplacian.tocsc(), permc_spec='MMD_AT_PLUS_A', diag_pivot_thresh=0, options=options)

    position = start - start.mean(0)
    for _ in range(rounds):
        m = np.zeros((len(corners), 2, 2))
        for e, (i, j, _) in enumerate(EDGES):
            now = position[corners[:, i]] - position[corners[:, j]]
            m += weight[:, e, None, None] * now[:, :, None] * (rest[:, i] - rest[:, j])[:, None, :]
        angle = np.arctan2(m[:, 1, 0] - m[:, 0, 1], m[:, 0, 0] + m[:, 1, 1])
        cos, sin = np.cos(angle), np.sin(angle)

        target = np.zeros((n, 2))
        for e, (i, j, _) in enumerate(EDGES):
            edge = rest[:, i] - rest[:, j]
            pull = weight[:, e, None] * np.c_[cos * edge[:, 0] - sin * edge[:, 1], sin * edge[:, 0] + cos * edge[:, 1]]
            for axis in (0, 1):
                target[:, axis] += np.bincount(corners[:, i], pull[:, axis], n)
                target[:, axis] -= np.bincount(corners[:, j], pull[:, axis], n)
        new = factor.solve(target)
        new -= new.mean(0)
        moved = np.abs(new - position).max()
        position = new
        if moved < tolerance:
            break
    return position


# ---------------------------------------------------------------- drawing the flat piece on a square grid
def resample(flat, points, cells):
    """Points of the sheet at whole flat positions -> (grid [h, w, 3], valid).

    Outside the edge the surface is extended by up to half a cell. A grid has only whole cells, so without this every
    piece would lose half a cell all around.
    """
    width, height = np.ceil(flat[corner_points(cells)].max(0)).astype(int) + 2
    grid = np.zeros((height, width, 3))
    valid = np.zeros((height, width), bool)

    inner = cells & surrounded(cells)
    for chosen, reach in ((cells & ~inner, 0.5), (cells, 0.0)):  # the inside is written last, over the extension
        rows, cols = np.nonzero(chosen)
        found = []
        for first in range(0, len(rows), BATCH // 2):
            r, c = rows[first : first + BATCH // 2], cols[first : first + BATCH // 2]
            for corners in TRIANGLES[:2]:
                at = [(r + (n >> 1), c + (n & 1)) for n in corners]
                hits = draw(np.stack([flat[i] for i in at], 1), np.stack([points[i] for i in at], 1), reach)
                inside = (hits[0] >= 0) & (hits[0] < height) & (hits[1] >= 0) & (hits[1] < width)
                found.append([h[inside] for h in hits])
        if not found:
            continue
        row, col, outside, value = (np.concatenate(part) for part in zip(*found))
        order = np.argsort(-outside, kind='stable')  # the nearest triangle is written last
        grid[row[order], col[order]] = value[order]
        valid[row, col] = True
    return grid, valid


def surrounded(cells):
    return ni.binary_erosion(cells, np.ones((3, 3)))


def draw(triangle, value, reach):
    """Whole positions within `reach` of flat triangles [m, 3, 2] -> rows, columns, distance outside, values [k, 3]."""
    a, b, c = triangle[:, 0], triangle[:, 1], triangle[:, 2]
    double = (b[:, 0] - a[:, 0]) * (c[:, 1] - a[:, 1]) - (b[:, 1] - a[:, 1]) * (c[:, 0] - a[:, 0])
    good = np.abs(double) > 1e-9
    a, b, c, double, value = a[good], b[good], c[good], double[good], value[good]
    heights = [np.abs(double) / np.maximum(np.linalg.norm(e, axis=1), 1e-9) for e in (c - b, a - c, b - a)]
    low = np.floor(np.minimum(np.minimum(a, b), c) - reach).astype(int)
    high = np.ceil(np.maximum(np.maximum(a, b), c) + reach).astype(int)

    out = [], [], [], []
    size = min(int((high - low).max(initial=0)) + 1, 12)
    for i in range(size):
        for j in range(size):
            p = low + (i, j)
            d = p - a
            wc = ((b[:, 0] - a[:, 0]) * d[:, 1] - (b[:, 1] - a[:, 1]) * d[:, 0]) / double
            wb = (d[:, 0] * (c[:, 1] - a[:, 1]) - d[:, 1] * (c[:, 0] - a[:, 0])) / double
            wa = 1 - wb - wc
            outside = np.maximum.reduce([-w * h for w, h in zip((wa, wb, wc), heights)])
            k = outside <= reach + 1e-6
            out[0].append(p[k, 1])
            out[1].append(p[k, 0])
            out[2].append(np.maximum(outside[k], 0))
            out[3].append(wa[k, None] * value[k, 0] + wb[k, None] * value[k, 1] + wc[k, None] * value[k, 2])
    return [np.concatenate(part) for part in out]


# ---------------------------------------------------------------- all pieces on one page
def arrange(pieces):
    """pieces: [(grid, valid, wanted corner)], biggest first -> one grid. Each piece goes to the nearest free place."""
    if len(pieces) == 1:
        return pieces[0][:2]
    placed = []
    for grid, valid, corner in pieces:
        placed.append((grid, valid, free_place(placed, valid, corner) if placed else corner))
    low = np.min([corner for _, _, corner in placed], 0)
    high = np.max([corner + valid.shape for _, valid, corner in placed], 0)
    page = np.zeros(tuple(high - low) + (3,))
    mask = np.zeros(tuple(high - low), bool)
    for grid, valid, corner in placed:
        row, col = corner - low
        part = (slice(row, row + valid.shape[0]), slice(col, col + valid.shape[1]))
        page[part][valid] = grid[valid]
        mask[part] |= valid
    return page, mask


def free_place(placed, valid, wanted):
    size = np.array(valid.shape)
    low = np.min([corner for _, _, corner in placed] + [wanted], 0) - size - GAP
    high = np.max([corner + v.shape for _, v, corner in placed] + [wanted + size], 0) + size + GAP
    taken = np.zeros(tuple(high - low), np.float32)
    for _, v, corner in placed:
        row, col = corner - low
        taken[row : row + v.shape[0], col : col + v.shape[1]] += v
    taken = ni.binary_dilation(taken > 0, np.ones((2 * GAP + 1,) * 2)).astype(np.float32)
    overlap = fftconvolve(taken, valid[::-1, ::-1].astype(np.float32), 'valid')
    free = np.argwhere(overlap < 0.5) + low
    return free[np.argmin(((free - wanted) ** 2).sum(1))]
