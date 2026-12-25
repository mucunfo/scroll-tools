"""Which side of a sheet carries the writing?

A tifxyz grid has a front and a back, and nothing in the file says which one is written. Reading both sides and taking the one
that looks more like writing is wrong too often. The answer is in the geometry and in the density of the papyrus:

1. Neighbouring sheets lie face to back, so sheets that touch or follow each other are first turned the same way (`orient`).
   From then on a whole group of sheets has one question to answer, not one per sheet.
2. `seat`: surfaces are traced on the written side (recto). In front of it there is a gap, behind it the papyrus.
3. `bend`: a scroll is rolled with the writing inside, and going once around any winding, crushed or not, the papyrus turns
   by 360 degrees towards its inside. So the sum of all bends of a group points to the written side.
4. `Axis`: the published scroll axis (umbilicus), when there is one. The written side looks towards it.

When the cues are weak or contradict each other, the side is reported as not decided and both are read (`decide`).
"""

import dataclasses
import json
import os

import numpy as np
from scipy import ndimage as ni
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import breadth_first_order, connected_components, minimum_spanning_tree
from scipy.spatial import cKDTree

from vol import Store

SPACING = 30.0  # voxels between the points used to compare sheets
REACH = 60.0  # voxels: sheets with points this close to each other are neighbours
BEND_BASE = 300.0  # voxels between the two normals that measure a bend
CLEAR_BEND = 0.2  # signed over absolute bend, when the group turns through half a circle or more
CLEAR_SEAT = 4.0  # standard errors
CLEAR_AXIS = 0.5  # share of the area that looks inwards minus share that looks outwards
CORE = 800.0  # voxels: this close to the axis, crushed sheets can face the wrong way, so the bend has to agree with the axis
MANY = 5  # sheets from which the density alone decides; with fewer it only gives the better guess


# ---------------------------------------------------------------- scroll axis
class Axis:
    """Scroll axis: x and y as a function of z, in voxels of the level that is read."""

    def __init__(self, points):
        points = np.array(points, float)
        points = points[np.argsort(points[:, 0])]
        self.z, self.x, self.y = points.T

    def __call__(self, z):
        return np.stack([np.interp(z, self.z, self.x), np.interp(z, self.z, self.y)], -1)


def load_axis(path, scan, um, file_um=None):
    """Axis in voxels of `um` micrometres, from a published umbilicus.json or from the index.json of ../sheets.

    The published files are in voxels of the scan they were drawn on, which is often not the scan that is read. The file says
    which one, and the coordinates are scaled by the two voxel sizes. A file that does not say is refused.
    """
    data = json.loads(Store(os.path.dirname(path) or '.')(os.path.basename(path)) or b'null')
    if data is None:
        raise SystemExit(f'{path}: not found')
    meta = data.get('metadata') or {} if isinstance(data, dict) else {}
    if isinstance(data, dict) and 'axis_zyx' in data:
        points = [(z, x, y) for z, y, x in data['axis_zyx']]
        file_um = file_um or data.get('voxel_um')
    else:
        points = [(c['z'], c['x'], c['y']) for c in (data['control_points'] if isinstance(data, dict) else data)]
        file_um = file_um or meta.get('voxelsize_um')
    if not file_um:
        raise SystemExit(
            f'{path} does not say in which voxels it is written (metadata.voxelsize_um). Give the size with --umbilicus-um.'
        )
    if meta.get('volume') and meta['volume'][:14] not in str(scan):
        print(
            f'umbilicus: drawn on {meta["volume"]} ({file_um} um), scaled to {um:g} um. '
            'A shift or tilt between the two scans is not corrected.',
            flush=True,
        )
    return Axis(np.array(points, float) * (float(file_um) / um))


# ---------------------------------------------------------------- one sheet
def samples(sheet, spacing=SPACING):
    """Points and unit normals about `spacing` voxels apart."""
    k = max(1, round(spacing / sheet.step))
    normals = ni.uniform_filter(sheet.normals(), (2 * (k // 2) + 1,) * 2 + (0,))[::k, ::k]
    length = np.linalg.norm(normals, axis=-1)
    good = sheet.valid[::k, ::k] & (length > 0.3)
    return sheet.points[::k, ::k][good], normals[good] / length[good][:, None]


def bend(sheet):
    """(signed, absolute) bend around the scroll axis, summed over the area. Positive: the front is the inside."""
    k = max(1, round(SPACING / sheet.step))
    normals = ni.uniform_filter(sheet.normals(), (k, k, 0))[::k, ::k]
    length = np.linalg.norm(normals, axis=-1, keepdims=True)
    normals = normals / np.maximum(length, 1e-6)
    valid = sheet.valid[::k, ::k] & (length[..., 0] > 0.3)
    points = sheet.points[::k, ::k, :2]
    spacing = k * sheet.step

    signed = total = 0.0
    for axis in (0, 1):
        n = min(max(1, round(BEND_BASE / spacing)), max(1, valid.shape[axis] // 2))
        first, second = [slice(None)] * 2, [slice(None)] * 2
        first[axis], second[axis] = slice(0, -n), slice(n, None)
        first, second = tuple(first), tuple(second)
        both = valid[first] & valid[second]
        moved = (points[second] - points[first])[both]
        turned = (normals[second] - normals[first])[both][:, :2]
        square = (moved**2).sum(1)
        across = (
            square > (0.3 * n * spacing) ** 2
        )  # two points above each other say nothing about the bend around the axis
        curvature = -(turned * moved).sum(1)[across] / square[across]
        signed += float(curvature.sum()) * spacing**2
        total += float(np.abs(curvature).sum()) * spacing**2
    return signed, total


def seat(sheet, volume, um, windows=4, seed=0):
    """Density just behind the surface minus density just in front of it, in grey levels, for a few small windows.

    Positive: the papyrus is behind the front, as it is when the front is the written side of a sheet traced on the recto.
    """
    random = np.random.default_rng(seed)
    normals = sheet.normals()
    usable = sheet.valid & (np.abs(normals).sum(-1) > 0)
    size = max(2, round(1200 / um / sheet.step))  # 1.2 mm
    layers = np.arange(-round(75 / um), round(75 / um) + 1, dtype=np.float32)
    middle = len(layers) // 2
    values = []
    cells = np.argwhere(usable)
    for row, col in cells[random.permutation(len(cells))[: 4 * windows]]:
        rows, cols = (slice(max(0, i - size // 2), i - size // 2 + size) for i in (row, col))
        stride = max(1, size // 8)
        inside = usable[rows, cols][::stride, ::stride]
        points = sheet.points[rows, cols][::stride, ::stride, ::-1]
        grey = volume.sample(points, normals[rows, cols][::stride, ::stride, ::-1], layers, inside)[:, inside]
        grey = grey[:, (grey > 0).all(0)].astype(np.float32)  # 0 = masked air
        if grey.shape[1] < 8:
            continue
        values.append(float(grey[:middle].mean() - grey[middle + 1 :].mean()))
        if len(values) == windows:
            break
    return values


def facing(points, normals, axis):
    """Share of the sheet that looks towards the scroll axis minus the share that looks away."""
    outward = points[:, :2] - axis(points[:, 2])
    return -float(np.sign((normals[:, :2] * outward).sum(1)).mean())


# ---------------------------------------------------------------- many sheets
def orient(points, normals):
    """Turn neighbouring sheets the same way. points, normals: one array per sheet.

    -> sign of each sheet (+1 or -1), group of each sheet, share of the evidence between neighbours that this satisfies
    """
    n = len(points)
    owner = np.repeat(np.arange(n), [len(p) for p in points])
    points, normals = np.concatenate(points), np.concatenate(normals)
    if n == 1:
        return np.ones(1, int), np.zeros(1, int), 1.0
    distance, near = cKDTree(points).query(points, k=min(24, len(points)), distance_upper_bound=REACH)
    i, j = np.repeat(np.arange(len(points)), near.shape[1]), near.ravel()
    found = np.isfinite(distance.ravel())
    i, j = i[found], j[found]
    cosine = (normals[i] * normals[j]).sum(1)
    use = (owner[i] != owner[j]) & (np.abs(cosine) > 0.5)
    votes = coo_matrix((np.sign(cosine[use]), (owner[i[use]], owner[j[use]])), (n, n)).tocsr()
    votes = votes + votes.T

    # follow the strongest evidence from sheet to sheet
    tree = minimum_spanning_tree(-abs(votes))
    tree = tree + tree.T
    count, group = connected_components(tree, directed=False)
    sign = np.ones(n, int)
    for g in range(count):
        order, parent = breadth_first_order(tree, np.flatnonzero(group == g)[0], directed=False)
        for child in order[1:]:
            sign[child] = sign[parent[child]] * (1 if votes[child, parent[child]] >= 0 else -1)
    # then turn sheets that most of their neighbours contradict
    for _ in range(n):
        support = votes @ sign * sign
        worst = np.argmin(support)
        if support[worst] >= 0:
            break
        sign[worst] *= -1

    total = abs(votes).sum()
    if not total:
        return sign, group, 1.0
    kept = votes.multiply(sign[:, None]).multiply(sign[None, :]).sum()
    return sign, group, float((kept / total + 1) / 2)


@dataclasses.dataclass
class Side:
    """The answer for one sheet."""

    front: bool  # the written side, or the better guess, is the front of the grid
    decided: bool
    evidence: dict


def turned_through(normals):
    """Share of a full circle that the normals of a group point to."""
    level = np.hypot(normals[:, 0], normals[:, 1]) > 0.5
    if not level.any():
        return 0.0
    angle = np.arctan2(normals[level, 1], normals[level, 0])
    share = np.histogram(angle, 24, (-np.pi, np.pi))[0] / level.sum()
    return float((share > 0.005).mean())


def z_score(values):
    return float(np.mean(values) / (np.std(values, ddof=1) / np.sqrt(len(values)) + 1e-6)) if len(values) > 2 else 0.0


def group_cues(sheets, drawn, sign, um, volume, axis, seat_sheets):
    """What each cue says about a group whose sheets were turned by `sign`. -> {cue: value}, {clear cue: +1 or -1}

    Positive: the front of the turned sheets is the written side.
    """
    value, clear = {}, {}
    signed, total = np.array([bend(s) for s in sheets]).T
    value['bend'] = float((signed * sign).sum() / max(total.sum(), 1e-9))
    value['circle'] = turned_through(np.concatenate([n * k for (_, n), k in zip(drawn, sign)]))
    bent = abs(value['bend']) >= CLEAR_BEND
    if bent and value['circle'] >= 0.5:
        clear['bend'] = np.sign(value['bend'])

    if axis is not None:
        area = np.array([s.cell_areas().sum() for s in sheets])
        looks = np.array([facing(*d, axis) for d in drawn]) * sign
        value['axis'] = float((looks * area).sum() / area.sum())
        if abs(value['axis']) >= CLEAR_AXIS:
            clear['axis'] = np.sign(value['axis'])
            points = np.concatenate([p for p, _ in drawn])
            distance = np.median(np.linalg.norm(points[:, :2] - axis(points[:, 2]), axis=1))
            if bent and value['bend'] * value['axis'] < 0 and distance < CORE:
                clear['bend'] = np.sign(value['bend'])

    if volume is not None:
        some = np.unique(np.linspace(0, len(sheets) - 1, min(seat_sheets, len(sheets))).round().astype(int))
        windows = max(2, min(8, 16 // len(some)))
        found = [(np.array(seat(sheets[i], volume, um, windows)) * sign[i]) for i in some]
        found = [f for f in found if len(f)]
        if len(found) >= MANY:
            means = np.array([f.mean() for f in found])
            value['seat'] = z_score(means)
            if abs(value['seat']) >= CLEAR_SEAT and (np.sign(means) == np.sign(value['seat'])).mean() >= 0.8:
                clear['seat'] = np.sign(value['seat'])
        elif found:
            # On a few sheets the density can mislead: a sheet that lies on the back of its papyrus, or in a crushed
            # stretch, says the opposite with full confidence, and a local fold agrees with it as often as not. Of 59
            # sheets decided this way on their own, 6 came out wrong. So here it can only confirm or contradict.
            value['seat'] = z_score(np.concatenate(found))
            if abs(value['seat']) >= CLEAR_SEAT and clear:
                clear['seat'] = np.sign(value['seat'])
    return value, clear


def decide(sheets, um, volume=None, axis=None, seat_sheets=24):
    """-> one Side per sheet. Sheets are in voxels of the level that is read; volume=None leaves the density out."""
    drawn = [samples(s) for s in sheets]
    drawn = [d if len(d[0]) else (s.points[s.valid][:1], np.zeros((1, 3))) for d, s in zip(drawn, sheets)]
    sign, group, agree = orient(*zip(*drawn))
    area = np.array([s.cell_areas().sum() for s in sheets])
    out = [None] * len(sheets)

    for g in range(group.max() + 1):
        members = np.flatnonzero(group == g)
        value, clear = group_cues(
            [sheets[i] for i in members], [drawn[i] for i in members], sign[members], um, volume, axis, seat_sheets
        )
        decided = len(set(clear.values())) == 1 and agree > 0.9
        # Nothing clear: the side the density leans to, however weakly. The grid of a sheet says nothing about it: whole
        # blocks of traced sheets come out with the written side at the back. Without any density, the way most face.
        usual = np.sign((area[members] * sign[members]).sum()) or 1
        lean = np.sign(value.get('seat', 0)) or usual
        best = next((clear[cue] for cue in ('axis', 'seat', 'bend') if cue in clear), lean)
        for i in members:
            seen = {cue: round(v * int(sign[i]) if cue != 'circle' else v, 2) for cue, v in value.items()}
            evidence = dict(
                seen, clear=sorted(clear), group=g, group_sheets=len(members), neighbours_agree=round(agree, 3)
            )
            out[i] = Side(bool(best * sign[i] > 0), decided, evidence)
    return out
