"""The same model where no letter of this page can be: what it draws there is what it invents.

wrong side    the layers read from the back of the sheet; strong ink can show through
above, below  half a winding away from the sheet. In a tight scroll that is 60 um, and the network looks 75 um to each side:
              it still sees the ink of this winding or of the next one. `table` says how much, `verdict` leaves such maps out
shuffled      the right layers cut in columns of 0.3 mm that are put back in random order: same papyrus, no letters
next winding  the neighbouring sheet: it may carry its own letters, but not these ones
"""

import numpy as np
from scipy import ndimage as ni

import score
import sheet as sheets
from models import HALF, read_ink

MIXED = 0.25  # likeness above which a control shows real ink; set on PHerc0139 and PHerc0814 (eval/neighbours.py)
BLOCK = 24  # grid cells on a side, sampled together by `profiles`
BEYOND = {'um above': 'next winding in', 'um below': 'next winding out'}


def profiles(sheet, volume, reach, k=4):
    """Density along the normal at every k-th grid point, mean of a patch of 13 x 13 voxels.

    -> [points, 2 reach + 1], grid position of each point
    """
    normals = sheet.normals()
    chosen = np.zeros_like(sheet.valid)
    chosen[k // 2 :: k, k // 2 :: k] = True
    chosen &= sheet.valid & (np.abs(normals).sum(-1) > 0)
    at = np.argwhere(chosen)
    layers = np.arange(-reach, reach + 1, dtype=np.float32)
    out = np.zeros((len(at), len(layers)), np.float32)
    # Points are sampled block by block of the grid, always the same ones together: rounding then does not depend on how much
    # of the sheet is looked at.
    _, block = np.unique(at // BLOCK, axis=0, return_inverse=True)
    nearby = np.argsort(block, kind='stable')
    offsets = np.arange(-6, 7, 3)

    for group in np.split(nearby, np.flatnonzero(np.diff(block[nearby])) + 1) if len(at) else ():
        rows, cols = at[group].T
        p, n = sheet.points[rows, cols][:, None, ::-1], normals[rows, cols][:, None, ::-1]
        side = np.cross(n, np.float32([0, 0, 1]))
        weak = np.linalg.norm(side, axis=-1, keepdims=True) < 0.1
        side = np.where(weak, np.cross(n, np.float32([1, 0, 0])), side)
        side /= np.linalg.norm(side, axis=-1, keepdims=True)
        other = np.cross(n, side)
        patch = np.concatenate([p + side * u + other * v for u in offsets for v in offsets], 1)
        directions = np.repeat(n, patch.shape[1], 1)
        everything = np.ones(patch.shape[:2], bool)
        grey = volume.sample(patch.astype(np.float32), directions.astype(np.float32), layers, everything)
        out[group] = grey.mean(2).T
    return out, at


def winding_spacing(profile, um):
    """Distance between windings in voxels: strongest repeat of the density along the normal, between 75 and 400 um.

    Slow changes of the density are taken out twice, from the profile and from its autocorrelation. Both filters are
    narrow on purpose: a wide one leaves a false peak at its own width that hides the real one, 110 to 150 um in a tight
    scroll.
    """
    signal = profile - ni.gaussian_filter1d(profile, 37 / um, axis=1)
    n = signal.shape[1]
    power = np.abs(np.fft.rfft(signal, 2 * n, axis=1)) ** 2
    correlation = np.fft.irfft(power.mean(0))[:n] / np.arange(n, 0, -1)
    correlation = ni.gaussian_filter1d(correlation, 14 / um)
    correlation -= ni.gaussian_filter1d(correlation, 47 / um)
    low, high = int(75 / um), int(min(400 / um, n * 0.7))
    peaks = [
        i
        for i in range(max(low, 1), high)
        if correlation[i] >= correlation[i - 1] and correlation[i] >= correlation[i + 1]
    ]
    if not peaks:
        return int(140 / um)
    strongest = max(correlation[i] for i in peaks)
    return next(i for i in peaks if correlation[i] >= 0.8 * strongest)  # two windings repeat as well as one


def half_winding(spacing):
    return max(5, round(spacing / 2))


def look_across(sheet, volume, um, k=4):
    """Density along the normals, deep enough to find the next winding on both sides.

    -> profiles, their grid positions, layers on each side of the surface, spacing of the windings in voxels
    """
    reach = int(520 / um)
    profile, at = profiles(sheet, volume, reach, k)
    spacing = winding_spacing(profile, um)
    needed = int(1.45 * spacing) + 1 + max(4, spacing // 2)
    if needed > reach:  # wide spacing: sample as deep as the search goes
        reach = needed
        profile, at = profiles(sheet, volume, reach, k)
    return profile, at, reach, spacing


def next_winding(sheet, volume, um, side=1, k=4, seen=None):
    """-> grid of offsets that puts the sheet on its neighbour, spacing of the windings in voxels

    The neighbour is looked for near one spacing away, where the density repeats that of this sheet. seen: what
    `look_across` gave for this sheet, when the other side was looked at before.
    """
    profile, at, reach, spacing = seen or look_across(sheet, volume, um, k)
    half = max(4, spacing // 2)
    signal = profile - profile.mean(1, keepdims=True)
    own = signal[:, reach - half : reach + half + 1]
    steps = np.arange(int(0.6 * spacing), int(1.45 * spacing) + 1) * side
    match = []
    for step in steps:
        there = signal[:, reach + step - half : reach + step + half + 1]
        norm = np.sqrt((own**2).sum(1) * (there**2).sum(1) + 1e-6)
        match.append((own * there).sum(1) / norm)

    height, width = sheet.valid.shape
    grid = np.zeros((height // k + 1, width // k + 1, len(steps)), np.float32)
    grid[at[:, 0] // k, at[:, 1] // k] = np.stack(match, 1)
    offset = steps[ni.gaussian_filter(grid, (2, 2, 1)).argmax(-1)]
    offset = ni.median_filter(offset, 5).astype(np.float32)
    y, x = (np.clip(np.arange(n) / k - 0.5, 0, m - 1) for n, m in zip((height, width), offset.shape))
    return ni.map_coordinates(offset, np.meshgrid(y, x, indexing='ij'), order=1, mode='nearest'), spacing


def around(sheet, roi, k=4):
    """Rows and columns of the grid that decide where the next winding is inside `roi` (pixels): the window and as much
    around it as the filters of `next_winding` reach, in whole blocks of `profiles`."""
    margin = 12 * k
    parts = []
    for low, high, cells in zip(roi[::2], roi[1::2], sheet.valid.shape):
        first = max(0, int(low / sheet.step) - margin) // BLOCK
        last = (int(high / sheet.step) + 2 + margin) // BLOCK + 1
        parts.append(slice(first * BLOCK, min(cells, last * BLOCK)))
    return tuple(parts)


def neighbours(sheet, volume, um, roi):
    """Offsets to the next winding inwards and outwards, right inside `roi` and 0 elsewhere; spacing in voxels"""
    near = around(sheet, roi)
    part = sheet.window(*near)
    seen = look_across(part, volume, um)
    offsets = []
    for side in (1, -1):
        offset = np.zeros(sheet.valid.shape, np.float32)
        offset[near] = next_winding(part, volume, um, side, seen=seen)[0]
        offsets.append(offset)
    return *offsets, seen[-1]


def shuffle(stack, mask, um, seed=0):
    """Columns of 0.3 mm in random order, taken only from inside the sheet."""
    size = max(8, int(300 / um))
    random = np.random.default_rng(seed)
    height, width = mask.shape
    places = [
        (y, x)
        for y in range(0, height - size + 1, size)
        for x in range(0, width - size + 1, size)
        if mask[y : y + size, x : x + size].all()
    ]
    out, inside = np.zeros_like(stack), np.zeros_like(mask)
    for (y, x), j in zip(places, random.permutation(len(places))):
        v, u = places[j]
        out[:, y : y + size, x : x + size] = stack[:, v : v + size, u : u + size]
        inside[y : y + size, x : x + size] = True
    return out, inside


def most_written_window(ink, mask, um, side):
    """(row0, row1, col0, col1) of the window that holds most pieces of letter size, whole and outside flooded papyrus.

    The amount of ink says little: where the network floods, everything is ink. It only decides on a page without letters.
    """
    height, width = ink.shape
    h, w = min(side, height), min(side, width)
    rows, cols = (np.unique(np.r_[np.arange(0, n - k + 1, 32), n - k]) for n, k in ((height, h), (width, w)))

    def total(weight):
        table = np.pad(weight.astype(np.float64).cumsum(0).cumsum(1), ((1, 0), (1, 0)))
        return (
            table[np.ix_(rows + h, cols + w)]
            - table[np.ix_(rows, cols + w)]
            - table[np.ix_(rows + h, cols)]
            + table[np.ix_(rows, cols)]
        )

    found = np.zeros((len(rows), len(cols)))
    for row0, row1, col0, col1 in score.letter_boxes(ink, mask, um):
        found += np.outer((rows <= row0) & (rows + h >= row1), (cols <= col0) & (cols + w >= col1))
    if found.any():
        found += 0.5 * total(mask) / (h * w)  # of two equal windows, the one with more papyrus
    else:
        found = total((ink > np.median(ink[mask]) + 0.2) * mask + 0.02 * mask)
    i, j = np.unravel_index(found.argmax(), found.shape)
    row, col = int(rows[i]), int(cols[j])
    return row, row + h, col, col + w


def run(sheet, volume, nets, ink, mask, um, overlap, depth=0.0, view_count=1, side=1400, window=None):
    """Every control over `window` (row0, row1, col0, col1), or over the window with most letters.

    -> [(title, ink map, mask)], the window, winding spacing in micrometres
    """
    roi = window or most_written_window(ink, mask, um, side)
    read = lambda stack, inside, back=False: read_ink(nets, stack, inside, HALF, overlap, back, view_count=view_count)
    stack, inside = sheets.render(sheet, volume, HALF, depth or None, roi)
    shuffled, shuffled_inside = shuffle(stack, inside, um)
    maps = [
        ('this sheet', read(stack, inside), inside),
        ('wrong side', read(stack, inside, back=True), inside),
        ('shuffled papyrus', read(shuffled, shuffled_inside), shuffled_inside),
    ]
    inward, outward, spacing = neighbours(sheet, volume, um, roi)
    gap = half_winding(spacing)
    for title, offset in (
        (f'{gap * um:.0f} um above', gap),
        (f'{gap * um:.0f} um below', -gap),
        ('next winding in', inward),
        ('next winding out', outward),
    ):
        offset = np.broadcast_to(np.float32(depth + offset), sheet.valid.shape)
        stack, inside = sheets.render(sheet, volume, HALF, offset, roi)
        maps.append((title, read(stack, inside), inside))
    return maps, roi, spacing * um


def likeness(a, b, inside):
    """Correlation of two ink maps after a blur of 4 pixels; 0 = they have nothing in common."""
    a, b = (ni.gaussian_filter(m, 4)[inside][::16] for m in (a, b))
    return float(np.corrcoef(a, b)[0, 1]) if len(a) > 50 and a.std() > 0 and b.std() > 0 else 0.0


def table(maps, um):
    """How much each map looks like writing, and how much of this page's ink it repeats.

    Half a winding away there is no empty papyrus to be had in a tight scroll: the network looks 75 um to each side, so it
    can still see the ink of the next winding, or of this one. `repeats_next` is the likeness to the next winding on that
    side. A map that repeats either by more than MIXED shows real ink and says nothing about what the network invents. The
    same goes for the wrong side when the ink of this page shows through the papyrus.
    """
    _, page, page_mask = maps[0]
    by_name = {title: (ink, mask) for title, ink, mask in maps}
    rows = []
    for title, ink, mask in maps:
        result = score.writing(ink, mask, um)
        line = dict(
            map=title,
            score=result['score'],
            contrast=result.get('contrast', 0),
            letters_cm2=result.get('letters_cm2', 0),
            ink_over_half=round(float((ink[mask] > 0.5).mean()), 4),
            correlation=round(likeness(page, ink, mask & page_mask), 3),
        )
        beyond = next((name for end, name in BEYOND.items() if title.endswith(end)), None)
        if title == 'wrong side':
            line['mixed'] = line['correlation'] > MIXED
        elif beyond:
            there, there_mask = by_name[beyond]
            line['repeats_next'] = round(likeness(there, ink, mask & there_mask), 3)
            line['mixed'] = max(line['correlation'], line['repeats_next']) > MIXED
        rows.append(line)
    return rows


def verdict(rows):
    """Does the page look more like writing than what the network draws where there is no ink? Mixed controls do not vote,
    and neither do the next windings, which carry their own letters."""
    voting = [r for r in rows[1:] if not r.get('mixed') and not r['map'].startswith('next')]
    best = max(voting, key=lambda r: r['score'])
    return dict(best_control=best['map'], above_controls=rows[0]['score'] > best['score'])
