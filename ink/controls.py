"""The same model where no letter of this page can be: what it draws there is what it invents.

wrong side    the layers read from the back of the sheet
above, below  half a winding away from the sheet, in the gap or in the bulk of the papyrus
shuffled      the right layers cut in columns of 0.3 mm that are put back in random order: same papyrus, no letters
next winding  the neighbouring sheet: it may carry its own letters, but not these ones
"""

import numpy as np
from scipy import ndimage as ni

import score
import sheet as sheets
from models import HALF, read_ink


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
    nearby = np.lexsort((at[:, 1] // 24, at[:, 0] // 24))
    offsets = np.arange(-6, 7, 3)

    for first in range(0, len(nearby), 36):
        group = nearby[first : first + 36]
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
    """Distance between windings in voxels: first clear peak of the mean autocorrelation between 90 and 400 um."""
    signal = profile - ni.uniform_filter1d(profile, 41, axis=1)
    n = signal.shape[1]
    power = np.abs(np.fft.rfft(signal, 2 * n, axis=1)) ** 2
    correlation = np.fft.irfft(power.mean(0))[:n] / np.arange(n, 0, -1)
    correlation = ni.gaussian_filter1d(correlation, 1)
    low, high = int(90 / um), int(min(400 / um, n * 0.7))
    peaks = [
        i
        for i in range(max(low, 1), high)
        if correlation[i] >= correlation[i - 1] and correlation[i] >= correlation[i + 1]
    ]
    return max(peaks, key=lambda i: correlation[i]) if peaks else int(155 / um)


def next_winding(sheet, volume, um, side=1, k=4):
    """-> grid of offsets that puts the sheet on its neighbour, spacing of the windings in voxels

    The neighbour is looked for near one spacing away, where the density repeats that of this sheet.
    """
    reach = int(520 / um)
    profile, at = profiles(sheet, volume, reach, k)
    spacing = winding_spacing(profile, um)
    half = max(4, spacing // 2)
    needed = int(1.45 * spacing) + 1 + half
    if needed > reach:  # wide spacing: sample as deep as the search goes
        reach = needed
        profile, at = profiles(sheet, volume, reach, k)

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


def most_written_window(ink, mask, side):
    """(row0, row1, col0, col1) of the window with most ink."""
    height, width = ink.shape
    h, w = min(side, height), min(side, width)
    weight = (ink > np.median(ink[mask]) + 0.2) * mask + 0.02 * mask
    total = np.pad(weight.astype(np.float64).cumsum(0).cumsum(1), ((1, 0), (1, 0)))
    rows, cols = np.arange(0, height - h + 1, 32), np.arange(0, width - w + 1, 32)
    inside = (
        total[np.ix_(rows + h, cols + w)]
        - total[np.ix_(rows, cols + w)]
        - total[np.ix_(rows + h, cols)]
        + total[np.ix_(rows, cols)]
    )
    i, j = np.unravel_index(inside.argmax(), inside.shape)
    row, col = int(rows[i]), int(cols[j])
    return row, row + h, col, col + w


def run(sheet, volume, nets, ink, mask, um, overlap, depth=0.0, view_count=1, side=1400):
    """Every control over the most written window of the page.

    -> [(title, ink map, mask)], the window, winding spacing in micrometres
    """
    roi = most_written_window(ink, mask, side)
    read = lambda stack, inside, back=False: read_ink(nets, stack, inside, HALF, overlap, back, view_count=view_count)
    stack, inside = sheets.render(sheet, volume, HALF, depth or None, roi)
    shuffled, shuffled_inside = shuffle(stack, inside, um)
    maps = [
        ('this sheet', read(stack, inside), inside),
        ('wrong side', read(stack, inside, back=True), inside),
        ('shuffled papyrus', read(shuffled, shuffled_inside), shuffled_inside),
    ]
    inward, spacing = next_winding(sheet, volume, um, 1)
    outward, _ = next_winding(sheet, volume, um, -1)
    gap = max(5, round(spacing / 2))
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


def table(maps, um):
    """How much each map looks like writing, and how much of this page's ink it repeats (correlation; 0 = none)."""
    _, page, page_mask = maps[0]
    page = ni.gaussian_filter(page, 4)
    rows = []
    for title, ink, mask in maps:
        both = mask & page_mask
        result = score.writing(ink, mask, um)
        blurred = ni.gaussian_filter(ink, 4)
        correlation = np.corrcoef(page[both][::16], blurred[both][::16])[0, 1]
        rows.append(
            dict(
                map=title,
                score=result['score'],
                contrast=result.get('contrast', 0),
                letters_cm2=result.get('letters_cm2', 0),
                ink_over_half=round(float((ink[mask] > 0.5).mean()), 4),
                correlation=round(float(correlation), 3),
            )
        )
    return rows
