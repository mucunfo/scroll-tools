"""How much an ink map looks like writing: strokes of pen width, letters of plausible size, and rows along the fibres.

Used to sort many sheets. It is not a detector of truth: a high score is only an invitation to look.
"""

import numpy as np
from scipy import ndimage as ni

PIXEL = 0.075  # mm per pixel of the working image
FLOOD = 0.6  # share of a 4 mm square; at most 9% of a page with published labels is like that
STRIP = 2.5  # mm: width of the vertical strips that are slid to test the rows
ANGLES = np.arange(-9, 9.1, 1.5)  # degrees tried around the direction of the fibres


def shrink(values, um, mask, strip=1024):
    """Area average to PIXEL mm per pixel -> (map, mask). A large page is worked through in strips to save memory."""
    factor = PIXEL * 1000 / um
    sigma = factor / 2.355
    margin = int(4 * sigma + 1)  # as far as the filter reaches
    rows, cols = (((np.arange(max(1, int(n / factor))) + 0.5) * factor).astype(int) for n in values.shape)
    means, shares = [], []
    for start in range(0, len(values), strip):
        here = rows[(rows >= start) & (rows < start + strip)]
        first = max(0, start - margin)
        part = slice(first, start + strip + margin)
        share = ni.gaussian_filter(mask[part].astype(np.float32), sigma)
        mean = ni.gaussian_filter(values[part].astype(np.float32) * mask[part], sigma) / np.maximum(share, 1e-3)
        means.append(mean[here - first][:, cols])
        shares.append(share[here - first][:, cols])
    return np.concatenate(means), np.concatenate(shares) > 0.5


def fibre_angle(papyrus, mask, um):
    """Direction of the horizontal fibres and how clearly they dominate the crossing ones.

    -> degrees from the image rows (positive = clockwise on screen); dominance from -1 (vertical) to 1 (horizontal).
    From the structure tensor of the layers just inside the sheet.
    """
    a, inside = shrink(papyrus, um, mask)
    a = a - ni.gaussian_filter(a, 1.0 / PIXEL)
    inside = ni.binary_erosion(inside, iterations=6)
    if inside.sum() < 400:
        return 0.0, 0.0
    gy, gx = ni.gaussian_filter(a, 1.2, (1, 0)), ni.gaussian_filter(a, 1.2, (0, 1))
    energy = (gy**2 + gx**2) * inside
    along = (np.degrees(np.arctan2(gy, gx)) + 180) % 180 - 90  # of the line, not of the gradient; -90 to 90
    horizontal = energy[np.abs(along) < 30].sum()
    vertical = energy[np.abs(along) > 60].sum()
    histogram = np.histogram(along, bins=61, range=(-30.5, 30.5), weights=energy)[0]
    peak = np.argmax(ni.gaussian_filter1d(histogram, 2)) - 30
    return float(peak), float((horizontal - vertical) / max(horizontal + vertical, 1e-9))


def shear(values, mask, angle):
    """Slide the columns so that rows at this angle become level."""
    height, width = values.shape
    x = np.arange(width)
    shift = np.round((x - width / 2) * np.tan(np.radians(angle))).astype(int)
    y = np.arange(height)[:, None] + shift[None]
    inside = (y >= 0) & (y < height)
    y = np.clip(y, 0, height - 1)
    return np.where(inside, values[y, x], 0), inside & mask[y, x]


def strips(values, mask, k):
    """Sum and pixel count of every strip of k columns, for every row -> [strips, rows] twice."""
    height, width = values.shape[0], values.shape[1] // k * k
    total = (values * mask)[:, :width].reshape(height, -1, k).sum(2).T
    count = mask[:, :width].reshape(height, -1, k).sum(2).T.astype(float)
    return total, count


def profile_variance(total, count, shift):
    """Variance over the height of the mean of all strips, each strip slid (in a circle) by its own shift."""
    height = total.shape[1]
    index = (np.arange(height)[None] + shift[:, None]) % height
    strip = np.arange(len(total))[:, None]
    values, weight = total[strip, index].sum(0), count[strip, index].sum(0)
    good = weight > 0.25 * weight.max()
    profile = values[good] / weight[good]
    weight = weight[good]
    return ((profile - np.average(profile, weights=weight)) ** 2 * weight).sum() / weight.sum()


def letters(ink_mask):
    """Connected ink of letter size (up to 6 mm high) and pen width (0.15 to 1.1 mm) -> [(slices, letters it may hold)]"""
    labels, _ = ni.label(ink_mask, np.ones((3, 3)))
    distance = ni.distance_transform_edt(ink_mask)
    found = []
    for i, box in enumerate(ni.find_objects(labels), 1):
        own = labels[box] == i
        height, width = own.shape[0] * PIXEL, own.shape[1] * PIXEL
        area = own.sum() * PIXEL**2
        pen = 2 * distance[box][own].max() * PIXEL
        if max(height, width) >= 1.0 and height <= 6 and 0.15 <= pen <= 1.1 and 0.15 < area < 9:
            found.append((box, min(4, max(1, width / 3))))
    return found


def rows_along(values, mask, centre_angle, seed=0):
    """Best angle for the rows and how much they stand out from the same map with its strips slid at random (z)."""
    random = np.random.default_rng(seed)
    k = max(8, int(STRIP / PIXEL))
    best = None
    for angle in centre_angle + ANGLES:
        total, count = strips(*shear(values, mask, angle), k)
        full = count.sum(1) > 0.3 * count.sum(1).max()
        total, count = total[full], count[full]
        if len(total) < 2:
            continue
        variance = profile_variance(total, count, np.zeros(len(total), int))
        if best is None or variance > best[0]:
            best = variance, angle, total, count
    if best is None:
        return 0.0, 0.0
    variance, angle, total, count = best
    n, height = total.shape
    # the best of 5 slides stands for the angles that were tried
    null = [max(profile_variance(total, count, random.integers(0, height, n)) for _ in range(5)) for _ in range(60)]
    return float(angle), float((variance - np.mean(null)) / max(np.std(null), 1e-9))


def flooded(p, inside):
    """Where the network calls most of the papyrus ink: over FLOOD of a 4 mm square. Letters are not that dense.

    It happens on some stretches of papyrus, on published meshes too. We do not know why.
    """
    size = int(4 / PIXEL)
    share = lambda values: ni.uniform_filter(values.astype(np.float32), size, mode='constant')
    full = share((p > 0.5) & inside) > FLOOD * np.maximum(share(inside), 0.3)
    return ni.maximum_filter(full & inside, int(2 / PIXEL)) & inside


def background_and_threshold(values):
    """Level of papyrus without ink on this page, and the level above which a pixel counts as ink."""
    background = np.median(values)
    return background, background + max(0.12, 0.5 * (np.percentile(values, 99.5) - background))


def letter_boxes(ink, mask, um):
    """Pieces of letter size outside flooded papyrus, as `writing` counts them -> [n, 4] row0, row1, col0, col1 in pixels"""
    p, inside = shrink(ink, um, mask)
    inside &= ~flooded(p, inside)
    if inside.sum() < 1500:
        return np.zeros((0, 4))
    _, threshold = background_and_threshold(p[inside])
    boxes = [(r.start, r.stop, c.start, c.stop) for (r, c), _ in letters((p > threshold) & inside)]
    return np.reshape(boxes, (-1, 4)) * (PIXEL * 1000 / um)


def writing(ink, mask, um, papyrus=None, other_face=None):
    """-> dict with the score and what it is made of.

    papyrus: picture of the fibres, for their direction. other_face: the same sheet read from the other side, used as the
    level this papyrus gives without ink.
    """
    p, inside = shrink(ink, um, mask)
    result = dict(area_cm2=round(float(mask.sum()) * (um * 1e-4) ** 2, 3))
    flood = flooded(p, inside)
    result['flooded'] = round(float(flood.sum() / max(inside.sum(), 1)), 3)
    inside &= ~flood  # the rest of the page is scored without it
    if inside.sum() < 1500:
        return {**result, 'score': 0.0}
    values = p[inside]
    background, threshold = background_and_threshold(values)
    contrast = float(np.percentile(values, 98) - background)
    result['contrast'] = round(contrast, 4)
    if other_face is not None:
        q = shrink(other_face, um, mask)[0][inside]
        result['contrast_other_face'] = round(float(np.percentile(q, 98) - np.median(q)), 4)

    ink_mask = (p > threshold) & inside
    count = sum(n for _, n in letters(ink_mask))
    result['letters_cm2'] = round(count / result['area_cm2'], 3)
    result['ink_fraction'] = round(float(ink_mask.sum() / inside.sum()), 4)

    level = np.clip((p - background) / max(np.percentile(values, 99) - background, 0.05), 0, 1)
    level = ni.gaussian_filter(level, 0.4 / PIXEL) * inside
    angle, dominance = fibre_angle(papyrus, mask, um) if papyrus is not None else (0.0, 0.0)
    row_angle, row_z = rows_along(level - level[inside].mean(), inside, angle)
    result.update(row_z=round(row_z, 2), row_angle=round(row_angle, 1))
    result.update(fibre_angle=angle, fibre_horizontal=round(dominance, 3))

    gain = max(contrast - 0.5 * result.get('contrast_other_face', 0), 0)
    result['score'] = round(float(gain * np.sqrt(result['letters_cm2']) * (1 + max(row_z, 0) / 2)), 4)
    return result
