"""Rows of writing on a page: where the baselines run, how tall the letters are, how far apart the rows.

A measurement of what is on the ink map, not a proof that it is writing: look at `row_z` in the report first.
"""

import numpy as np
from PIL import Image, ImageDraw, ImageFont
from scipy import ndimage as ni
from scipy.signal import find_peaks

import figure
from score import PIXEL, letters, shear, shrink

CLOSEST = 3.5  # mm between two rows
LINE, TEXT = (90, 200, 255), (200, 230, 255)


def find_rows(ink, mask, um, angle):
    """-> [dict(top, baseline, letters)] in mm from the top of the page, at its middle column; the rows run at `angle`.

    Half height of the ink profile gives top and baseline; letters are the heights in mm of the separate letter-sized
    pieces of ink that stand on the row.
    """
    p, inside = shrink(ink, um, mask)
    values = p[inside]
    background = np.median(values)
    p, inside = shear(p - background, inside, angle)
    count = inside.sum(1)
    profile = (np.clip(p, 0, None) * inside).sum(1) / np.maximum(count, 1)
    profile[count < 0.2 * count.max()] = 0
    smooth = ni.gaussian_filter1d(profile, 0.4 / PIXEL)
    peaks, _ = find_peaks(smooth, distance=CLOSEST / PIXEL, prominence=0.3 * smooth.max(), height=0.35 * smooth.max())

    threshold = max(0.12, 0.5 * (np.percentile(values, 99.5) - background))
    pieces = [box for box, _ in letters((p > threshold) & inside)]
    found = []
    for i, peak in enumerate(peaks):
        above = smooth[(peaks[i - 1] + peak) // 2 if i else 0 : peak + 1]
        below = smooth[peak : (peak + peaks[i + 1]) // 2 if i + 1 < len(peaks) else len(smooth)]
        low = min(above.min(), below.min())
        half = (smooth[peak] + low) / 2
        top = peak - next((k for k, v in enumerate(above[::-1]) if v < half), len(above))
        bottom = peak + next((k for k, v in enumerate(below) if v < half), len(below))
        heights = [
            (b[0].stop - b[0].start) * PIXEL
            for b in pieces
            if b[0].start < peak < b[0].stop and (b[0].stop - b[0].start) * PIXEL >= 1
        ]
        found.append(dict(top=top * PIXEL, baseline=bottom * PIXEL, letters=heights))
    return [
        dict(
            top=round(float(r['top']), 2),
            baseline=round(float(r['baseline']), 2),
            letters=np.round(r['letters'], 1).tolist(),
        )
        for r in found
    ]


def picture(ink, mask, um, angle, found):
    """The ink map with its baselines, and the measurements beside them."""
    low, high = figure.ink_window(ink, mask)
    page = Image.fromarray(figure.grey(ink, mask, low, high)).convert('RGB')
    size = max(14, page.width // 60)
    font = ImageFont.load_default(size)
    texts = []
    for i, row in enumerate(found):
        text = f'row {i + 1}: {row["baseline"] - row["top"]:.1f} mm high'
        if min(row['top'], page.height * um / 1000 - row['baseline']) < 0.5:
            text += ', cut by the edge'
        if row['letters']:
            text += f'\nletter-sized pieces of ink: {len(row["letters"])}, median {np.median(row["letters"]):.1f} mm'
        if i + 1 < len(found):
            text += f'\n{found[i + 1]["baseline"] - row["baseline"]:.1f} mm to the next baseline'
        texts.append(text)

    measure = ImageDraw.Draw(page)
    beside = max([measure.multiline_textbbox((0, 0), text, font=font)[2] for text in texts], default=0) + size
    out = Image.new('RGB', (page.width + int(beside), page.height), figure.BACKGROUND)
    out.paste(page, (0, 0))
    draw = ImageDraw.Draw(out)
    slope, middle, per_mm = np.tan(np.radians(angle)), page.width / 2, 1000 / um
    for row, text in zip(found, texts):
        ends = [(x, row['baseline'] * per_mm + (x - middle) * slope) for x in (0, page.width)]
        draw.line(ends, fill=LINE, width=max(2, size // 9))
        draw.text((page.width + size // 2, ends[1][1] - 2.6 * size), text, font=font, fill=TEXT)
    return figure.bar(out, um)
