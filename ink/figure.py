"""Pictures of a sheet, every one with a 1 cm bar."""

import numpy as np
from PIL import Image, ImageDraw, ImageFont

BACKGROUND = (18, 18, 18)


def picture(image):
    return image if isinstance(image, Image.Image) else Image.fromarray(image)


def in_strips(make, *maps, rows=1024):
    """make(*maps), strip after strip, so that a large page needs little more memory than its result."""
    return np.concatenate([make(*(m[i : i + rows] for m in maps)) for i in range(0, len(maps[0]), rows)])


def grey(values, mask, low=None, high=None):
    """8 bit picture of a map; low and high default to its 1st and 99.5th percentile."""
    inside = values[mask] if mask.any() else np.zeros(1)
    low = np.percentile(inside, 1) if low is None else low
    high = np.percentile(inside, 99.5) if high is None else high
    low, span = np.float32(low), np.float32(max(high - low, 1e-6))
    return in_strips(lambda v, m: (np.clip((v - low) / span, 0, 1) * 255 * m).astype(np.uint8), values, mask)


def ink_window(ink, mask):
    """Display window: the background is black and the strongest ink is white, but the range is never narrower than 0.25,
    so that an empty sheet does not look written."""
    inside = ink[mask] if mask.any() else np.zeros(1)
    low = float(np.percentile(inside, 60))
    return low, max(float(np.percentile(inside, 99.7)), low + 0.25)


def fibres(stack, half, back=False):
    """The papyrus as the eye would see it from the written face: mean of the first 60 um or so under it."""
    layers = stack[half - 1 : half + 6] if back else stack[half - 5 : half + 2]
    return layers.astype(np.float32).mean(0)


def overlay(papyrus, ink, mask):
    """Ink in warm red over the fibres."""
    low, high = ink_window(ink, mask)
    red = np.float32([255, 60, 30])

    def mix(under, ink, mask):
        alpha = np.clip((ink - low) / (high - low), 0, 1)[..., None] * np.float32(0.85) * mask[..., None]
        return (under[..., None] * np.float32(0.8) * (1 - alpha) + alpha * red).astype(np.uint8)

    return in_strips(mix, grey(papyrus, mask), ink, mask)


def bar(image, um, caption='', cm=1.0):
    """The picture with a strip under it: a bar of `cm` centimetres, then the caption, wrapped to the width."""
    image = picture(image).convert('RGB')
    length = cm * 1e4 / um
    size = max(12, int(min(image.width / 45, 40)))
    font = ImageFont.load_default(size)
    width = max(image.width, int(length + 6 * size))

    draw = ImageDraw.Draw(image)
    lines = ['']
    for word in (caption or '').split():
        longer = (lines[-1] + ' ' + word).strip()
        if lines[-1] and draw.textlength(longer, font=font) > width - 2 * size:
            lines.append(word)
        else:
            lines[-1] = longer
    lines = [line for line in lines if line]

    spacing = 1.35 * size
    out = Image.new('RGB', (width, int(image.height + 2.4 * size + spacing * len(lines))), BACKGROUND)
    out.paste(image, (0, 0))
    draw = ImageDraw.Draw(out)
    y, thick = image.height + size, max(2, size // 6)
    draw.rectangle([size, y - thick, size + length, y + thick], fill=(255, 255, 255))
    draw.text((size + length + 0.6 * size, y - 0.65 * size), f'{cm:g} cm', font=font, fill=(255, 255, 255))
    for i, line in enumerate(lines):
        draw.text((size, y + 0.8 * size + i * spacing), line, font=font, fill=(200, 200, 200))
    return out


def fit(image, width):
    image = picture(image)
    if image.width <= width:
        return image
    return image.resize((width, round(image.height * width / image.width)), Image.LANCZOS)


def panel(tiles, um, columns=3, width=560, caption=None, size=17):
    """[(title, uint8 picture)] at one common scale -> one picture with a single 1 cm bar."""
    scale = min(1, width / max(image.shape[1] for _, image in tiles))
    font = ImageFont.load_default(size)
    small = []
    for title, image in tiles:
        image = Image.fromarray(image).convert('RGB')
        smaller = max(1, round(image.width * scale)), max(1, round(image.height * scale))
        small.append((title, image.resize(smaller, Image.LANCZOS)))

    cell = max(image.width for _, image in small) + 10
    rows = [small[i : i + columns] for i in range(0, len(small), columns)]
    heights = [max(image.height for _, image in row) + size + 17 for row in rows]
    out = Image.new('RGB', (cell * min(columns, len(small)), sum(heights)), BACKGROUND)
    draw = ImageDraw.Draw(out)
    y = 0
    for row, height in zip(rows, heights):
        for i, (title, image) in enumerate(row):
            draw.text((i * cell + 4, y + 6), title, font=font, fill=(255, 255, 255))
            out.paste(image, (i * cell, y + size + 13))
        y += height
    return bar(out, um / scale, caption)
