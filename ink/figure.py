"""Pictures of a read sheet, every one with a 1 cm bar."""
import numpy as np
from PIL import Image, ImageDraw, ImageFont


def grey(a, m, lo=None, hi=None):
    v = a[m] if m.any() else np.zeros(1); lo = np.percentile(v, 1) if lo is None else lo; hi = np.percentile(v, 99.5) if hi is None else hi
    return (np.clip((a - lo) / max(hi - lo, 1e-6), 0, 1) * 255 * m).astype(np.uint8)


def ink_window(p, m):
    """Display window: background black, the strongest ink white; never stretched so far that an empty sheet looks written."""
    v = p[m] if m.any() else np.zeros(1); lo = float(np.percentile(v, 60)); return lo, max(float(np.percentile(v, 99.7)), lo + .25)


def composite(A, half, back=False):
    """Papyrus as the eye would see it from the written face: mean of the first 60 um or so under it."""
    return (A[half - 1:half + 6] if back else A[half - 5:half + 2]).astype(np.float32).mean(0)


def bar(img, um, text='', cm=1.0):
    """Strip under the picture: a bar of `cm` centimetres, then the caption wrapped to the width of the picture."""
    img = (img if isinstance(img, Image.Image) else Image.fromarray(img)).convert('RGB'); L = cm * 1e4 / um; s = max(12, int(min(img.width / 45, 40))); f = ImageFont.load_default(s); d = ImageDraw.Draw(img); W = max(img.width, int(L + 6 * s)); lines = ['']
    for w in (text or '').split():
        t = (lines[-1] + ' ' + w).strip()
        if d.textlength(t, font=f) > W - 2 * s and lines[-1]: lines.append(w)
        else: lines[-1] = t
    q = 1.35 * s; o = Image.new('RGB', (W, int(img.height + 2 * s + q * len([l for l in lines if l]) + .4 * s)), (18, 18, 18)); o.paste(img, (0, 0)); d = ImageDraw.Draw(o); y = img.height + s; t = max(2, s // 6)
    d.rectangle([s, y - t, s + L, y + t], fill=(255, 255, 255)); d.text((s + L + .6 * s, y - .65 * s), f'{cm:g} cm', font=f, fill=(255, 255, 255))
    for i, l in enumerate(lines): d.text((s, y + .8 * s + i * q), l, font=f, fill=(200, 200, 200))
    return o


def overlay(c, p, m):
    """Ink in warm red over the papyrus fibres."""
    g = grey(c, m).astype(np.float32) * .8; lo, hi = ink_window(p, m); a = np.clip((p - lo) / (hi - lo), 0, 1)[..., None] * .85 * m[..., None]
    return (g[..., None] * (1 - a) + a * np.float32([255, 60, 30])).astype(np.uint8)


def fit(img, width):
    img = img if isinstance(img, Image.Image) else Image.fromarray(img); return img if img.width <= width else img.resize((width, round(img.height * width / img.width)), Image.LANCZOS)


def panel(tiles, um, cols=3, width=560, caption=None):
    """[(title, uint8 image)] at one common scale -> one picture with a single 1 cm bar."""
    k = min(1, width / max(i.shape[1] for _, i in tiles)); f = ImageFont.load_default(17); im = [(t, Image.fromarray(i).convert('RGB').resize((max(1, round(i.shape[1] * k)), max(1, round(i.shape[0] * k))), Image.LANCZOS)) for t, i in tiles]
    w = max(i.width for _, i in im) + 10; rows = [im[a:a + cols] for a in range(0, len(im), cols)]; H = [max(i.height for _, i in r) + 34 for r in rows]
    o = Image.new('RGB', (w * min(cols, len(im)), sum(H)), (18, 18, 18)); d = ImageDraw.Draw(o); y = 0
    for r, h in zip(rows, H):
        for j, (t, i) in enumerate(r): d.text((j * w + 4, y + 6), t, font=f, fill=(255, 255, 255)); o.paste(i, (j * w, y + 30))
        y += h
    return bar(o, um / k, caption)
