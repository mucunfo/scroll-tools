#!/usr/bin/env python3
"""The two pictures of the README, from a finished run and the CT volume that the prediction was made on.

    python figures.py section OUT CT_ZARR Z picture.jpg --zoom Y0:Y1 X0:X1     one slice: CT, and every sheet in its own colour
    python figures.py opened  OUT CT_ZARR SHEET picture.jpg [--detail COL]     one sheet: where it lies in the scroll, and laid flat

CT_ZARR is the volume that index.json names; the level on which the prediction was made is read from there too. Needs Pillow besides the needs of sheets.py.
"""
import argparse, json, os
from collections import OrderedDict
from concurrent.futures import ThreadPoolExecutor

import numcodecs
import numpy as np
from PIL import Image, ImageDraw, ImageFont

from view import cut, grid, index, plane
from volume import Store

COLOURS = [(255, 82, 82), (64, 196, 255), (255, 214, 0), (178, 118, 255), (0, 230, 150), (255, 145, 40), (255, 120, 215), (150, 235, 60), (90, 130, 255), (0, 225, 225)]
WHITE = (255, 255, 255)
BASE = 0                            # level of CT_ZARR that has the voxels of the prediction; levels below count from it


def colours(sheets):
    """largest sheet first, each takes the least used colour that no sheet next to it has"""
    c = {}; used = [0] * len(COLOURS)
    for s in sheets:
        near = {c[e['sheet']] for k in ('outside', 'inside') for e in s[k] if e['sheet'] in c}
        k = min(range(len(COLOURS)), key=lambda i: (i in near, used[i], i)); c[s['name']] = k; used[k] += 1
    return {n: COLOURS[k] for n, k in c.items()}


def grey(a, lo, hi, top=255): return np.clip((a.astype(float) - lo) / max(hi - lo, 1e-6) * top, 0, 255).astype(np.uint8)


def levels(a): return np.percentile(a[a > 0], (2, 99.6)) if (a > 0).any() else (0, 1)


def slice_of(ct, z, box, level, size, top=255):
    """CT slice of box ((y0, y1), (x0, x1)) in voxels of level 0, resized to size (w, h)"""
    f = 2 ** level; a = plane(ct, BASE + level, z // f, [[v // f for v in b] for b in box], 1); return Image.fromarray(grey(a, *levels(a), top)).resize(size, Image.LANCZOS).convert('RGB')


def lines(im, out, sheets, colour, z, box, width, up=1):
    """draws the cut of every sheet with the height z; twice as fine and then reduced, so that the lines are smooth"""
    w, h = im.size; big = np.asarray(im.resize((2 * w, 2 * h), Image.BICUBIC)).copy(); k = 2 * w / (box[1][1] - box[1][0]); r = np.arange(-(width - 1), width + 1)
    for s in sheets:
        if not s['bbox_xyz'][0][2] <= z <= s['bbox_xyz'][1][2]: continue
        q = np.unique(np.rint((cut(f'{out}/sheets/{s["name"]}', z, up) - [box[0][0], box[1][0]]) * k).astype(int), axis=0)
        for dy in r:
            for dx in r: e = q + [dy, dx]; e = e[(e >= 0).all(1) & (e < [2 * h, 2 * w]).all(1)]; big[e[:, 0], e[:, 1]] = colour[s['name']]
    return Image.fromarray(big).resize((w, h), Image.LANCZOS)


def text(d, xy, s, size=26, fill=WHITE, anchor='la'): d.text(xy, s, fill, ImageFont.load_default(size), anchor=anchor, stroke_width=3, stroke_fill=(0, 0, 0))


def bar(d, x, y, px_per_cm, cm, label):
    """scale bar that ends at (x, y)"""
    d.line((x - px_per_cm * cm, y, x, y), WHITE, 5); text(d, (x - px_per_cm * cm / 2, y - 8), label, 24, anchor='mb')


def outline(sheets, z, margin=60):
    s = [e['bbox_xyz'] for e in sheets if e['bbox_xyz'][0][2] <= z <= e['bbox_xyz'][1][2]]; lo, hi = np.min([b[0] for b in s], 0), np.max([b[1] for b in s], 0); return [[max(0, int(lo[k]) - margin), int(hi[k]) + margin] for k in (1, 0)]


def section(a):
    idx = index(a.out); sheets = idx['sheets']; um = idx['voxel_um']; z = int(a.what); col = colours(sheets); box = outline(sheets, z); H = 1160; W = round(H * (box[1][1] - box[1][0]) / (box[0][1] - box[0][0]))
    mid = [(b[0] + b[1]) // 2 for b in box]                         # without --zoom: the middle of the slice
    zoom = [[int(v) for v in b.split(':')] for b in a.zoom] if a.zoom else [[m - 300, m + 300] for m in mid]; h = (H - 12) // 2; w = round(h * (zoom[1][1] - zoom[1][0]) / (zoom[0][1] - zoom[0][0])); im = Image.new('RGB', (W + 12 + w, H)); im.paste(lines(slice_of(a.ct, z, box, 1, (W, H), 120), a.out, sheets, col, z, box, 2, idx['per_prediction_voxel']), (0, 0))
    small = slice_of(a.ct, z, zoom, 0, (w, h)); im.paste(small, (W + 12, 0)); im.paste(lines(Image.eval(small, lambda v: v * .6), a.out, sheets, col, z, zoom, 2, idx['per_prediction_voxel']), (W + 12, H - h)); d = ImageDraw.Draw(im); k = H / (box[0][1] - box[0][0])
    d.rectangle([(zoom[1][0] - box[1][0]) * k, (zoom[0][0] - box[0][0]) * k, (zoom[1][1] - box[1][0]) * k, (zoom[0][1] - box[0][0]) * k], outline=WHITE, width=4)
    text(d, (16, 12), 'a line in one colour = one sheet', 34); text(d, (W + 26, 10), 'CT'); text(d, (W + 26, H - h + 10), 'CT + sheets'); bar(d, W - 24, H - 24, k / um * 1e4, 1, '1 cm'); bar(d, W + w - 12, H - 24, h / (zoom[0][1] - zoom[0][0]) / um * 1e3, 1, '1 mm'); return im


class Volume:
    """CT values at scattered points, by the chunk, the last ones kept"""

    def __init__(self, path, level, keep=250):
        self.s = Store(path); self.f = 2 ** level; self.level = BASE + level; m = json.loads(self.s(f'{self.level}/.zarray')); self.C = m['chunks']; self.sep = m.get('dimension_separator', '.'); self.cod = numcodecs.get_codec(m['compressor']) if m['compressor'] else None; self.t = m['dtype']; self.keep = keep; self.old = OrderedDict()

    def chunk(self, i):
        if i in self.old: return self.old[i]
        b = self.s(f'{self.level}/' + self.sep.join(map(str, i))); c = np.frombuffer(self.cod.decode(b) if self.cod else b, self.t).reshape(self.C) if b else None
        self.old[i] = c
        while len(self.old) > self.keep: self.old.popitem(last=False)
        return c

    def __call__(self, zyx):
        """nearest voxel; zyx (n, 3) in voxels of level 0"""
        q = np.rint((zyx + .5) / self.f - .5).astype(np.int64); c = q // self.C; key, inv = np.unique(c, axis=0, return_inverse=True); order = np.argsort(inv.ravel(), kind='stable'); cuts = np.searchsorted(inv.ravel()[order], np.arange(len(key) + 1)); v = np.zeros(len(q), np.float32)

        def one(i):
            a = self.chunk(tuple(int(n) for n in key[i])); j = order[cuts[i]:cuts[i + 1]]
            if a is not None: p = q[j] - key[i] * self.C; v[j] = a[p[:, 0], p[:, 1], p[:, 2]]
        with ThreadPoolExecutor(12) as ex: list(ex.map(one, range(len(key))))
        return v


def flat(sheet, up, ct, level, cols, step, px, deep=(-1, 0, 1)):
    """CT on the sheet between two columns of its grid, `px` voxels to a pixel, mean of a few depths; 0 outside the sheet"""
    g = np.stack([v[:, cols[0]:cols[1]] for v in grid(sheet, up)], -1); ok = g[..., 2] > 0; n = step // px; vol = Volume(ct, level); R = []
    du, dv = np.zeros_like(g), np.zeros_like(g); du[:, 1:-1] = g[:, 2:] - g[:, :-2]; dv[1:-1] = g[2:] - g[:-2]; nor = np.cross(du, dv); good = ok.copy(); good[:, 1:-1] &= ok[:, 2:] & ok[:, :-2]; good[1:-1] &= ok[2:] & ok[:-2]; nor /= np.maximum(np.linalg.norm(nor, axis=-1, keepdims=True), 1e-6); nor[~good] = 0
    f = (np.arange(n) + .5) / n
    for r in range(0, g.shape[0] - 1, 24):                           # a few rows of the grid at a time
        a, b = r, min(g.shape[0], r + 25); m = ok[a:b - 1, :-1] & ok[a + 1:b, :-1] & ok[a:b - 1, 1:] & ok[a + 1:b, 1:]; i, j = np.nonzero(m); out = np.zeros((*m.shape, n, n), np.float32)
        if len(i):
            u, w = f[None, :, None, None], f[None, None, :, None]; mix = lambda q: (q[a:b][i, j][:, None, None] * (1 - u) + q[a:b][i + 1, j][:, None, None] * u) * (1 - w) + (q[a:b][i, j + 1][:, None, None] * (1 - u) + q[a:b][i + 1, j + 1][:, None, None] * u) * w; p, t = mix(g), mix(nor)
            out[i, j] = np.mean([vol((p + t * k).reshape(-1, 3)).reshape(p.shape[:3]) for k in deep], 0)
        R.append(out.transpose(0, 2, 1, 3).reshape(m.shape[0] * n, m.shape[1] * n))
    return np.concatenate(R)


def opened(a):
    idx = index(a.out); um = idx['voxel_um']; s = next(e for e in idx['sheets'] if e['name'] == a.what); d0 = f'{a.out}/sheets/{a.what}'; up = idx['per_prediction_voxel']; Z, _, X = grid(d0, up); ok = X > 0; step = round(1 / json.load(open(f'{d0}/meta.json'))['scale'][0] / up)
    z = int(np.bincount(Z[ok].astype(int)).argmax()) if a.z is None else a.z; box = outline(idx['sheets'], z); W, gap = 1800, 14; red = {a.what: (255, 70, 60)}; use = np.flatnonzero(ok.any(0)); c0, c1 = use[0], use[-1] + 1
    side = 620; w = round(side * (box[1][1] - box[1][0]) / (box[0][1] - box[0][0])); where = lines(slice_of(a.ct, z, box, 1, (w, side), 170), a.out, [s], red, z, box, 2, up)
    n = a.rows; wide = W - w - gap; per = -(-(c1 - c0) // n); px = step // 2; strip = flat(d0, up, a.ct, 1, (c0, c1), step, px); lo, hi = levels(strip); k = wide / (per * step / px); rows = []
    for i in range(n):
        q = strip[:, i * per * step // px:(i + 1) * per * step // px]; q = np.pad(q, ((0, 0), (0, per * step // px - q.shape[1]))); rows.append(Image.fromarray(grey(q[np.flatnonzero(q.any(1))[0]:np.flatnonzero(q.any(1))[-1] + 1], lo, hi))); rows[-1] = rows[-1].resize((wide, round(rows[-1].height * k)), Image.LANCZOS)
    high = sum(r.height for r in rows) + gap * (n - 1) + 44; top = max(side, high); m = a.detail if a.detail is not None else c0 + per * 3 // 2; span = round(W * 2 / step); near = flat(d0, up, a.ct, 0, (m - span // 2, m - span // 2 + span + 1), step, 2)[:, :W]; near = near[np.flatnonzero(near.any(1))[0]:np.flatnonzero(near.any(1))[-1] + 1]; near = Image.fromarray(grey(near, *levels(near)))
    im = Image.new('RGB', (W, top + gap + near.height)); im.paste(where, (0, (top - side) // 2)); y = (top - high) // 2 + 44; d = ImageDraw.Draw(im)
    for i, r in enumerate(rows):
        im.paste(r, (w + gap, y)); u, v = ((m + e * span / 2 - c0 - i * per) * wide / per for e in (-1, 1))
        if v > 0 and u < wide: d.rectangle([w + gap + max(0, u), y, w + gap + min(wide, v) - 1, y + r.height - 1], outline=(255, 214, 0), width=4)
        y += r.height + gap
    im.paste(near, (0, top + gap)); d.rectangle([0, top + gap, W - 1, im.height - 1], outline=(255, 214, 0), width=4)
    text(d, (10, (top - side) // 2 + 6), 'in the scroll', 28); text(d, (w + gap + 10, (top - high) // 2 + 6), f'the same sheet, opened: {s["area_cm2"]:.0f} cm2, {(c1 - c0) * step * um * 1e-4:.0f} cm long' + (f' (cut into {n} rows here)' if n > 1 else ''), 28); text(d, (14, top + gap + 10), 'the fibres in the yellow box', 28)
    bar(d, w - 16, (top + side) // 2 - 16, w / (box[1][1] - box[1][0]) / um * 1e4, 1, '1 cm'); bar(d, W - 24, im.height - 24, 1e4 / um / 2, .5, '5 mm'); return im


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); p.add_argument('kind', choices=('section', 'opened')); p.add_argument('out'); p.add_argument('ct'); p.add_argument('what', metavar='Z or SHEET'); p.add_argument('picture')
    p.add_argument('--zoom', nargs=2, metavar=('Y0:Y1', 'X0:X1')); p.add_argument('--rows', type=int, default=4, help='opened: rows the sheet is cut into'); p.add_argument('--detail', type=int, help='opened: grid column in the middle of the close-up'); p.add_argument('--z', type=int, help='opened: height of the slice')
    global BASE; a = p.parse_args(); BASE = index(a.out).get('volume_level') or 0; im = {'section': section, 'opened': opened}[a.kind](a); im.save(a.picture, quality=90); print(a.picture, im.size, f'{os.path.getsize(a.picture) / 1e6:.2f} MB')


if __name__ == '__main__': main()
