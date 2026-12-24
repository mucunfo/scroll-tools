"""Side-by-side pictures of one block.

usage: figures.py BLOCK OUT LABEL=FOLDER...  [--z Z] [--crop Y X SIZE] [--width 900]      OUT.jpg writes OUT_cut.jpg and OUT_surface.jpg, anything else writes png

OUT_cut.png      one XY slice of the tomography per method: every patch cuts the slice as a line, one colour per patch; the reference comes first
OUT_surface.png  the three largest patches of each method, flattened: mean tomography within 1.5 voxels of the surface. Papyrus fibres should run without a break
"""
import argparse, colorsys, sys
from common import *
from score import patches
from PIL import Image, ImageDraw, ImageFont
from scipy.ndimage import map_coordinates


def font(s): return ImageFont.load_default(s)


def segments(P, ok, z):
    """where a grid surface crosses the plane Z = z, as line segments (y0, x0, y1, x1)"""
    v = quads(ok); a, b, c, d = P[:-1, :-1][v], P[:-1, 1:][v], P[1:, :-1][v], P[1:, 1:][v]; out = []
    for t in ((a, b, c), (d, c, b)):
        t = np.stack(t, 1); s = t[..., 0] > z; m = s.any(1) & ~s.all(1); t, s = t[m], s[m]
        if not len(t): continue
        odd = np.where(s.sum(1) == 1, s.argmax(1), (~s).argmax(1)); i = np.arange(len(t)); p = t[i, odd]; q = []
        for k in (1, 2): r = t[i, (odd + k) % 3]; f = (z - p[:, 0]) / (r[:, 0] - p[:, 0]); q.append(p[:, 1:] + f[:, None] * (r[:, 1:] - p[:, 1:]))
        out.append(np.concatenate(q, 1))
    return np.concatenate(out) if out else np.zeros((0, 4))


def grey(a, lo=1, hi=99.7, top=255):
    v = a[a > 0]
    if not len(v): return np.zeros(a.shape, np.uint8)
    l, h = np.percentile(v, [lo, hi]); return np.clip((a.astype(float) - l) / max(h - l, 1) * top, 0, top).astype(np.uint8)


def cut(I, lines, label, scale):
    im = Image.fromarray(np.stack([I] * 3, -1)).resize((I.shape[1] * scale,) * 2, 2); d = ImageDraw.Draw(im); g = np.random.default_rng(5)
    for s in lines:
        c = tuple(int(255 * k) for k in colorsys.hsv_to_rgb(g.random(), .75, 1))
        for y0, x0, y1, x1 in s: d.line([((x0 + .5) * scale, (y0 + .5) * scale), ((x1 + .5) * scale, (y1 + .5) * scale)], fill=c, width=scale + 1)
    return im


def flat(V, o, P, ok, size, res=2.):
    """tomography on the surface, `res` pixels per voxel-step chosen so that one pixel is about 1/res voxel"""
    st = np.nanmedian(np.linalg.norm(np.diff(np.where(ok[..., None], P, np.nan), axis=0), axis=-1)); k = max(1, int(round(st * res / 2))); h, w = ok.shape
    yy, xx = np.meshgrid(np.arange(0, h - 1, 1 / k), np.arange(0, w - 1, 1 / k), indexing='ij'); Q = np.stack([map_coordinates(P[..., c], [yy, xx], order=1) for c in range(3)], -1); a, b = np.floor(yy).astype(int), np.floor(xx).astype(int); v = ok[a, b] & ok[a + 1, b] & ok[a, b + 1] & ok[a + 1, b + 1]
    N = np.cross(np.gradient(Q, axis=0), np.gradient(Q, axis=1)); N /= np.linalg.norm(N, axis=-1, keepdims=True) + 1e-9; q = Q[v]; lo = np.floor(q.min(0)).astype(int) - 4; hi = np.ceil(q.max(0)).astype(int) + 5
    C = V.read(*[(int(o[i] + lo[i]), int(o[i] + hi[i])) for i in range(3)]); S = np.stack([map_coordinates(C, (Q + d * N - lo).reshape(-1, 3).T, order=1, output=np.float32, mode='nearest').reshape(v.shape) for d in (-1.5, -.5, .5, 1.5)]).mean(0)
    G = np.where(v, np.maximum(grey(np.where(v, S, 0), 1, 99.5), 1), 0).astype(np.uint8); s = min(size / G.shape[0], size / G.shape[1]); im = Image.new('L', (size, size)); im.paste(Image.fromarray(G).resize((max(1, int(G.shape[1] * s)), max(1, int(G.shape[0] * s))), 1)); return im


def bar(w, text, size=22, h=34):
    im = Image.new('RGB', (w, h), 'white'); ImageDraw.Draw(im).text((6, 5), text, fill='black', font=font(size)); return im


def main(name, out, sets, z=None, width=900, top=3, crop=None):
    b = block(name); o, n = b['o'], b['n']; um = SCROLLS[b['scroll']]['um']; cm2 = (um * 1e-4) ** 2; V = ct(b['scroll']); z = n // 2 if z is None else z; I = grey(V.read((o[0] + z, o[0] + z + 1), (o[1], o[1] + n), (o[2], o[2] + n))[0], top=150)
    r = np.load(f'{WORK}/ref/{name}.npz'); y0, x0, m = crop or (0, 0, n); I = I[y0:y0 + m, x0:x0 + m]; scale = max(1, round(1800 / m)); cols = []; rend = []; name_ = lambda k: (f'{out[:-4]}_{k}.jpg',) if out.endswith('.jpg') else (f'{out}_{k}.png',)
    im = Image.fromarray(np.stack([I] * 3, -1)).resize((m * scale,) * 2, 2); d = ImageDraw.Draw(im); k = np.abs(r['x'][:, 0] - z) < 2.5; pal = [tuple(int(255 * q) for q in colorsys.hsv_to_rgb((s * .381966) % 1, .8, 1)) for s in range(len(r['rel']))]
    for (_, y, x), s, g in zip(r['x'][k], r['s'][k], r['ok'][k]): y, x = (y - y0 + .5) * scale, (x - x0 + .5) * scale; e = scale * (.9 if g else .45); d.ellipse([x - e, y - e, x + e, y + e], fill=pal[s] if g else (120, 120, 120))
    cols.append((im, f'reference (published meshes), one colour per layer; grey: not judged'))
    for label, ps in sets:
        L = [segments(P, ok, z) - [y0, x0, y0, x0] for _, P, ok in ps]; A = np.array([quad_area(P, quads(ok)).sum() * cm2 for _, P, ok in ps]); cols.append((cut(I, [l for l, a in zip(L, A) if a >= .1], label, scale), f'{label}: {(A >= .1).sum()} patches of 0.1 cm2 or more'))
        row = []
        for j in np.argsort(-A)[:top]:
            f = flat(V, o, ps[j][1], ps[j][2], width); ImageDraw.Draw(f).text((8, 8), f'{A[j]:.2f} cm2', fill=255, font=font(30)); row.append(np.asarray(f))
        while len(row) < top: row.append(np.zeros((width, width), np.uint8))
        rend.append((label, np.hstack(row)))
    P = [np.vstack([np.asarray(bar(width, t, 20)), np.asarray(im.resize((width, width), 1))]) for im, t in cols]; k = 3 if len(P) > 4 else len(P)
    while len(P) % k: P.append(np.full_like(P[0], 255))
    head = bar(width * k, f"{b['scroll']}, block {name}: z {o[0] + z}, y {o[1] + y0}-{o[1] + y0 + m}, x {o[2] + x0}-{o[2] + x0 + m}, voxel {um} um ({m * um / 1000:.1f} mm wide)", 24, 40)
    Image.fromarray(np.vstack([np.asarray(head)] + [np.hstack(P[i:i + k]) for i in range(0, len(P), k)])).save(*name_('cut'), quality=85)
    Image.fromarray(np.vstack([np.vstack([np.asarray(bar(R.shape[1], f'{t}: its {top} largest patches', 26, 42)), np.stack([R] * 3, -1)]) for t, R in rend])).resize((width * top * 2 // 3, sum(R.shape[0] + 42 for _, R in rend) * 2 // 3), 1).save(*name_('surface'), quality=85)


if __name__ == '__main__':
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); a.add_argument('block'); a.add_argument('out'); a.add_argument('sets', nargs='+', help='LABEL=FOLDER; FOLDER ends in :local for block voxels'); a.add_argument('--z', type=int); a.add_argument('--crop', type=int, nargs=3, help='y x size inside the block'); a.add_argument('--width', type=int, default=900, help='pixels per panel'); a = a.parse_args(); b = block(a.block); S = []
    for s in a.sets: l, f = s.split('=', 1); loc = f.endswith(':local'); S.append((l, patches(f[:-6] if loc else f, (0, 0, 0) if loc else b['o'])))
    main(a.block, a.out, S, a.z, a.width, crop=a.crop)
