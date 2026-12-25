"""The same place of the papyrus on every mesh: fibres above, a cut through the scroll below.

usage: same_place.py OUT.jpg BLOCK... --sets LABEL=METHOD...      METHOD is a folder of WORK/out/BLOCK, such as sheets, tracks_dense, growpatch

The place is picked from the published meshes alone: the square of --mm millimetres with most papyrus that the reference trusts, whatever the methods make of it.
Fibres: the tomography on the method's own surface, where a patch of 0.1 cm2 or more lies within 4 voxels of the published sheet. Black: no such patch. Yellow: one patch ends, another begins.
Cut: the slice through the middle of the place. White is the sheet shown above, every other patch has its own colour.
"""
import argparse, colorsys
from common import *
from figures import font, grey, segments
from score import patches
from PIL import Image, ImageDraw
from scipy.ndimage import map_coordinates, uniform_filter
from scipy.spatial import cKDTree
import reference

NEAR, LAT, LEAST = 4., 1.5, .1


def finer(P, ok, step, px=1.):
    """the grid resampled to one point per `px` voxels -> points, valid"""
    k = step / px; h, w = ok.shape; y, x = np.meshgrid(np.arange(0, h - 1, 1 / k), np.arange(0, w - 1, 1 / k), indexing='ij'); a, b = y.astype(int), x.astype(int)
    v = ok[a, b] & ok[a + 1, b] & ok[a, b + 1] & ok[a + 1, b + 1]; return np.stack([map_coordinates(P[..., c], [y, x], order=1) for c in range(3)], -1), v


def place(b, side):
    """the square of `side` voxels with most trusted papyrus on one published piece -> name, points, valid (one per voxel, block voxels)"""
    o, n = b['o'], b['n']; scroll = b['scroll']; kind = SCROLLS[scroll]['kind']; r = np.load(f'{WORK}/ref/{b["id"]}.npz'); tree = cKDTree(r['x'][r['ok']]); best = (0,)
    for name, _, P, ok in dict(wraps=reference.wraps, verified=reference.verified, meshes=reference.plain)[kind](scroll, o, n):
        P = P - np.float32(o); ok = ok & ((P > 8) & (P < n - 9)).all(-1)
        if ok.sum() < 9: continue
        step = float(np.median(np.linalg.norm(np.diff(P, axis=1), axis=-1)[ok[:, 1:] & ok[:, :-1]])); d = np.full(ok.shape, np.inf); d[ok] = tree.query(P[ok], distance_upper_bound=4)[0]; m = max(2, round(side / step))
        g = np.pad((d < 4).astype(float), m); s = uniform_filter(g, m, mode='constant'); i = np.unravel_index(s.argmax(), s.shape)
        if s[i] > best[0]: best = (s[i], name, P, ok, step, [int(np.clip(k - m - m // 2, 0, max(0, q - m - 1))) for k, q in zip(i, ok.shape)], m)
    share, name, P, ok, step, (y, x), m = best; Q, v = finer(P[y:y + m + 1, x:x + m + 1], ok[y:y + m + 1, x:x + m + 1], step); print(f'{b["id"]}: {name}, {share:.0%} of the square is trusted papyrus', flush=True); return name, Q, v, (P, ok)


def on_place(ps, Q, N, v, um):
    """for every pixel of the place: how far along the normal the nearest patch is, and which patch"""
    X, I, keep = [], [], []
    for j, (_, P, ok) in enumerate(ps):
        if quad_area(P, quads(ok)).sum() * (um * 1e-4) ** 2 < LEAST: continue
        keep.append(j); x = sample(P, ok, 1.5)[0]; near = ((x > Q[v].min(0) - 8) & (x < Q[v].max(0) + 8)).all(1); X.append(x[near]); I.append(np.full(near.sum(), j))
    H = np.zeros(v.shape, np.float32); W = np.full(v.shape, -1); X, I = np.concatenate(X), np.concatenate(I); q, m = Q[v], N[v]
    d, i = cKDTree(X).query(q, k=32, distance_upper_bound=np.hypot(NEAR, LAT), workers=2); f = np.isfinite(d); i = np.where(f, i, 0); e = X[i] - q[:, None]; h = (e * m[:, None]).sum(-1); side = np.sqrt(np.maximum((e ** 2).sum(-1) - h * h, 0))
    f &= (np.abs(h) <= NEAR) & (side <= LAT); J = I[i]; size = np.array([(f & (J == j)).any(1).sum() for j in range(len(ps))])       # where two patches lie on one sheet, the one with more of the place is shown
    first = np.where(f, size[J] * 100. - d.clip(0, 99), -1e9).argmax(1); a = np.arange(len(q)); got = f.any(1); H[v] = np.where(got, h[a, first], 0); W[v] = np.where(got, J[a, first], -1); return H, W, keep


def fibres(V, o, Q, N, H, seen):
    R = Q + H[..., None] * N; q = R[seen]; lo = np.floor(q.min(0)).astype(int) - 4; hi = np.ceil(q.max(0)).astype(int) + 5; C = V.read(*[(int(o[i] + lo[i]), int(o[i] + hi[i])) for i in range(3)])
    S = np.stack([map_coordinates(C, (R + d * N - lo).reshape(-1, 3).T, order=1, output=np.float32, mode='nearest').reshape(seen.shape) for d in (-1.5, -.5, .5, 1.5)]).mean(0); return S


def panels(name, sets, mm, cut_mm, width):
    b = block(name); o, n, um = b['o'], b['n'], SCROLLS[b['scroll']]['um']; V = ct(b['scroll']); _, Q, v, (P0, ok0) = place(b, mm * 1000 / um)
    N = np.cross(np.gradient(Q, axis=0), np.gradient(Q, axis=1)); N /= np.linalg.norm(N, axis=-1, keepdims=True) + 1e-9
    methods = [('published mesh', [('', P0, ok0)])] + [(l, patches(f'{WORK}/out/{name}/{f}/tifxyz')) for l, f in sets]; top, low, share = [], [], []
    c = Q[v][np.argmin(((Q[v] - np.median(Q[v], 0)) ** 2).sum(1))]; z = int(c[0]); m = round(cut_mm * 1000 / um); y0, x0 = (int(np.clip(k - m // 2, 0, n - m)) for k in c[1:]); I = grey(V.read((o[0] + z, o[0] + z + 1), (o[1] + y0, o[1] + y0 + m), (o[2] + x0, o[2] + x0 + m))[0], top=140); k = width / m; lims = None
    R = []
    for l, ps in methods:
        H, W, keep = on_place(ps, Q, N, v, um) if l != 'published mesh' else (np.zeros(v.shape, np.float32), np.where(v, 0, -1), [0]); R.append((l, ps, H, W, keep))
    for l, ps, H, W, keep in R:
        seen = W >= 0; share.append(seen.sum() / v.sum()); S = fibres(V, o, Q, N, H, seen) if seen.any() else np.zeros(v.shape); lims = np.percentile(S[seen], [1, 99.5]) if lims is None else lims; G = np.where(seen, np.clip((S - lims[0]) / (lims[1] - lims[0]), 0, 1) * 235 + 12, 0).astype(np.uint8); G = np.stack([G] * 3, -1)
        edge = np.zeros(v.shape, bool)
        for ax in (0, 1):
            u, w = np.moveaxis(W, ax, 0)[:-1], np.moveaxis(W, ax, 0)[1:]; np.moveaxis(edge, ax, 0)[:-1] |= (u != w) & (u >= 0) & (w >= 0)
        G[edge] = (255, 210, 0); s = width / max(v.shape); im = Image.new('RGB', (width, width)); im.paste(Image.fromarray(G).resize((round(v.shape[1] * s), round(v.shape[0] * s)), 1)); top.append(im)
        im = Image.fromarray(np.stack([I] * 3, -1)).resize((width, width), 2); d = ImageDraw.Draw(im); g = np.random.default_rng(3); main = {j for j in keep if (W == j).sum() > .05 * v.sum()}
        for j in sorted(keep, key=lambda j: j in main):
            t = segments(ps[j][1], ps[j][2], z) - [y0, x0, y0, x0]; col = (255, 255, 255) if j in main else tuple(int(255 * q) for q in colorsys.hsv_to_rgb(.02 + g.random() * .9, .85, 1))
            for ya, xa, yb, xb in t: d.line([((xa + .5) * k, (ya + .5) * k), ((xb + .5) * k, (yb + .5) * k)], fill=col, width=5 if j in main else 3)
        low.append(im)
    print('  share of the place covered:', ', '.join(f'{l} {s:.0%}' for (l, *_), s in zip(R, share)), flush=True); return b, z + o[0], [l for l, *_ in R], share, top, low


if __name__ == '__main__':
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); a.add_argument('out'); a.add_argument('blocks', nargs='+'); a.add_argument('--sets', nargs='+', required=True); a.add_argument('--mm', type=float, default=5); a.add_argument('--cut-mm', type=float, default=2.5); a.add_argument('--width', type=int, default=600); a = a.parse_args(); w, gap, rows = a.width, 12, []
    for name in a.blocks:
        b, z, labels, share, top, low = panels(name, [s.split('=', 1) for s in a.sets], a.mm, a.cut_mm, w); K = len(labels); im = Image.new('RGB', (K * (w + gap) - gap, 2 * w + 170), 'white'); d = ImageDraw.Draw(im)
        for i in range(K):
            x = i * (w + gap); d.text((x, 4), labels[i] if i else f"{b['scroll']}: published", fill='black', font=font(38)); d.text((x, 50), 'the same sheet, fibres' if not i else f'{share[i]:.0%} of the place', fill=(90, 90, 90), font=font(30)); im.paste(top[i], (x, 94)); im.paste(low[i], (x, 94 + w + gap))
        y = 94 + 2 * w + gap + 34
        for x, mm, full in ((0, 1, a.mm), (w + gap, 1, a.cut_mm)): L = w * mm / full; d.line([(x, y), (x + L, y)], fill='black', width=6); d.text((x + L + 14, y - 20), f'{mm} mm, {"fibres" if not x else "cut"}', fill='black', font=font(30))
        rows.append(np.asarray(im))
    Image.fromarray(np.vstack(rows)).save(a.out, quality=88)
