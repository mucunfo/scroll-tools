#!/usr/bin/env python3
"""Does the repaired mesh read better?  Ink maps of the same pages on several meshes of one fit, against published ink labels.

    python bench/reading.py pages --data DATA                                                             -> bench/reading_pages.json
    python bench/reading.py read  --data DATA --band PHercParis4:15744 --out OUT fit=DIR snap=DIR restack=DIR  -> OUT/PHercParis4_15744.npz
    python bench/reading.py table --out OUT                                                               -> the tables of bench/INK.md
    python bench/reading.py figure --out OUT --band PHercParis4:17280 --png docs/reading.jpg              -> the page of median gain, in the band and among all

What is measured and why is in bench/INK.md, written before the first ink map was made.  The first mesh of `read` has to be the untouched fit.
Uses the renderer and the ink networks of ../ink (pip install -r ../ink/requirements.txt) and the fit reader of restacklib."""
import argparse, glob, json, os, shutil, sys
import numpy as np
from scipy import ndimage as ni, sparse as sp
from scipy.sparse.csgraph import breadth_first_order
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [os.path.dirname(HERE), f'{HERE}/../../ink', f'{HERE}/../../ink/eval']
from restacklib import fit as F, native as N

S3 = 'https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/'
P4 = '20231012184424 20231007101619 20231210121321 20230702185753 20231016151002 20230929220926 20231106155351 20231031143852'.split()      # by supervised area
SCROLLS = {
    'PHercParis4': dict(um=9.6, level=2, ct='volumes/20260411134726-2.400um-0.2m-78keV-masked.zarr', hand=None, skip=(11000, 12500), segments=[(s, f'{s}/mesh/{s}-on-20260411134726-2.4um.tifxyz/', f'{s}/ink-labels/2.4um-volume-20260411134726/20260918/') for s in P4]),
    'PHerc0841': dict(um=9.366, level=0, ct='volumes/20250821151531-9.366um-1.2m-113keV-masked.zarr', hand=-1, skip=None, segments=[(s[:14], f'{s}/mesh/{s[:14]}-on-20250821151531-9.366um.tifxyz/', f'{s}/ink-labels/2.403um-volume-20260319124803/20260918/') for s in ('20260220213127-w00', '20260221022814-auto_grown_20260220174252405', '20260220214732-auto_grown_20260220144552896')]),
    'PHerc0814': dict(um=9.362, level=0, ct='volumes/20250804134230-9.362um-1.2m-113keV-masked.zarr', hand=-1, skip=None, segments=[('20260226000000', '20260226000000-46527_2um_try2/mesh/20260226000000-on-20250804134230-9.362um.tifxyz/', '20260226000000-46527_2um_try2/ink-labels/2.399um-volume-20260309142202/20260918/')]),
}
BAND, EDGE, WIDTH = 384, 32, 1536            # slices of a band; slices at both its ends that are not scored; voxels along the winding that make a page
LEAST_BAND, LEAST_PAGE = 2., .1              # cm2 of labelled papyrus
MODELS = 'argus-v3', 'rectina-m6'
CELL, BLOCK = 128, 64                        # voxels: a cell that is legible or not; a block that is drawn again for the interval of a page
FAR = 48.                                    # voxels: a mesh further away than this has nothing to show for a labelled point


# ---------------------------------------------------------------- labels and pages
def segment(scroll, seg, data):
    """mesh of the human segment in voxels of the fit, and its labelled points: p (x y z), ink, y x (grid coordinates), spacing (voxels)"""
    import labels, sheet as sheets
    from vol import Store
    c = SCROLLS[scroll]; name, mesh, lab = seg; base = f'{S3}{scroll}/segments/'; keep = f'{data}/{scroll}_{name}'; os.makedirs(data, exist_ok=True)
    if not os.path.isfile(keep + '.tifxyz/meta.json'):
        g = sheets.load(base + mesh); z = g.points[..., 2]; f = 2 ** c['level']
        if c['skip']: g.valid &= ~((z >= c['skip'][0] * f - 200) & (z < c['skip'][1] * f + 200))      # held-out slices leave here, before anything is computed
        sheets.save(keep + '.tifxyz', g.scaled(1 / f), name)
    g = sheets.load(keep + '.tifxyz')
    if not os.path.isfile(keep + '.npz'):
        for n in ('inklabels', 'supervision'):      # one file each; from disk it can be read in strips (unpacked whole they are 4 GB)
            for part in ('zarr.json', 'c/0/0'): t = f'{keep}.tmp/{n}.zarr/0/{part}'; os.makedirs(os.path.dirname(t), exist_ok=True); open(t, 'wb').write(Store(f'{base}{lab}{n}.zarr')(f'0/{part}'))
        H, W = json.load(open(f'{keep}.tmp/inklabels.zarr/0/zarr.json'))['shape']; st = H / g.valid.shape[0]; e = max(1, round(2 * st / g.step))      # one point every 2 voxels
        ink, seen = (np.concatenate([labels.read_mask(f'{keep}.tmp/{n}.zarr', a, min(a + e * 512, H), 0, W)[::e, ::e] for a in range(0, H, e * 512)]) for n in ('inklabels', 'supervision')); shutil.rmtree(keep + '.tmp')
        r, k = np.nonzero(seen); y, x = (r * e + .5) / st, (k * e + .5) / st; p, ok = labels.interpolate(g, y, x); np.savez_compressed(keep + '.part.npz', p=p[ok], ink=ink[r[ok], k[ok]], y=y[ok].astype(np.float32), x=x[ok].astype(np.float32), spacing=e * g.step / st); os.replace(keep + '.part.npz', keep + '.npz')
    return g, dict(np.load(keep + '.npz'))


def follow(g, z0, z1, fit):
    """angle around the axis, in turns, followed along the mesh of a segment -> per grid node: angle, connected piece (-1 = none)"""
    ok = g.valid & (g.points[..., 2] >= z0) & (g.points[..., 2] < z1); q = g.points[ok][:, ::-1].astype(np.float32); a = F.angle(fit, q); id = np.full(ok.shape, -1); id[ok] = np.arange(len(q)); E = np.concatenate([np.stack([u.ravel(), v.ravel()]) for u, v in ((id[:-1], id[1:]), (id[:, :-1], id[:, 1:]))], 1); E = E[:, (E >= 0).all(0)]
    G = sp.coo_matrix((np.ones(E.shape[1]), E), (len(q),) * 2).tocsr(); t, piece, n = np.zeros(len(q)), np.full(len(q), -1), 0
    for r in range(len(q)):
        if piece[r] >= 0: continue
        w, p = breadth_first_order(G, r, directed=False); piece[w] = n; n += 1; t[r] = a[r]
        for z in w[1:]: s = a[z] - a[p[z]]; t[z] = t[p[z]] + s - np.rint(s)
    T, Q = np.zeros(ok.shape), np.full(ok.shape, -1); T[ok], Q[ok] = t, piece; return T, Q


def page_points(scroll, z0, data, axis):
    """every page of a band -> {name: dict(x (z y x), ink, turn (whole turns along the segment), cell, block, seg, along (first voxel), cm2)}"""
    fit = dict(axis=axis, hand=1. if SCROLLS[scroll]['hand'] is None else SCROLLS[scroll]['hand']); um = SCROLLS[scroll]['um']; out, taken = {}, []
    for seg in SCROLLS[scroll]['segments']:
        g, d = segment(scroll, seg, data); k = (d['p'][:, 2] >= z0 + EDGE) & (d['p'][:, 2] < z0 + BAND - EDGE); p, ink, y, x = (d[n][k] for n in ('p', 'ink', 'y', 'x'))
        if len(p) < 100: continue
        if taken: far = ~np.isfinite(cKDTree(np.concatenate(taken)[::4]).query(p, distance_upper_bound=8.)[0]); p, ink, y, x = p[far], ink[far], y[far], x[far]      # papyrus that a larger segment has labelled already
        if len(p) < 100: continue
        taken.append(p); T, Q = follow(g, z0, z0 + BAND, fit); i, j = (np.clip(np.rint(v).astype(int), 0, n - 1) for v, n in zip((y, x), Q.shape)); piece = Q[i, j]; q = p[:, ::-1].astype(np.float32); turn = np.rint(T[i, j] - F.angle(fit, q)).astype(int)
        u, v = (y, x) if abs(np.corrcoef(p[:, 2], x)[0, 1]) > abs(np.corrcoef(p[:, 2], y)[0, 1]) else (x, y); u, v = u * g.step, v * g.step; at = np.floor(u / WIDTH).astype(int)      # u runs along the winding
        for n, t in sorted({(a, b) for a, b in zip(piece, at) if a >= 0}):
            s = (piece == n) & (at == t); cm2 = float(s.sum() * (d['spacing'] * um * 1e-4) ** 2); share = ink[s].mean() if s.any() else 0
            if cm2 < LEAST_PAGE or not .05 <= share <= .95: continue
            grid = lambda size: np.unique(np.floor(np.c_[u[s], v[s]] / size).astype(int), axis=0, return_inverse=True)[1].reshape(-1)
            out[f'{scroll}_{z0}_{seg[0]}_{t}' + (f'_{n}' if (piece[at == t] != n).any() else '')] = dict(x=q[s], ink=ink[s], turn=turn[s], cell=grid(CELL), block=grid(BLOCK), seg=seg, along=int(t * WIDTH), cm2=cm2, box=[(v[s].min(), v[s].max()) for v in (y, x)])
    return out


def load_axis(scroll, data, fit=None):
    if SCROLLS[scroll]['hand'] is None: return F.Axis.load(f'{data}/{scroll}_umbilicus.json')
    return F.Frame(fit, None, SCROLLS[scroll]['hand']).axis


def draw(data, seed=20261225):
    """the bands: PHercParis4 one below and three above the held-out slab, drawn among those with enough labels; the other scrolls the one band with most labels"""
    out = []
    for scroll, c in SCROLLS.items():
        z = [(d['p'][:, 2], (float(d['spacing']) * c['um'] * 1e-4) ** 2) for d in (segment(scroll, s, data)[1] for s in c['segments'])]; area = lambda a: sum(((v >= a) & (v < a + BAND)).sum() * k for v, k in z)
        if scroll == 'PHercParis4':
            grid = [a for a in range(0, 18432, BAND) if area(a) >= LEAST_BAND and not (a < 12600 and a + BAND > 10900) and not (a < 8448 and a + BAND > 8064)]; g = np.random.default_rng(seed); low, high = [a for a in grid if a < 11000], [a for a in grid if a > 11000]; print(scroll, 'bands to draw from', low, high); out += [(scroll, int(a)) for a in sorted([*g.choice(low, 1, replace=False), *g.choice(high, 3, replace=False)])]
        else: grid = [a for a in range(0, 18432, 128)]; out.append((scroll, max(grid, key=area)))
    return out


def pages(o):
    rows = []; bands = [(*b, 1) for b in draw(o.data)] + [(b.split(':')[0], int(b.split(':')[1]), 2) for b in o.second]
    for scroll, z0, turn in bands:
        P = page_points(scroll, z0, o.data, load_axis(scroll, o.data, dict(f.split('=', 1) for f in o.mesh).get(scroll)))
        for n, p in P.items(): rows.append(dict(page=n, round=turn, scroll=scroll, slices=[z0, z0 + BAND], segment=p['seg'][0], along=[p['along'], p['along'] + WIDTH], points=len(p['x']), cm2=round(p['cm2'], 3), ink=round(float(p['ink'].mean()), 3), centre=[int(v) for v in np.median(p['x'], 0)[::-1]]))
        print(scroll, z0, len(P), 'pages', round(sum(p['cm2'] for p in P.values()), 2), 'cm2', flush=True)
    with open(o.pages, 'w') as f: f.write('[\n' + ',\n'.join(' ' + json.dumps(r) for r in rows) + '\n]\n')


# ---------------------------------------------------------------- reading
def resample(A, ry, rx): return ni.map_coordinates(A.astype(np.float32), np.meshgrid(ry, rx, indexing='ij'), order=1).astype(np.float32)


def parts(fit, target, r, spacing, step=10.):
    """the pieces of the mesh that carry the page: [(Sheet with square cells, turn number of every node)].  spacing: voxels between nodes down and along, measured on the fit"""
    import sheet as sheets
    m = 96 / (2 * np.pi * r); lo, hi = target.min() - m, target.max() + m; out = []
    for g in fit['grids']:
        k = g['ok'] & (g['psi'] >= lo) & (g['psi'] <= hi)
        if k.sum() < 9: continue
        a, b = np.flatnonzero(k.any(1)), np.flatnonzero(k.any(0)); s = slice(a[0], a[-1] + 1), slice(b[0], b[-1] + 1); P, k, psi = g['P'][s], k[s], g['psi'][s]
        if min(k.shape) < 2: continue
        sy, sx = (v / round(spacing[2] / g['step']) for v in spacing[:2]); ry, rx = np.arange(0, k.shape[0] - 1 + 1e-6, step / sy), np.arange(0, k.shape[1] - 1 + 1e-6, step / sx)
        if min(len(ry), len(rx)) < 2: continue
        Q = np.stack([resample(np.where(k, P[..., i], 0), ry, rx) for i in range(3)], -1); ok = resample(k, ry, rx) > .999; out.append((sheets.Sheet(np.where(ok[..., None], Q, -1), ok, step), resample(np.where(k, psi, 0), ry, rx)))
    return out


def facing(sheet, psi, axis):
    """turned so that its front looks at the axis: the side that carries the writing"""
    n = sheet.normals(); c = axis(sheet.points[..., 2]); s = ((c - sheet.points[..., :2]) * n[..., :2]).sum(-1)[sheet.valid & (np.abs(n).sum(-1) > 0)]
    return (sheet, psi, False) if np.median(s) > 0 else (sheet.turned_over(), psi[:, ::-1].copy(), True)


def read_page(P, axis, volume, nets, x, target):
    """ink at labelled points x (z y x) of the page made of parts P -> value [models, n] uint8, found [n], distance [n], pictures"""
    import sheet as sheets
    from figure import fibres
    from models import read_ink
    best = np.full(len(x), np.inf); off = np.full(len(x), np.nan, np.float32); val = np.zeros((len(nets), len(x)), np.uint8); shots = []; at = np.c_[x, target * 400.]
    for sheet, psi in P:
        sheet, psi, _ = facing(sheet, psi, axis); stack, mask = sheets.render(sheet, volume, 8)
        if not mask.any(): continue
        maps = [np.round(read_ink([net], stack, mask, 8, .5) * 255).astype(np.uint8) for net in nets]; r, c = np.nonzero(mask[::2, ::2]); r, c = 2 * r, 2 * c; y, u = (r + .5) / sheet.step, (c + .5) / sheet.step
        lift = lambda A: ni.map_coordinates(A, [y, u], order=1); Q = np.stack([lift(sheet.points[..., i]) for i in (2, 1, 0)], -1); m = sheet.normals(); m = np.stack([lift(m[..., i]) for i in (2, 1, 0)], -1); m /= np.maximum(np.linalg.norm(m, axis=1, keepdims=True), 1e-6)
        d, j = cKDTree(np.c_[Q, lift(psi) * 400.]).query(at, distance_upper_bound=FAR + 8, workers=2); f = np.isfinite(d); j = np.where(f, j, 0); v = x - Q[j]; h = (v * m[j]).sum(1); lateral = np.sqrt(np.maximum((v ** 2).sum(1) - h ** 2, 0)); f &= (np.abs(h) <= FAR) & (lateral <= 4) & (d < best)
        best[f] = d[f]; off[f] = h[f]; val[:, f] = [q[r[j[f]], c[j[f]]] for q in maps]; shots.append(dict(ink=np.stack(maps), fibres=np.clip(fibres(stack, 8), 0, 255).astype(np.uint8), mask=mask, rc=np.stack([r[j], c[j]]).astype(np.int32), here=f))
    return val, np.isfinite(best), off, shots


def main_turn(M, x, base):
    """the turn that passes nearest to most points of the page: the rule of bench/score.py"""
    k = N.phase(*M, x, base, radius=FAR)[2]; q = k >= 0
    if not q.any(): return None, 0.
    v, n = np.unique(np.rint(M[2][k[q]] - base[q]).astype(int), return_counts=True); return int(v[n.argmax()]), float(n.max() / len(x))


def read(o):
    """one mesh in memory at a time; every page of every mesh is kept in a file of its own, so a run that was stopped goes on where it was"""
    from models import MODELS as KNOWN, model_file
    from net import Net
    from vol import Volume
    import sheet as sheets
    scroll, z0 = o.band.split(':'); z0 = int(z0); c = SCROLLS[scroll]; meshes = dict(m.split('=', 1) for m in o.mesh); first = next(iter(meshes)); axis = load_axis(scroll, o.data, meshes[first]); hand = c['hand'] or 1; os.makedirs(o.out, exist_ok=True)
    want = [p['page'] for p in json.load(open(o.pages)) if p['scroll'] == scroll and p['slices'][0] == z0]; P = page_points(scroll, z0, o.data, axis); assert sorted(P) == sorted(want), 'the pages are not those of the list'
    volume = Volume(f'{S3}{scroll}/{c["ct"]}', c['level'], hold=[c['skip']] if c['skip'] else [], cache_mb=400); nets = [Net(model_file(m, os.path.expanduser('~/.cache/scroll-ink')), KNOWN[m].tile, 2) for m in o.models]; file = lambda n, m: f'{o.out}/{n}.{m}.npz'

    def keep(n, name, val, hit, off, shots, **more): np.savez_compressed(file(n, name) + '.part.npz', value=val, hit=hit, off=off.astype(np.float16), n=len(shots), **more, **{f'{i}_{k}': v for i, s in enumerate(shots) for k, v in s.items()}); os.replace(file(n, name) + '.part.npz', file(n, name)); print(n, name, len(P[n]['x']), 'points', more.get('turn', ''), f'{volume.store.bytes / 1e6:.0f} MB', flush=True)      # no score here: the tables come when every band has been read
    for name, d in meshes.items():
        todo = [n for n in want if not os.path.isfile(file(n, name))]
        if not todo: continue
        f = F.load(F.Frame(d, F.Axis.load(f'{o.data}/{scroll}_umbilicus.json') if c['hand'] is None else axis, hand), z0, z0 + BAND, margin=0)
        for n in todo:
            x = P[n]['x']; base = (P[n]['turn'] + F.angle(f, x)).astype(np.float32); r = float(np.median(np.hypot(*(x[:, [2, 1]] - axis(x[:, 0])).T))); near = ((f['pos'] > x.min(0) - 80) & (f['pos'] < x.max(0) + 80)).all(1); M = f['pos'][near], f['nor'][near], f['psi'][near]; main, share = main_turn(M, x, base); main = main if main is None else main + o.shift
            if main is None: keep(n, name, np.zeros((len(nets), len(x)), np.uint8), np.zeros(len(x), bool), np.full(len(x), np.nan), [], on3=np.zeros(len(x), bool), share=0., radius=r, spacing=(0, 0, 0)); continue
            target = (main + base).astype(np.float32); s, lat, _ = N.locate(*M, x, target, rmax=FAR)
            if name == first: E = [[np.median(np.linalg.norm(np.diff(g['P'], axis=a), axis=-1)[k]) for a, k in ((0, g['ok'][1:] & g['ok'][:-1]), (1, g['ok'][:, 1:] & g['ok'][:, :-1]))] for g in f['grids'] if (g['ok'] & (np.abs(g['psi'] - np.median(target)) < .5)).sum() > 50]; spacing = (*np.median(E, 0), f['grids'][0]['step'])
            else: spacing = np.load(file(n, first))['spacing']
            keep(n, name, *read_page(parts(f, target, r, spacing), axis, volume, nets, x, target), on3=(np.abs(s) <= 3) & (lat < 14), turn=main, share=share, radius=r, spacing=spacing)
        del f
    for n in want:                      # the published segment, the ceiling
        if os.path.isfile(file(n, 'human')): continue
        p = P[n]; x = p['x']; g, _ = segment(scroll, p['seg'], o.data); k = g.valid & (g.points[..., 2] >= z0) & (g.points[..., 2] < z0 + BAND); e = 96 / g.step; s = tuple(slice(max(0, int(l - e)), int(h + e) + 2) for l, h in p['box']); keep(n, 'human', *read_page([(sheets.Sheet(g.points[s], k[s], g.step), np.zeros(k[s].shape, np.float32))], axis, volume, nets, x, np.zeros(len(x), np.float32)))
    D, info = {}, {n: {} for n in want}
    for n in want:
        D.update({f'{n}/{k}': P[n][k] for k in ('ink', 'cell', 'block')})
        for name in (*meshes, 'human'):
            d = np.load(file(n, name)); D.update({f'{n}/{name}/{k}': d[k] for k in ('value', 'hit', 'on3', 'off') if k in d.files}); info[n][name] = dict(turn=int(d['turn']) if 'turn' in d.files else None)
        info[n]['radius'] = round(float(np.load(file(n, first))['radius']))
    np.savez_compressed(f'{o.out}/{scroll}_{z0}.npz', info=json.dumps(dict(meshes=list(meshes), models=list(o.models), pages=info)), **D)


# ---------------------------------------------------------------- tables
def curve(yes, no):
    """AUC from histograms of the values under ink and beside it; last axis = value"""
    yes, no = yes.astype(float), no.astype(float); below = np.cumsum(no, -1) - no / 2; return (yes * below).sum(-1) / np.maximum(yes.sum(-1) * no.sum(-1), 1e-9)


def histograms(v, ink, group):
    n = group.max() + 1; return [np.bincount(group[k] * 256 + v[k], minlength=n * 256).reshape(n, 256) for k in (ink, ~ink)]


def legible(v, ink, cell, least=.8):
    """share of the cells, among those with ink and bare papyrus enough to tell, where the map separates the two"""
    y, n = histograms(v, ink, cell); a, b = y.sum(1), n.sum(1); k = (a + b >= 500) & (a >= .1 * (a + b)) & (b >= .1 * (a + b)); return int((curve(y[k], n[k]) >= least).sum()), int(k.sum())


def interval(v, w, ink, block, rounds=1000):
    """95% interval of AUC(w) - AUC(v) when the blocks of a page are drawn again"""
    g = np.random.default_rng(0); n = block.max() + 1; k = np.stack([np.bincount(g.integers(n, size=n), minlength=n) for _ in range(rounds)]); a, b = (curve(k @ y, k @ m) for y, m in (histograms(q, ink, block) for q in (v, w))); return np.percentile(b - a, (2.5, 97.5))


def again(d, group, rounds=10000):
    """95% interval of the mean of d when whole groups are drawn again"""
    g = np.random.default_rng(0); u, i = np.unique(group, return_inverse=True); s, c = np.bincount(i, d), np.bincount(i); k = g.integers(len(u), size=(rounds, len(u))); return np.percentile(s[k].sum(1) / c[k].sum(1), (2.5, 97.5))


def table(o):
    R = []; same = .02
    for f in sorted(glob.glob(f'{o.out}/*_*.npz')):
        if len(os.path.basename(f).split('.')) > 2: continue
        d = np.load(f); I = json.loads(str(d['info']))
        for n, info in I['pages'].items():
            ink = d[f'{n}/ink']; row = dict(page=n, scroll=n.split('_')[0], group='_'.join(n.split('_')[:3]), points=len(ink), radius=info['radius'])
            for m in (*I['meshes'], 'human'):
                V = d[f'{n}/{m}/value']; row[m] = dict(hit=float(d[f'{n}/{m}/hit'].mean()), auc=[float(curve(*[h[0] for h in histograms(v, ink, np.zeros(len(ink), int))])) for v in V], cells=[legible(v, ink, d[f'{n}/cell']) for v in V], **({} if m == 'human' else dict(on3=float(d[f'{n}/{m}/on3'].mean()), turn=info[m]['turn'])))
            for m in ('fit', 'snap'): row[f'ci_{m}'] = interval(d[f'{n}/{m}/value'][0], d[f'{n}/restack/value'][0], ink, d[f'{n}/block']).tolist()
            R.append(row)
    part = {p['page']: p['round'] for p in json.load(open(o.pages))}; R = [r for r in R if o.round in (0, part[r['page']])]
    if not R: raise SystemExit('nothing read yet')
    json.dump(R, open(f'{o.out}/table.json', 'w')); names = [m for m in ('fit', 'snap', 'local', 'restack', 'human') if any(m in r for r in R)]; band = lambda r: '_'.join(r['page'].split('_')[:2])
    print('| band | pages | ' + ' | '.join(f'on its sheet, {m}' for m in names[:-1]) + ' | ' + ' | '.join(f'AUC {m}' for m in names) + ' | ' + ' | '.join(f'legible, {m}' for m in names) + ' |\n|' + '---|' * (3 * len(names) + 1))
    for b in sorted({band(r) for r in R}): S = [r for r in R if band(r) == b]; print(f'| {b} | {len(S)} | ' + ' | '.join([f'{100 * np.mean([r[m]["on3"] for r in S]):.0f}%' for m in names[:-1]] + [f'{np.mean([r[m]["auc"][0] for r in S]):.3f}' for m in names] + [f'{100 * sum(r[m]["cells"][0][0] for r in S) / sum(r[m]["cells"][0][1] for r in S):.0f}%' for m in names]) + ' |')
    for j, model in enumerate(I['models']):
        print(f'\n## {model}\n\n| pages | n | ' + ' | '.join(names) + ' |\n|---|---|' + '---|' * len(names))
        for who, S in [('all', R)] + [(s, [r for r in R if r['scroll'] == s]) for s in SCROLLS] + [('fit on its sheet for 90% or more', [r for r in R if r['fit']['on3'] >= .9]), ('fit on its sheet for less', [r for r in R if r['fit']['on3'] < .9])]:
            if not S: continue
            for what, get, fmt in (('mean AUC', lambda r, m: r[m]['auc'][j], np.mean), ('median AUC', lambda r, m: r[m]['auc'][j], np.median), ('worst page', lambda r, m: r[m]['auc'][j], np.min)): print(f'| {who}, {what} | {len(S)} | ' + ' | '.join(f'{fmt([get(r, m) for r in S if m in r]):.3f}' if any(m in r for r in S) else '' for m in names) + ' |')
            print(f'| {who}, legible cells | {sum(r["fit"]["cells"][j][1] for r in S)} cells | ' + ' | '.join(f'{100 * sum(r[m]["cells"][j][0] for r in S if m in r) / max(sum(r[m]["cells"][j][1] for r in S if m in r), 1):.0f}%' for m in names) + ' |')
            if j == 0: print(f'| {who}, within 3 voxels of the turn | | ' + ' | '.join(f'{100 * np.mean([r[m]["on3"] for r in S if m in r]):.0f}%' if m != 'human' and any(m in r for r in S) else '' for m in names) + ' |')
        for a, b in (('fit', 'restack'), ('snap', 'restack'), ('fit', 'snap'), ('fit', 'local'), ('snap', 'local')):
            for who in ('all', *SCROLLS):
                S = [r for r in R if a in r and b in r and who in ('all', r['scroll'])]
                if len(S) < 2: continue
                x = np.array([r[b]['auc'][j] - r[a]['auc'][j] for r in S]); l, u = again(x, np.arange(len(x))); p, q = again(x, np.array([r['group'] for r in S])); v, w = again(x, np.array([band(r) for r in S])); print(f'{b} - {a}, {who}: mean {x.mean():+.3f} (pages {l:+.3f} to {u:+.3f}; groups {p:+.3f} to {q:+.3f}; bands {v:+.3f} to {w:+.3f}), median {np.median(x):+.3f}, worst {x.min():+.3f}, best {x.max():+.3f}; better {int((x > same).sum())}, worse {int((x < -same).sum())}, same {int((np.abs(x) <= same).sum())}')
    print('\n| page | cm from the axis | on its sheet: fit, snap, restack | AUC fit | snap | restack | human segment | restack - fit | restack - snap |\n|---|---|---|---|---|---|---|---|---|')
    um = lambda r: SCROLLS[r['scroll']]['um'] * 1e-4
    for r in sorted(R, key=lambda r: (r['scroll'], r['page'])): print(f'| {r["page"]} | {r["radius"] * um(r):.1f} | ' + ', '.join(f'{100 * r[m]["on3"]:.0f}%' for m in ('fit', 'snap', 'restack')) + ' | ' + ' | '.join(f'{r[m]["auc"][0]:.3f}' for m in ('fit', 'snap', 'restack', 'human')) + ''.join(f' | {r["restack"]["auc"][0] - r[m]["auc"][0]:+.3f} ({r["ci_" + m][0]:+.2f} to {r["ci_" + m][1]:+.2f})' for m in ('fit', 'snap')) + ' |')


# ---------------------------------------------------------------- picture
def shot(o, page, mesh, ink):
    """the part of the page with most labelled points -> fibres, ink map (first model), label in the frame of the page, corner points of the labelled area"""
    d = np.load(f'{o.out}/{page}.{mesh}.npz'); i = max(range(int(d['n'])), key=lambda i: d[f'{i}_here'].sum()); h = d[f'{i}_here']; r, c = d[f'{i}_rc'][:, h]; m = d[f'{i}_mask']; L = np.zeros(m.shape, bool); L[r[ink[h]], c[ink[h]]] = True; S = np.zeros(m.shape, bool); S[r, c] = True; close = lambda a: ni.binary_closing(np.pad(a, 8), np.ones((3, 3)), 4)[8:-8, 8:-8]
    return d[f'{i}_fibres'] * m, d[f'{i}_ink'][0] * m, close(L), close(S)


def figure(o):
    """top: the page of median gain in the band of --band, fibres and ink on every mesh; under it the ink of the page of median gain among all pages.  Median = the lower of the two middle pages when their number is even"""
    from PIL import Image, ImageDraw, ImageFont
    R = json.load(open(f'{o.out}/table.json')); gain = lambda r: r['restack']['auc'][0] - r['fit']['auc'][0]; middle = lambda S: sorted(S, key=gain)[(len(S) - 1) // 2]; band = '_'.join(o.band.split(':')) + '_'; B = [r for r in R if r['page'].startswith(band)]; font = lambda z: ImageFont.load_default(z); names = dict(fit='spiral fit', snap='point-by-point snap', restack='restack', human='traced by people')

    def cuts(row):
        n = row['page']; ink = np.load(f'{o.out}/{"_".join(n.split("_")[:2])}.npz')[f'{n}/ink']; S = {m: shot(o, n, m, ink) for m in names}; box = {}
        for m, (_, _, _, seen) in S.items(): a, b = np.flatnonzero(seen.any(1)), np.flatnonzero(seen.any(0)); box[m] = a[0] - 24, a[-1] + 24, b[0] - 24, b[-1] + 24
        H, W = max(b[1] - b[0] for b in box.values()), max(b[3] - b[2] for b in box.values()); v0, v1 = np.percentile(S['restack'][0][S['restack'][0] > 0], [1, 99.5]); out = {}
        for m, (fib, im, lab, seen) in S.items():
            a, _, c, _ = box[m]; cut = lambda A: np.pad(A, ((max(0, -a), H + 60), (max(0, -c), W + 60)))[max(a, 0):max(a, 0) + H, max(c, 0):max(c, 0) + W]; F0, I0 = (np.clip((cut(q).astype(float) - l) / (h - l), 0, 1) * 255 for q, l, h in ((fib, v0, v1), (im, 40, 245))); L = cut(lab); F1, I1 = (np.repeat(q[..., None], 3, 2).astype(np.uint8) for q in (F0, I0)); I1[ni.binary_dilation(L, iterations=2) & ~L] = (255, 140, 0); out[m] = F1, I1
        return out, H, W
    one, H, W = cuts(middle(B)); two, H2, W2 = cuts(middle(R)); g, w = 14, 440; k = w / W; h = round(H * k); k2 = min(w / W2, 230 / H2); h2 = round(H2 * k2); um = SCROLLS[o.band.split(':')[0]]['um']; on = 100 * np.mean([q['fit']['on3'] for q in B]); r, q = middle(B), middle(R)
    img = Image.new('RGB', (4 * w + 5 * g, 116 + 2 * h + g + 146 + h2 + 40), (255, 255, 255)); D = ImageDraw.Draw(img); black, grey = (0, 0, 0), (80, 80, 80); paste = lambda A, x, y, w, h: img.paste(Image.fromarray(A).resize((w, h), Image.LANCZOS), (x, y))
    D.text((g, 6), 'Where the fit had left its sheet, the repair brings the letters back', font=font(30), fill=black); D.text((g, 46), f'{r["scroll"]}, band at slice {o.band.split(":")[1]}, where the fit holds {on:.0f}% of the labelled papyrus. The page of median gain of the {len(B)} in this band, not the best one. Top: fibres. Bottom: ink map, published label as an orange line.', font=font(17), fill=grey); y = 78
    for i, m in enumerate(names): x = g + i * (w + g); D.text((x, y), f'{names[m]}:  AUC {r[m]["auc"][0]:.2f}', font=font(23), fill=black); paste(one[m][0], x, y + 32, w, h); paste(one[m][1], x, y + 32 + h + g, w, h)
    y += 32 + 2 * h + g + 8; D.rectangle([g, y + 8, g + 2000 / um * k, y + 13], fill=black); D.text((g + 2000 / um * k + 8, y - 1), '2 mm', font=font(17), fill=grey); y += 30; D.text((g, y), 'On the typical page the fit was good enough, and nothing changes', font=font(30), fill=black); G = [gain(v) for v in R]; D.text((g, y + 40), f'{q["scroll"]}, the page of median gain of all {len(R)} pages read; the fit holds {100 * q["fit"]["on3"]:.0f}% of it. Of the {len(R)}, {sum(v > .02 for v in G)} read better after restack, {sum(v < -.02 for v in G)} worse, {sum(abs(v) <= .02 for v in G)} the same (AUC within 0.02).', font=font(17), fill=grey); y += 68
    for i, m in enumerate(names): x = g + i * (w + g); D.text((x, y), f'AUC {q[m]["auc"][0]:.2f}', font=font(20), fill=black); paste(two[m][1], x, y + 28, round(W2 * k2), h2)
    D.text((g, y + h2 + 34), 'Ink: Argus V3, which was trained on this scroll: compare the meshes, not the level. Scan and labels: Vesuvius Challenge, CC BY-NC 4.0', font=font(16), fill=grey); img.save(o.png, quality=88); print(r['page'], q['page'], o.png, img.size)


if __name__ == '__main__':
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); a.add_argument('what', choices=('pages', 'read', 'table', 'figure')); a.add_argument('mesh', nargs='*', help='NAME=FOLDER; for `pages` SCROLL=FOLDER, the fits whose axis has to be found'); a.add_argument('--data', default='data/reading', help='labels, segment meshes and <scroll>_umbilicus.json'); a.add_argument('--out', default='out/reading'); a.add_argument('--band', help='SCROLL:Z0'); a.add_argument('--pages', default=f'{HERE}/reading_pages.json'); a.add_argument('--models', nargs='+', default=MODELS)
    a.add_argument('--shift', type=int, default=0, help='read: turns further out than the turn of the page, for a check; use another --out'); a.add_argument('--round', type=int, default=0, choices=(0, 1, 2), help='table: pages of this round only; 0 = all'); a.add_argument('--second', nargs='*', default=('PHercParis4:7680', 'PHercParis4:10368'), help='pages: bands of the second round, see INK.md'); a.add_argument('--png', default='reading.jpg')
    o = a.parse_args(); dict(pages=pages, read=read, table=table, figure=figure)[o.what](o)
