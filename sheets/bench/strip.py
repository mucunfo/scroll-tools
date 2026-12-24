"""Score the sheets of a box of any size, up to a whole scroll, against the published meshes.

usage: strip.py SCROLL FOLDER [--z A:B] [--y A:B] [--x A:B] [--drop 40-45] [--name NAME] [--list 10]

FOLDER is OUT/sheets of ../sheets.py (its index.json says in which voxels the sheets are), or any folder with one tifxyz per sheet in voxels of the scroll's m7
prediction. SCROLL is a name of references.json; --z, --y and --x are in voxels of the prediction, and only what lies inside is judged.

The blocks of 1 cm give every layer a number (reference.py). In a box that holds the axis one sheet passes many layers, so numbers do not work. Here every point of
the reference has a turning angle around the published axis that runs on over the whole mesh and from wrap to wrap, and every sheet has its own on its own grid. While a
sheet stays on one winding, the difference between the two does not change; a slip to the neighbour changes it by a whole turn.

  main winding  the whole number of turns that most of the judged area of a sheet agrees on
  purity        share of the judged area of all sheets on the main winding of their sheet
  mixed         another winding holds 5 % or more of the judged area of the sheet, and 0.002 cm2 or more
  judged        a sheet with 0.02 cm2 or more on the reference (same distances as score.py: 4 voxels along the normal, 4 across, normals within 60 degrees)
  off           share of the area farther than 4 voxels from its main winding, wherever that winding has reference within 12.6 voxels
  trusted       reference with no other winding within 8 voxels and no contradiction within 16 (PROTOCOL.md, section 4)

Wraps of PHerc0139 carry numbers, which tie all meshes together. In the other scrolls two meshes are tied where they lie on each other; meshes with no tie are judged
each for itself, so a sheet that moves from one to the other is not held at fault. In a fragment (sheets.py found the core outside the scan) there are
no turns: meshes that lie on each other are one layer, every other mesh is another layer, and the layer takes the place of the winding.
"""
import argparse, sys, zlib
from common import *
from reference import CROWD, LAT, MIN_COMP_CM2, cached, meshes, umbilicus, unroll
from score import FLOOR, JUDGED, NEAR, SHARE, STEP
from scipy import ndimage as ni
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import breadth_first_order, connected_components
from scipy.spatial import cKDTree

AREAS = (0.1, 1., 4.)
PUBLISHED_AXIS = 'PHerc0139', 'PHercParis4'
GRID = 6.                           # voxels between reference points: a strip holds hundreds of cm2


def angle(P, q): return np.degrees(np.arctan2(P[..., 1] - np.interp(P[..., 0], q[:, 0], q[:, 1]), P[..., 2] - np.interp(P[..., 0], q[:, 0], q[:, 2])))


def flood(P, ok, q):
    """turning angle of every vertex of a sheet, carried from vertex to vertex over the grid; parts that do not touch are tied to the nearest vertex already done"""
    t = angle(P[ok], q); n = len(t); idx = np.full(ok.shape, -1); idx[ok] = np.arange(n); E = []
    for a, b in ((idx[:, 1:], idx[:, :-1]), (idx[1:], idx[:-1])): m = (a >= 0) & (b >= 0); E.append(np.stack([a[m], b[m]]))
    E = np.concatenate(E, 1); G = coo_matrix((np.ones(E.shape[1]), E), (n, n)).tocsr(); k, lab = connected_components(G, directed=False); order = np.argsort(-np.bincount(lab), kind='stable'); f = np.zeros(n); par = np.arange(n)
    for l in order: o, p = breadth_first_order(G, int(np.argmax(lab == l)), directed=False); par[o[1:]] = p[o[1:]]
    f = (t - t[par] + 180) % 360 - 180; f[par == np.arange(n)] = t[par == np.arange(n)]; root = par == np.arange(n); f0 = np.where(root, 0, f); p = par.copy()
    while (p != p[p]).any(): f0 = f0 + f0[p]; p = p[p]                # sums along the way to the root, doubling the stride
    f0 = np.where(root, 0, f0); f = f0 + t[p]; rc = np.argwhere(ok); done = lab == order[0]
    for l in order[1:]: i = lab == l; d, j = cKDTree(rc[done]).query(rc[i]); w = np.argsort(d, kind='stable')[:20]; f[i] -= 360 * np.round(np.median(f[i][w] - f[done][j[w]]) / 360); done |= i
    return f


def reference(scroll, box, q, um):
    """points, normals, area, running angle, mesh number, name of every published mesh in the box"""
    X, N, W, F, C, names = [], [], [], [], [], []; prev = None; cm2 = (um * 1e-4) ** 2; tag = '' if scroll in PUBLISHED_AXIS else '_%08x' % zlib.crc32(np.round(q, 1).tobytes())
    for name, w, P, ok in meshes(scroll):
        g, _ = regular(P, ok); A = cached(f'{scroll}/{name}_turn{tag}', lambda: dict(F=unroll(P, g, q)))['F']; k = 0
        if w is not None: lo = np.nanpercentile(A, 1); k = 0 if prev is None else 360 * np.round((prev - lo) / 360); prev = lo + k; k -= 360 * (w - (w >= 50))      # the numbering rule of reference.wraps
        g = g & np.isfinite(A) & (P >= np.float32(box[0]) - 9).all(-1) & (P < np.float32(box[1]) + 9).all(-1)
        if quads(g).sum() < 4: continue
        r, c = np.flatnonzero(g.any(1)), np.flatnonzero(g.any(0)); s = (slice(r[0], r[-1] + 1), slice(c[0], c[-1] + 1)); P, g, A = P[s], g[s], A[s]
        cell = np.arange((P.shape[0] - 1) * (P.shape[1] - 1)).reshape(P.shape[0] - 1, -1); x, n, a, i = sample(P, g, GRID, cell); m = ((x >= box[0]) & (x < box[1])).all(1); x, n, a, i = x[m], n[m], a[m], i[m]
        if a.sum() * cm2 < MIN_COMP_CM2: continue
        f = A[:-1, :-1].ravel()[i]; th = angle(x, q); f = f + (th - f + 180) % 360 - 180; X.append(x.astype(np.float32)); N.append(n); W.append(a.astype(np.float32)); F.append((f + k).astype(np.float32)); C.append(np.full(len(x), len(names), np.int16)); names.append(name)
    return *map(np.concatenate, (X, N, W, F, C)), names


def trust(X, N, F, C, tied, q, flat=False):
    """group of meshes with known relation, running angle made common to the group, and which points can be trusted. flat: no axis in the scan, every group is one layer"""
    T = cKDTree(X); K = C.max() + 1; g = np.random.default_rng(0); turns = lambda i, j: np.round((F[j] - F[i]) / 360).astype(int); group = np.zeros(K, int); bad = np.zeros(len(X), bool)
    if not tied:                                                      # meshes that lie on each other within 3 voxels share the winding: ties, surest first
        sub = np.flatnonzero(g.random(len(X)) < min(1, 1.5e6 / len(X))); d, i = T.query(X[sub], k=12, distance_upper_bound=5., workers=2); f = np.isfinite(d); i = np.where(f, i, 0); v = X[i] - X[sub][:, None]; h = np.abs((v * N[sub][:, None]).sum(-1)); f &= (h < 3) & (C[i] != C[sub][:, None]) & (np.abs((N[i] * N[sub][:, None]).sum(-1)) > .5)
        a, c = np.nonzero(f); a, b = sub[a], i[a, c]; m = C[a] < C[b]; a, b = a[m], b[m]; key = np.stack([C[a], C[b], turns(a, b)], 1); u, n = np.unique(key, axis=0, return_counts=True) if len(key) else (np.zeros((0, 3), int), np.zeros(0, int)); parent = np.arange(K); shift = np.zeros(K, int)

        def root(k):
            s = 0
            while parent[k] != k: s += shift[k]; k = parent[k]
            return k, s
        for (a_, b_, t), c_ in sorted(zip(map(tuple, u), n), key=lambda e: -e[1]):
            if c_ < 20: break
            i = np.flatnonzero(C == a_); i = i[::max(1, len(i) // 20000)]; j = np.flatnonzero(C == b_); d, k = cKDTree(X[j]).query(X[i], distance_upper_bound=20.); f = np.isfinite(d); v = X[j[k[f]]] - X[i[f]]; h = np.abs((v * N[i[f]]).sum(1))
            if np.median(h) >= 3: continue                            # two layers that touch here and there
            (ra, sa), (rb, sb) = root(a_), root(b_)
            if ra != rb: parent[rb] = ra; shift[rb] = sa - sb - t     # F[b] + 360 shift[b] = F[a] + 360 shift[a] where they touch
        for k in range(K): group[k], s = root(k); F[C == k] += 360 * s
        if flat: group = np.unique(group, return_inverse=True)[1]; F = F + 360 * group[C]; layers = group.max() + 1; group[:] = 0
    G = group[C].astype(np.int32); crowd = np.zeros(len(X), bool)
    for c in range(0, len(X), 200000):
        e = np.arange(c, min(c + 200000, len(X))); d, i = T.query(X[e], k=16, distance_upper_bound=CROWD + .9, workers=2); f = np.isfinite(d); i = np.where(f, i, 0); v = X[i] - X[e, None]; h = (v * N[e, None]).sum(-1); lat = np.sqrt(np.maximum((v ** 2).sum(-1) - h * h, 0)); m = f & (lat < LAT) & (G[i] == G[e, None]); o = np.round((F[i] - F[e, None]) / 360) != 0
        crowd[e] = (m & o & (np.abs(h) < CROWD)).any(1) | (f & (lat < LAT) & (G[i] != G[e, None]) & (np.abs(h) >= 3) & (np.abs(h) < CROWD)).any(1); bad[e] = (m & ~o & (np.abs(h) > 5)).any(1) | (m & o & (np.abs(h) < 3)).any(1)
    out = np.sign(N[:, 1] * (X[:, 1] - np.interp(X[:, 0], q[:, 0], q[:, 1])) + N[:, 2] * (X[:, 2] - np.interp(X[:, 0], q[:, 0], q[:, 2]))); sub = np.flatnonzero(g.random(len(X)) < .25); H = np.arange(6., 31., 3.); step = np.zeros((2, len(sub)), int); again = np.zeros(len(sub), bool)
    for c in range(0, len(sub), 100000):
        e = sub[c:c + 100000]
        for r, sg in enumerate((1, -1)):
            j = T.query((X[e][None] + H[:, None, None].astype(np.float32) * sg * N[e][None]).reshape(-1, 3), distance_upper_bound=LAT, workers=2)[1].reshape(len(H), -1); hit = j < len(X); j = np.where(hit, j, 0); hit &= G[j] == G[e][None]; t = np.where(hit, np.round((F[j] - F[e][None]) / 360), 0).astype(int)
            again[c:c + len(e)] |= (hit & (t == 0)).any(0); step[r, c:c + len(e)] = t[np.argmax(t != 0, 0), np.arange(len(e))] * sg * out[e]
    sense = np.sign(np.sign(step).sum()) or 1; bad[sub] |= again | (not flat) & (step * sense < 0).any(0)      # going outwards the number must run one way; which way is read from the majority
    far = np.ones(len(X), bool)
    if bad.any():
        B = cKDTree(X[bad])
        for c in range(0, len(X), 1000000): far[c:c + 1000000] = ~np.isfinite(B.query(X[c:c + 1000000], distance_upper_bound=16., workers=2)[0])
    return G, F, far & ~crowd, dict(contradicting=float(bad.mean()), crowded=float(crowd.mean()), groups=int(layers if flat else len(np.unique(G))))


class Cells:
    """numbers of the points in the cells of 48 voxels that a surface passes, and in the cells around them"""

    def __init__(self, X, size=48): self.size = size; k = self.key(np.floor(X / size).astype(np.int64)); self.order = np.argsort(k, kind='stable'); self.k = k[self.order]

    @staticmethod
    def key(c): return (c[:, 0] + 1 << 42) + (c[:, 1] + 1 << 21) + c[:, 2] + 1

    def near(self, x):
        c = np.unique(np.floor(x / self.size).astype(np.int64), axis=0); d = np.stack(np.meshgrid(*[(-1, 0, 1)] * 3, indexing='ij'), -1).reshape(-1, 3); k = np.unique(self.key((c[:, None] + d).reshape(-1, 3))); lo, hi = np.searchsorted(self.k, k), np.searchsorted(self.k, k, 'right'); m = hi > lo
        return np.sort(np.concatenate([self.order[a:b] for a, b in zip(lo[m], hi[m])])) if m.any() else np.zeros(0, int)


def on(Y, M, T, X, N, r=np.hypot(NEAR, LAT), near=NEAR):
    d, i = T.query(Y, distance_upper_bound=r, workers=2); f = np.isfinite(d); i = np.where(f, i, 0); v = Y - X[i]; h = np.abs((v * N[i]).sum(1)); return f & (h <= near) & (np.maximum((v ** 2).sum(1) - h * h, 0) < LAT ** 2) & (np.abs((M * N[i]).sum(1)) > .5), i, h


def main(a):
    um = SCROLLS[a.scroll]['um']; cm2 = (um * 1e-4) ** 2; q = umbilicus(a.scroll) if a.scroll in PUBLISHED_AXIS else None; idx = f'{a.folder.rstrip("/")}/../index.json'; idx = json.load(open(idx)) if os.path.isfile(idx) else {}; k = idx.get('per_prediction_voxel', 1)
    if q is None: q = np.array(idx['axis_zyx'])       # no published axis: the one the program found. It only has to lie inside the innermost turn
    box = np.array([[int(v or d) for v, d in zip((s or ':').split(':'), (0, 1 << 30))] for s in (a.z, a.y, a.x)], float).T; X, N, W, F, C, names = reference(a.scroll, box, q, um); drop = set()
    for s in a.drop.split(','):
        if s: lo, hi = (s.split('-') * 2)[:2]; drop |= set(range(int(lo), int(hi) + 1))
    if drop: wrap = {n: w for n, w, _ in json.load(open(f'{HERE}/references.json'))[a.scroll]}; m = ~np.isin(C, [k for k, n in enumerate(names) if wrap[n] in drop]); X, N, W, F, C = X[m], N[m], W[m], F[m], C[m]; C = np.unique(C, return_inverse=True)[1]
    G, F, good, J = trust(X, N, F, C, SCROLLS[a.scroll]['kind'] == 'wraps', q, idx.get('axis_from') == 'outside the box' and a.scroll not in PUBLISHED_AXIS); T = cKDTree(X); cells = Cells(X); J.update(scroll=a.scroll, box=box.tolist(), reference_cm2=W.sum() * cm2, trusted_cm2=W[good].sum() * cm2, meshes=len(np.unique(C))); rows = []; cover = {'': np.zeros(len(X), bool), '_all': np.zeros(len(X), bool)}; off = []
    print({k: round(v, 3) if isinstance(v, float) else v for k, v in J.items()}, flush=True)
    for name in sorted(os.listdir(a.folder)):
        if not os.path.isfile(f'{a.folder}/{name}/x.tif'): continue
        P, ok = read_tifxyz(f'{a.folder}/{name}'); P = (P + .5) / k - .5; cell = np.arange((P.shape[0] - 1) * (P.shape[1] - 1)).reshape(P.shape[0] - 1, -1); x, n, w, c = sample(P, ok, STEP, cell); m = ((x >= box[0]) & (x < box[1])).all(1); x, n, w, c = x[m], n[m], w[m] * cm2, c[m]; r = dict(name=name, area=float(w.sum()), centre=x.mean(0).round(0).tolist() if len(x) else None); rows.append(r)
        if not len(x): continue
        e, i, h = on(x, n, T, X, N); near = np.isfinite(T.query(x, distance_upper_bound=12.6, workers=2)[0])
        if not e.any() and not near.any(): r['judged'] = r['judged_all'] = 0.; continue
        f = np.full(ok.shape, np.nan); f[ok] = flood(P, ok, q); f = f[:-1, :-1].ravel()[c]; th = angle(x, q); f = f + (th - f + 180) % 360 - 180; cT = cKDTree(x); close = cells.near(x)
        for tag, use in (('', good), ('_all', np.ones(len(X), bool))):
            m = e & use[i]; t = np.round((F[i[m]] - f[m]) / 360).astype(int); u, inv = np.unique(np.stack([G[i[m]], t], 1), axis=0, return_inverse=True); H = np.bincount(inv.ravel(), w[m], len(u)); j = H.sum(); r['judged' + tag] = float(j); best = {}
            if j == 0: continue
            for (g_, k_), v in zip(u, H):
                if v > best.get(g_, (0, 0))[0]: best[g_] = (v, k_)
            main_ = np.array([best[g_][1] == k_ for g_, k_ in u]); r['main' + tag] = float(H[main_].sum() / j); r['mixed' + tag] = bool((H[~main_] >= max(SHARE * j, FLOOR)).any()); r['turns' + tag] = {f'{g_}:{k_ - best[g_][1]:+d}': round(float(v / j), 3) for (g_, k_), v in zip(u, H) if v >= .02 * j}
            wrong = np.where(main_, 0, H)
            if wrong.max() > 0:                                      # where it slips: the two nearest points of the sheet, on its own grid, that lie on different windings
                z = np.flatnonzero(m); rc = np.stack([c // (P.shape[1] - 1), c % (P.shape[1] - 1)], 1).astype(float); b_ = z[inv.ravel() == wrong.argmax()]; a_ = z[main_[inv.ravel()]]; d, t = cKDTree(rc[a_]).query(rc[b_]); w0 = int(d.argmin()); r['wrong_cm2' + tag] = float(wrong.sum())
                r['slip' + tag] = dict(at=((x[b_[w0]] + x[a_[t[w0]]]) / 2).round(0).tolist(), grid_steps=round(float(d[w0]), 1), wrong_at=x[b_[np.abs(x[b_] - np.median(x[b_], 0)).sum(1).argmin()]].round(0).tolist())
            if j < JUDGED: continue
            p = close[use[close] & ~cover[tag][close] & np.isin(G[close], list(best))]
            if len(p):                                               # reference points that have this sheet on them, on its main winding
                d, t = cT.query(X[p], k=12, distance_upper_bound=np.hypot(NEAR, 5.), workers=2); fd = np.isfinite(d); t = np.where(fd, t, 0); v = X[p][:, None] - x[t]; hh = np.abs((v * N[p][:, None]).sum(-1)); mk = np.array([best[g_][1] for g_ in G[p]]); cover[tag][p] = (fd & (hh <= NEAR) & (np.round((F[p][:, None] - f[t]) / 360) == mk[:, None])).any(1)
            if tag == '':
                d, t = T.query(x, k=8, distance_upper_bound=12.6, workers=2); fd = np.isfinite(d); t = np.where(fd, t, 0); v = x[:, None] - X[t]; hh = np.abs((v * N[t]).sum(-1)); lat = np.maximum((v ** 2).sum(-1) - hh * hh, 0) < LAT ** 2; mk = np.array([best.get(g_, (0, 1 << 20))[1] for g_ in range(G.max() + 1)])
                s = fd & lat & use[t] & (np.round((F[t] - f[:, None]) / 360) == mk[G[t]]) & (np.abs((n[:, None] * N[t]).sum(-1)) > .5); hh = np.where(s, hh, 99).min(1); s = s.any(1); r['off_judgeable'] = float(w[s].sum()); r['off'] = float(w[s][hh[s] > NEAR].sum())
    J['coverage'] = float(W[cover[''] & good].sum() / W[good].sum()); J['coverage_all'] = float(W[cover['_all']].sum() / W.sum()); J['sheets'] = rows; o = [r['off_judgeable'] for r in rows if 'off' in r]; J['off'] = sum(r['off'] for r in rows if 'off' in r) / sum(o) if o else None
    print(f"trusted reference {J['trusted_cm2']:.1f} of {J['reference_cm2']:.1f} cm2; on a sheet, on its main winding: {100 * J['coverage']:.0f} % of it ({100 * J['coverage_all']:.0f} % of all)" + (f"; off {100 * J['off']:.0f} %" if o else ''))
    for mn in AREAS:
        b = [r for r in rows if r['area'] >= mn]; v = J[f'{mn:g}'] = dict(sheets=len(b), area=sum(r['area'] for r in b))
        for tag in ('', '_all'): j = [r for r in b if r.get('judged' + tag, 0) >= JUDGED]; s = sum(r['judged' + tag] for r in j); v.update({'judged_sheets' + tag: len(j), 'judged_cm2' + tag: s, 'purity' + tag: sum(r['judged' + tag] * r['main' + tag] for r in j) / s if s else None, 'mixed' + tag: sum(r['mixed' + tag] for r in j)})
        pc = lambda p: '-' if p is None else f'{100 * p:.1f} %'; print(f"  sheets of {mn:g} cm2 or more: {v['area']:.1f} cm2 in {v['sheets']} | trusted: judged {v['judged_cm2']:.1f} cm2, purity {pc(v['purity'])}, mixed {v['mixed']} of {v['judged_sheets']} | whole reference: judged {v['judged_cm2_all']:.1f} cm2, purity {pc(v['purity_all'])}, mixed {v['mixed_all']} of {v['judged_sheets_all']}")
    for r in sorted(rows, key=lambda r: -r['area'])[:a.list]: print('   ', r['name'], f"{r['area']:.1f} cm2, judged {r.get('judged', 0):.1f}", f"main {r['main']:.3f}" if 'main' in r else '', r.get('turns', ''))
    import resource; u = resource.getrusage(resource.RUSAGE_SELF); print(f'{u.ru_utime + u.ru_stime:.0f} processor s, peak memory {u.ru_maxrss / 1e6:.1f} GB')
    if a.name: os.makedirs(f'{WORK}/results/strips', exist_ok=True); json.dump(J, open(f'{WORK}/results/strips/{a.name}.json', 'w'), default=float, indent=1)
    return J


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); p.add_argument('scroll'); p.add_argument('folder')
    for k in 'zyx': p.add_argument(f'--{k}')
    p.add_argument('--drop', default='', help='wrap numbers to leave out, such as 40-45'); p.add_argument('--name', help='write WORK/results/strips/NAME.json'); p.add_argument('--list', type=int, default=0, help='print the N largest sheets'); main(p.parse_args())
