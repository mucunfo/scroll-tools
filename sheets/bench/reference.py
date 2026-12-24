"""Reference of one block, built from published meshes only. No method output is ever read here.

usage: reference.py BLOCK...      writes WORK/ref/BLOCK.npz and BLOCK.json      (PROTOCOL.md, sections 3 and 4)

  x, n, w     points about 4 voxels apart on the reference surfaces (block voxels, z y x), unit normals, area of each point (voxel^2)
  s           sheet id inside the block: one id = one physical layer of papyrus
  ok          the reference can be trusted here: no other sheet within 8 voxels, no contradiction nearby
  rel         rel[a, b] = 0 same or not known, 1 the reference shows a and b as two different layers
"""
import glob, sys, warnings
from common import *
from scipy import ndimage as ni
from scipy.spatial import cKDTree

SPACING, NEAR, CROWD, LAT = 4., 4., 8., 4.
MIN_COMP_CM2 = 0.02
P4 = 'PHercParis4/representations/spiral/20260411134726-spiral-dataset-20261019084150/'
FIT = 'PHercParis4/segments/20260926044226-spiral-output-generation-19/mesh/'


def cached(name, make):
    f = f'{WORK}/cache/{name}.npz'
    if not os.path.isfile(f):
        os.makedirs(os.path.dirname(f), exist_ok=True); d = make(); np.savez(f + '.tmp.npz', **d); os.replace(f + '.tmp.npz', f)
    return np.load(f)


# The published axis of PHerc0139 was drawn in its 2.399 um volume. The prediction is on the 9.362 um volume, which is another scan: turned by about 180 degrees in y
# and x and shifted along z, so the ratio of the voxel sizes is not enough. One wrap is published in both volumes; it gives the affine map from one to the other.
AXIS_VIA = {'PHerc0139': dict(axis='20260102150214', z=(18000, 22000), mesh='PHerc0139/segments/20250831000000-w040_2025083102/mesh/20250831000000-on-{}.tifxyz/', a='20260102150214-2.399um', b='20250728140407-9.362um-t2')}


def between_volumes(scroll):
    """4 x 3 matrix M: (z, y, x, 1) in the volume of the axis @ M = (z, y, x) in prediction voxels. Held-out slices are cut from both meshes first"""
    v = AXIS_VIA[scroll]; k = 2 ** SCROLLS[scroll]['lvl']

    def make():
        A, a = read_tifxyz(v['mesh'].format(v['a'])); a &= ~((A[..., 0] >= v['z'][0]) & (A[..., 0] < v['z'][1])); B, b = read_tifxyz(v['mesh'].format(v['b'])); B = (B + .5) / k - .5; b = cut_held_out(scroll, B, b)
        s = round(A.shape[0] / B.shape[0]); A, a = A[::s, ::s], a[::s, ::s]; assert A.shape == B.shape, 'the two meshes are not the same grid'
        m = a & b; X = np.c_[A[m], np.ones(m.sum())].astype(float); M = np.linalg.lstsq(X, B[m].astype(float), rcond=None)[0]; r = np.linalg.norm(X @ M - B[m], axis=1)
        print(f'{scroll}: axis carried over with {m.sum()} points of one wrap, off by {np.median(r):.2f} voxels (median), {r.max():.2f} at most', flush=True); return dict(M=M, r=r[::50])
    return cached(f'{scroll}/between_volumes', make)['M']


def umbilicus(scroll):
    """centre of the scroll by z, in prediction voxels"""
    f = f'{WORK}/cache/umbilicus_{scroll}.json'
    if not os.path.isfile(f):
        os.makedirs(os.path.dirname(f), exist_ok=True)
        if scroll == 'PHercParis4': b = get(P4 + 'umbilicus.json')
        else: b = get(next(k for k in keys(f'{scroll}/representations/umbilicus/') if k.endswith('.json') and AXIS_VIA[scroll]['axis'] in k))
        open(f, 'wb').write(b)
    q = np.array([[p['z'], p['y'], p['x']] for p in json.load(open(f))['control_points']], float)
    if scroll in AXIS_VIA: v = AXIS_VIA[scroll]; q = q[(q[:, 0] < v['z'][0]) | (q[:, 0] >= v['z'][1])]; q = np.c_[q, np.ones(len(q))] @ between_volumes(scroll)
    return q[np.argsort(q[:, 0])]


def keys(prefix):
    import xml.etree.ElementTree as ET
    ns = '{http://s3.amazonaws.com/doc/2006-03-01/}'
    return [e.find(ns + 'Key').text for e in ET.fromstring(get(BUCKET + '?' + urllib.parse.urlencode({'list-type': '2', 'prefix': prefix}))).iter(ns + 'Contents')]


def cut_held_out(scroll, P, ok):
    r = HELD_OUT_Z.get(SCROLLS[scroll]['vol'][:14]); f = 2 ** SCROLLS[scroll]['lvl']
    return ok & ~((P[..., 0] * f >= r[0]) & (P[..., 0] * f < r[1])) if r else ok


def meshes(scroll):
    """[(name, wrap number or None, P zyx in prediction voxels, valid)] of every published mesh listed in references.json"""
    out = []; k = 2 ** SCROLLS[scroll]['lvl']
    for name, wrap, path in json.load(open(f'{HERE}/references.json'))[scroll]:
        def make():
            P, ok = read_tifxyz(path); P = (P + .5) / k - .5; ok = cut_held_out(scroll, P, ok); P[~ok] = -1; return dict(P=P, ok=ok)
        d = cached(f'{scroll}/{name}', make); out.append((name, wrap, d['P'], d['ok']))
    return out


# ---------------------------------------------------------------- sheet ids
def components(P, ok, o, n):
    """pieces of a mesh inside the block. Small holes do not split a piece: it is labelled on the mask closed by two cells"""
    ins = ok & ((P >= np.float32(o)) & (P < np.float32(o) + n)).all(-1)
    if ins.sum() < 9: return None
    lab, k = ni.label(ni.binary_closing(np.pad(ins, 3), np.ones((3, 3)), 2)[3:-3, 3:-3], np.ones((3, 3))); return np.where(ins, lab, 0)


def unroll(P, ok, q):
    """turning angle of every vertex, continuous over the whole mesh (degrees). q = umbilicus"""
    warnings.simplefilter('ignore'); z = np.where(ok, P[..., 0], np.nan)
    turn_axis = 1 if np.nanmedian(np.abs(np.diff(z, axis=1))) <= np.nanmedian(np.abs(np.diff(z, axis=0))) else 0
    if turn_axis == 0: P, ok = P.transpose(1, 0, 2), ok.T
    th = np.degrees(np.arctan2(P[..., 1] - np.interp(P[..., 0], q[:, 0], q[:, 1]), P[..., 2] - np.interp(P[..., 0], q[:, 0], q[:, 2]))); F = np.full(ok.shape, np.nan)
    for r in range(len(P)):
        i = np.flatnonzero(ok[r])
        if len(i) >= 5: F[r, i] = np.degrees(np.unwrap(np.radians(th[r, i])))
    ref = F[np.isfinite(F).sum(1).argmax()].copy()                  # rows agree on the turn: compare each with the column median
    for _ in range(4):
        d = np.nanmedian(ref - F, axis=1); F += 360 * np.round(np.where(np.isfinite(d), d, 0) / 360)[:, None]
        m = np.nanmedian(F, axis=0); g = np.isfinite(m); ref = np.interp(np.arange(len(m)), np.flatnonzero(g), m[g])
    F += 360 * np.round((ref - F) / 360); return F if turn_axis else F.T


def wraps(scroll, o, n):
    """PHerc0139: 37 meshes, one per turn, numbered w023 to w059.

    The number changes where a mesh ends and the next one starts, although the papyrus goes on. The rule below reads that seam from
    the first and last column of the published meshes. The turning angle grows towards the inside, the end of wNNN meets the start of
    w(NNN-1), so  layer = K - turns,  with turns = whole turns of the unrolled angle. w050 is only a 120 degree piece between w051 and
    w049 (it does not add a turn), hence K = NNN up to w049 and NNN-1 from w050 on."""
    q = umbilicus(scroll); c = np.array(o, float) + n / 2; tc = np.degrees(np.arctan2(c[1] - np.interp(c[0], q[:, 0], q[:, 1]), c[2] - np.interp(c[0], q[:, 0], q[:, 2])))
    M = meshes(scroll); prev = None; out = []
    for name, w, P, ok in M:
        g, _ = regular(P, ok); F = cached(f'{scroll}/{name}_turn', lambda: dict(F=unroll(P, g, q)))['F']; lo = np.nanpercentile(F, 1)
        k = 0 if prev is None else 360 * np.round((prev - lo) / 360); prev = lo + k        # the start angle moves slowly from one mesh to the next
        lab = components(P, ok, o, n)
        if lab is None: continue
        th = np.degrees(np.arctan2(P[..., 1] - np.interp(P[..., 0], q[:, 0], q[:, 1]), P[..., 2] - np.interp(P[..., 0], q[:, 0], q[:, 2]))); th = tc + (th - tc + 180) % 360 - 180
        for j in range(1, lab.max() + 1):
            m = (lab == j) & g & np.isfinite(F)
            if m.sum() < 9: continue
            t, cnt = np.unique(np.round((F[m] + k - th[m]) / 360).astype(int), return_counts=True); out.append((f'{name}.{j}', w - (w >= 50) - int(t[cnt.argmax()]), P, m))
    return out


def verified(scroll, o, n):
    """PHercParis4: hand-verified patches (position) with the layer taken from the published spiral fit under them (which layer).

    The fit is one continuous grid, so its pieces inside the block are the layers and no numbering seam exists."""
    def fit():
        import tifffile
        P = np.stack([tifffile.imread(io.BytesIO(get(f'{FIT}intermediate/tifxyz_normalized/{k}.tif')))[::2, ::2] for k in 'zyx'], -1); ok = (P > 0).all(-1); ok = cut_held_out(scroll, P, ok); P[~ok] = -1; return dict(P=P, ok=ok)
    d = cached(f'{scroll}/fit', fit); P, ok = d['P'], d['ok']; o = np.array(o); box = (P >= o - 60).all(-1) & (P < o + n + 60).all(-1) & ok; lab, k = ni.label(box, np.ones((3, 3)))
    X, _, _, L = sample(P, box, 6., lab[:-1, :-1]); T = cKDTree(X); out = []

    def boxes():
        D = ls(P4 + 'verified_patches/')
        def bb(d):
            b = get(d + 'meta.json'); return json.loads(b)['bbox'] if b else [[0] * 3] * 2
        with cf.ThreadPoolExecutor(48) as ex: return dict(name=np.array([d.split('/')[-2] for d in D]), box=np.array(list(ex.map(bb, D)), np.float32)[:, :, ::-1])
    b = cached(f'{scroll}/verified_boxes', boxes); inb = (b['box'][:, 1] > o + 20).all(1) & (b['box'][:, 0] < o + n - 20).all(1); stats = dict(patches=int(inb.sum()), no_layer=0)
    with cf.ThreadPoolExecutor(16) as ex: R = list(ex.map(lambda m: (m, *read_tifxyz(P4 + 'verified_patches/' + m)), b['name'][inb]))
    for name, Q, ok in R:
        ok = cut_held_out(scroll, Q, ok); g, _ = regular(Q, ok); g &= ((Q >= o) & (Q < o + n)).all(-1)
        if quads(g).sum() < 4: continue
        x = sample(Q, g, 8.)[0]; dd, i = T.query(x, distance_upper_bound=8.); hit = np.isfinite(dd)
        if hit.sum() < 10 or hit.mean() < .3: stats['no_layer'] += 1; continue
        c = np.bincount(L[i[hit]]); s = int(c.argmax())
        if c[s] < .85 * hit.sum(): stats['no_layer'] += 1; continue
        out.append((str(name), s, Q, g))
    print('verified patches', stats, flush=True); return out


def plain(scroll, o, n):
    """scrolls with meshes that carry no usable number: every piece starts as its own layer; pieces that lie on each other are joined later"""
    out = []; s = 0
    for name, _, P, ok in meshes(scroll):
        lab = components(P, ok, o, n)
        if lab is None: continue
        g, _ = regular(P, ok)
        for j in range(1, lab.max() + 1): s += 1; out.append((f'{name}.{j}', s, P, (lab == j) & g))
    return out


# ---------------------------------------------------------------- points and checks
def probe(T, X, N, H):
    """index of the nearest reference point within 4 voxels of X + h N, for every h: which surfaces are stacked over a point, and where"""
    d, i = T.query((X[None] + np.float32(H)[:, None, None] * N[None]).reshape(-1, 3), distance_upper_bound=LAT, workers=2); return i.reshape(len(H), -1)


def otsu(v):
    h = np.bincount(v, minlength=256).astype(float); p = h / h.sum(); w = p.cumsum(); m = (p * np.arange(256)).cumsum(); return int(np.argmax((m[-1] * w - m) ** 2 / (w * (1 - w) + 1e-12)))


def on_papyrus(scroll, o, n, X, N):
    """brightest CT voxel within 3 voxels along the normal is above the air / papyrus threshold (Otsu) of the block"""
    V = ct(scroll); best = np.zeros(len(X), np.uint8); hist = []
    for a in range(0, n, 128):
        C = V.read((o[0] + a, o[0] + a + 128), (o[1], o[1] + n), (o[2], o[2] + n)); q = C[::7, ::11, ::11].ravel(); hist.append(q[q > 0]); k = np.flatnonzero((X[:, 0] > a - 4) & (X[:, 0] < a + 132))
        for h in range(-3, 4):
            y = np.rint(X[k] + h * N[k]).astype(np.int32); m = (y[:, 0] >= a) & (y[:, 0] < a + 128) & (y >= 0).all(1) & (y < n).all(1); y = y[m]; best[k[m]] = np.maximum(best[k[m]], C[y[:, 0] - a, y[:, 1], y[:, 2]])
    t = otsu(np.concatenate(hist)); return best > t, t


def build(b, air=True):
    sc, o, n = b['scroll'], b['o'], b['n']; um = SCROLLS[sc]['um']; cm2 = (um * 1e-4) ** 2; kind = SCROLLS[sc]['kind']; J = dict(block=b['id'], scroll=sc, o=o, n=n, um=um, kind=kind)
    parts = dict(wraps=wraps, verified=verified, meshes=plain)[kind](sc, o, n); X, N, W, S, C, names = [], [], [], [], [], []
    for name, s, P, g in parts:
        x, m, w, _ = sample(P - np.float32(o), g, SPACING); i = ((x >= 0) & (x <= n - 1)).all(1)
        if w[i].sum() * cm2 < (0.005 if kind == 'verified' else MIN_COMP_CM2): continue
        X.append(x[i]); N.append(m[i]); W.append(w[i]); S.append(np.full(i.sum(), s)); C.append(np.full(i.sum(), len(names))); names.append(name)
    X, N, W, S, C = map(np.concatenate, (X, N, W, S, C)); J['area_published'] = W.sum() * cm2
    if air: a, J['air_threshold'] = on_papyrus(sc, o, n, X, N); J['in_air'] = 1 - W[a].sum() / W.sum(); X, N, W, S, C = X[a], N[a], W[a], S[a], C[a]
    T = cKDTree(X); g = np.random.default_rng(0)
    if kind == 'meshes':        # which pieces are the same layer: read from how they lie on each other
        K = len(names); co = np.zeros((K, K)); st = np.zeros((K, K)); tree = {k: (cKDTree(X[C == k]), np.flatnonzero(C == k)) for k in np.unique(C)}
        for k in range(K):
            i = np.flatnonzero(C == k); i = i[g.random(len(i)) < min(1, 3000 / max(len(i), 1))]
            if len(i) == 0: continue
            for c2 in np.unique(C):
                if c2 == k: continue
                j = tree[c2]; d, q = j[0].query(X[i], distance_upper_bound=26); f = np.isfinite(d)
                if f.sum() < 10: continue
                v = X[j[1][q[f]]] - X[i[f]]; h = np.abs((v * N[i[f]]).sum(1)); lat = np.sqrt(np.maximum((v ** 2).sum(1) - h * h, 0)); e = lat < LAT; co[k, c2] = (h[e] < 3).sum() / len(i); st[k, c2] = (h[e] >= 6).sum() / len(i)
        both = co + st; f = np.where(both > 0, co / np.maximum(both, 1e-9), 0); touch = both > .02
        clash = touch & (f > .1) & (f < .9); clash |= clash.T; J['pieces'] = K; drop = np.zeros(K, bool)
        while (clash & ~drop[None] & ~drop[:, None]).any():     # two meshes that lie together here and apart there: one of them changes sheet. Drop the worst first
            c = (clash & ~drop[None] & ~drop[:, None]).sum(1); a = np.bincount(C, W, K); k = np.lexsort((a, -c))[0]; drop[k] = True
        J['dropped_contradicting'] = [names[k] for k in np.flatnonzero(drop)]; same = touch & (f >= .9) & ~drop[None] & ~drop[:, None]; same |= same.T
        from scipy.sparse.csgraph import connected_components
        _, lab = connected_components(same, directed=False); keep = ~drop[C]; X, N, W, C = X[keep], N[keep], W[keep], C[keep]; S = lab[C]; T = cKDTree(X)
    u, S = np.unique(S, return_inverse=True); K = len(u); J['number'] = u.tolist() if kind == 'wraps' else None
    # stacked layers, seen along the normal on both sides: how far is the next layer, is it another one, is the order right
    crowd = np.zeros(len(X), bool); bad = np.zeros(len(X), bool); rel = np.zeros((K, K), int)
    if kind == 'wraps': q = umbilicus(sc); z = X[:, 0] + o[0]; r = np.stack([0 * z, X[:, 1] + o[1] - np.interp(z, q[:, 0], q[:, 1]), X[:, 2] + o[2] - np.interp(z, q[:, 0], q[:, 2])], 1); out_ = np.sign((N * r).sum(1))
    d, i = T.query(X, k=24, distance_upper_bound=CROWD + .9, workers=2); f = np.isfinite(d); i = np.where(f, i, 0)
    for c in range(0, len(X), 200000):
        e = slice(c, c + 200000); v = X[i[e]] - X[e, None]; h = (v * N[e, None]).sum(-1); lat = np.sqrt(np.maximum((v ** 2).sum(-1) - h * h, 0)); m = f[e] & (lat < LAT); o_ = S[i[e]] != S[e, None]
        crowd[e] = (m & o_ & (np.abs(h) < CROWD)).any(1); bad[e] = (m & ~o_ & (np.abs(h) > 5)).any(1) | (m & o_ & (np.abs(h) < 3)).any(1)
    H = np.arange(6., 31., 3.); sub = np.flatnonzero(g.random(len(X)) < .25)          # every fourth point is enough: what is found is widened by 16 voxels
    for c in range(0, len(sub), 100000):
        e = sub[c:c + 100000]
        for sg in (1, -1):
            j = probe(T, X[e], N[e] * sg, H); hit = j < len(X); s2 = np.where(hit, S[np.where(hit, j, 0)], -1); other = hit & (s2 != S[e][None])
            bad[e] |= (s2 == S[e][None]).any(0)                         # the same layer again within 30 voxels: a fold or a wrong mesh
            if kind == 'wraps':                                         # going outwards the layer number must grow
                step = (s2[np.argmax(other, 0), np.arange(len(e))] - S[e]) * sg * out_[e]; bad[e] |= other.any(0) & (step < 0)
    if kind == 'wraps': rel = 1 - np.eye(K, dtype=int)                  # numbered: two numbers are always two layers
    else:                                                               # otherwise: two layers are different if one lies over the other (up to 120 voxels away) somewhere in the block
        e = np.flatnonzero(g.random(len(X)) < min(1, 60000 / len(X)))
        for sg in (1, -1): j = probe(T, X[e], N[e] * sg, np.arange(6., 121., 3.)); a, p = np.nonzero(j < len(X)); np.add.at(rel, (S[e][p], S[j[a, p]]), 1)
        rel = ((rel + rel.T) >= 10).astype(int); np.fill_diagonal(rel, 0)
    B = cKDTree(X[bad]) if bad.any() else None; far = ~np.isfinite(B.query(X, distance_upper_bound=16., workers=2)[0]) if B else np.ones(len(X), bool); ok = far & ~crowd
    J.update(points=len(X), area=W.sum() * cm2, area_ok=W[ok].sum() * cm2, contradicting=float(W[bad].sum() / W.sum()), crowded=float(W[crowd].sum() / W.sum()), layers=int(K),
             layers_ok=int((np.bincount(S[ok], W[ok], K) * cm2 >= .1).sum()), pairs_known=float(rel.sum() / max(1, K * (K - 1))), sheets=[sorted({names[c] for c in np.unique(C[S == k])}) for k in range(K)] if kind != 'verified' else None)
    os.makedirs(f'{WORK}/ref', exist_ok=True); np.savez(f'{WORK}/ref/{b["id"]}.npz', x=X.astype(np.float32), n=N.astype(np.float32), w=W.astype(np.float32), s=S.astype(np.int16), ok=ok, rel=rel.astype(np.int8)); json.dump(J, open(f'{WORK}/ref/{b["id"]}.json', 'w'), default=float, indent=1)
    return J


if __name__ == '__main__':
    for name in sys.argv[1:]:
        t = time.time(); J = build(block(name)); print(name, {k: (round(v, 3) if isinstance(v, float) else v) for k, v in J.items() if k not in ('sheets', 'number', 'dropped_contradicting')}, f'{time.time() - t:.0f}s', flush=True)
