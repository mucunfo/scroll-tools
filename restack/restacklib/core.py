"""One band of scroll, full cross-section: prediction -> fragments -> one winding number each -> turns moved onto their sheets."""
import os, sys, time
import numpy as np
from scipy import ndimage as ni
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree
from . import fit as F, native as N

DEFAULT = dict(
    block=768, margin=24, radius=10, reach=60.,     # fragments
    tile=96, min_frag=4,                            # a fragment votes in pieces of about this many voxels
    tie=100., cross=10., touch=1.,                   # same sheet: inside a fragment, across blocks, between fragments that touch
    step=.15, order=2., wide=1.6, double=6.5,                    # next sheet: +1 expected, order never broken; gaps wider than this many pitches may hide a sheet; doubt: weight of +1 where the fit counts more;
                                                    # double: gap in voxels under which two surfaces may be the two faces of one sheet
    doubt=.25, prior=.2, trust=40., own=0., local=0., around=1., steady=.75, long=8)                 # vote of the fit, and how much more it counts where the fit already rides on a sheet
BLOCK = ('block', 'margin', 'radius', 'reach', 'tile', 'min_frag', 'wide', 'double')      # the options a finished block depends on
INSIDE, TOUCH, CROSS, NEXT = range(4)
VERSION = 2                                         # of the blocks and bands kept in --work: raise it when their content changes
log = lambda *a: print(*a, file=sys.stderr, flush=True)


def _block(a, lo, fit, o):
    """surfels of one box, their piece (= fragment x tile), and the relations summed per pair of pieces"""
    r = N.sheets(a, o['radius'], o['reach']); s, frag = r['s'], r['label']; s[:, :3] += lo; c = s[:, :3]; fx = F.angle(fit, c); ph, e, near = N.phase(fit['pos'], fit['nor'], fit['psi'], c, fx)
    v = np.where(near >= 0, (s[:, 3:6] * fit['nor'][np.maximum(near, 0)]).sum(1), 0); sg = np.where(np.bincount(r['comp'], v, len(s))[r['comp']] < 0, -1, 1)      # outward: one decision per connected component
    live = (frag >= 0) & np.isfinite(ph); live &= np.bincount(frag[live], minlength=len(s))[np.maximum(frag, 0)] >= o['min_frag']; i = np.flatnonzero(live)
    if not len(i): return None
    tile = np.floor(c[i] / o['tile']).astype(np.int64); key = frag[i].astype(np.int64) * 2 ** 33 + tile[:, 0] % 2 ** 11 * 2 ** 22 + tile[:, 1] % 2 ** 11 * 2 ** 11 + tile[:, 2] % 2 ** 11; u, first, inv = np.unique(key, return_index=True, return_inverse=True); m = len(u); node = np.full(len(s), -1); node[i] = inv.ravel()
    ref = fx[i[first]]; jump = np.zeros(len(s)); jump[i] = -np.rint(fx[i] - ref[node[i]])           # winding of a surfel = winding of its piece + jump (the angle wraps inside some pieces)
    def pairs(a, b, up):
        k = (node[a] >= 0) & (node[b] >= 0) & (node[a] != node[b]); a, b = a[k], b[k]; return k, node[a], node[b], jump[a] - np.rint(fx[b] - fx[a]) - jump[b] + up
    E = []; a, b = r['same'][:, 0], r['same'][:, 1]; k, x, y, t = pairs(a, b, 0); E.append((x, y, np.where(frag[a[k]] == frag[b[k]], INSIDE, TOUCH), t, t, np.clip(r['same_w'][k], .1, 1) * np.minimum(1, r['same'][k, 2] / 24), np.zeros(len(x))))
    a, b = r['nxt'].T; f = sg[a] < 0; a, b = np.where(f, b, a), np.where(f, a, b); gp, gw = r['nxt_gw'].T; q = node[a] >= 0
    pit = np.bincount(node[a[q]], gp[q], m) / np.maximum(np.bincount(node[a[q]], minlength=m), 1); g = np.where(q, gp / np.maximum(pit[np.maximum(node[a], 0)], 1), 1); g = np.maximum(g, gp / float(np.median(gp)) * .6) if len(gp) else g
    k, x, y, t = pairs(a, b, 1); g, gw, gp = g[k], gw[k], gp[k]; E.append((x, y, np.full(len(x), NEXT), t, t + np.where(g < o['wide'], 0, np.maximum(1, np.rint(g) - 1)), gw, np.where(gp < o['double'], 2, np.where(gp < o['double'] + 2, 1, 0))))
    x, y, kind, t, t2, w, thin = (np.concatenate(v) for v in zip(*E)); fl = x > y; x, y = np.where(fl, y, x), np.where(fl, x, y); t, t2 = np.where(fl, -t2, t), np.where(fl, -t, t2); kind = np.where((kind == NEXT) & fl, NEXT + 1, kind)      # NEXT + 1: the pair is stored outer, inner
    key = np.stack([x, y, kind, t, t2, thin], 1).astype(np.int64); kk = ((((key[:, 0] * m + key[:, 1]) * 8 + key[:, 2]) * 64 + key[:, 3] + 32) * 64 + key[:, 4] + 32) * 4 + key[:, 5]; _, fi, inv = np.unique(kk, return_index=True, return_inverse=True)
    return dict(c=c[i].astype(np.float32), n=(s[i, 3:6] * sg[i, None] * 127).astype(np.int8), area=np.minimum(s[i, 7], 250).astype(np.uint8), node=node[i].astype(np.int32), jump=jump[i].astype(np.int8), phase=ph[i], dist=e[i], tile=tile[first].astype(np.int32), edge=key[fi].astype(np.int32), weight=np.bincount(inv.ravel(), w).astype(np.float32))


def _near(a, lo, fit, cell=16, reach=5):
    """clear, in place, the prediction more than ~80 voxels from any mesh node: nothing there can vote (paper outside the fit, case, other fragments)"""
    n = np.array(a.shape); g = np.floor((fit['pos'] - lo) / cell).astype(int) + reach; m = -(-n // cell) + 2 * reach; g = g[((g >= 0) & (g < m)).all(1)]; k = np.zeros(m, bool); k[tuple(g.T)] = True; k = ni.binary_dilation(k, np.ones((3, 3, 3)), iterations=reach)[(slice(reach, -reach),) * 3]
    for z in range(k.shape[0]):
        if not k[z].all(): a[z * cell:(z + 1) * cell] &= np.repeat(np.repeat(k[z], cell, 0), cell, 1)[:n[1], :n[2]]


def pieces(read, fit, z0, z1, o=DEFAULT, cache=None, verbose=True, only=None):
    """the whole band, block by block; read(lo, hi) returns the prediction box.  cache: folder that makes the run resumable"""
    B, m = o['block'], o['margin']; p = fit['pos']; p = p[(p[:, 0] >= z0) & (p[:, 0] < z1)]; key = np.unique(np.floor(p[:, 1:] / B).astype(int), axis=0); parts = []
    if only is not None: key = np.array([k for k in key if only(*k)]).reshape(-1, 2)
    for bi, (by, bx) in enumerate(key):
        f = cache and f'{cache}/block_{z0}_{z1}_{by}_{bx}.npz'
        if f and os.path.isfile(f): d = np.load(f); parts.append({k: d[k] for k in d.files} if 'c' in d.files else None); continue
        t = time.time(); lo = np.array([z0, by * B - m, bx * B - m]); a = read(lo, np.array([z1, (by + 1) * B + m, (bx + 1) * B + m])) > 0; _near(a, lo, fit); tr = time.time() - t; r = _block(a, lo, fit, o) if a.any() else None; del a; parts.append(r)
        if f: os.makedirs(cache, exist_ok=True); np.savez(f + '.tmp.npz', **(r or {})); os.replace(f + '.tmp.npz', f)
        if verbose: log(f'  block {bi + 1}/{len(key)}: {len(r["c"]) if r else 0} surfels, {len(r["tile"]) if r else 0} pieces; read {tr:.1f} s, pieces {time.time() - t - tr:.1f} s')
    parts = [r for r in parts if r]; base = 0
    if not parts: log(f'  no papyrus near the mesh in slices {z0}..{z1}'); return None
    for bi, r in enumerate(parts): r['node'] += base; r['edge'][:, :2] += base; base += len(r['tile']); r['block'] = np.full(len(r['c']), bi, np.int16)
    S = {k: np.concatenate([r[k] for r in parts]) for k in parts[0]}; del parts; c = S['c']
    # the same papyrus seen from two blocks: overlap strip, coplanar surfels
    f = np.abs((c[:, 1:] / B + .5) % 1 - .5) * B; k = np.flatnonzero((f < m).any(1)); X = []; fx = F.angle(fit, c[k])
    for by in np.unique(np.floor(c[k, 1] / 256)):
        w = np.flatnonzero(np.abs(c[k, 1] / 256 - by - .5) < .5 + 12 / 256); pr = cKDTree(c[k[w]]).query_pairs(o['radius'] + 2., output_type='ndarray'); a, b = w[pr[:, 0]], w[pr[:, 1]]; q = S['block'][k[a]] != S['block'][k[b]]; a, b = a[q], b[q]; ka, kb = k[a], k[b]; na, nb, d = S['n'][ka] / 127., S['n'][kb] / 127., c[kb] - c[ka]
        q = ((na * nb).sum(1) > .85) & (np.abs((d * na).sum(1)) < 2) & (np.abs((d * nb).sum(1)) < 2); a, b, ka, kb = a[q], b[q], ka[q], kb[q]; X.append(np.stack([S['node'][ka], S['node'][kb], np.full(len(ka), CROSS), (S['jump'][ka] - np.rint(fx[b] - fx[a]) - S['jump'][kb])], 1).astype(np.int64))
    if X:
        X = np.concatenate(X); fl = X[:, 0] > X[:, 1]; X[fl] = np.c_[X[fl, 1], X[fl, 0], X[fl, 2], -X[fl, 3]]; X, n = np.unique(X, axis=0, return_counts=True); S['edge'] = np.concatenate([S['edge'], np.c_[X, X[:, 3], X[:, 0] * 0].astype(np.int32)]); S['weight'] = np.r_[S['weight'], n.astype(np.float32)]
    return S


def usual_offset(S):
    """distance from the mesh to the middle of the predicted sheet where the fit is right: the mode over the band"""
    e = S['dist']; x = e[np.abs(e) < 6]; h = ni.gaussian_filter1d(np.histogram(x, np.arange(-6, 6.01, .25))[0].astype(float), 2); f = float(-6 + .25 * (h.argmax() + .5)); return f if abs(f) < 3.5 else 0.


def trust(S, off, o=DEFAULT):
    """0..1 per surfel: does the fit already ride on this very sheet, here and around here?  Measured in turns, not voxels: a surfel in step with the fit counts +1,
    one half a turn away -1, so a wrong fit averages to 0 whatever the pitch."""
    rides = np.abs(S['dist'] - off) < 1.5; m = len(S['tile']); node = S['node']; n = np.maximum(np.bincount(node, minlength=m), 1); f = S['phase'] - np.rint(S['phase']); h = ni.gaussian_filter1d(np.histogram(f, 50, (-.5, .5))[0].astype(float), 2, mode='wrap'); f0 = (h.argmax() + .5) / 50 - .5; f0 = f0 if abs(f0) < .25 else 0.
    step = np.cos(2 * np.pi * (f - f0)); own = np.bincount(node, step, m) / n; a = np.floor(S['c'] / 48).astype(np.int32); a -= a.min(0); shp = a.max(0) + 1; i = np.ravel_multi_index(a.T, shp); size = np.prod(shp)
    blur = lambda w: ni.gaussian_filter(np.bincount(i, w, size).reshape(shp).astype(np.float32), o['around']).ravel()[i]; local = blur(step) / np.maximum(blur(None), 1e-3)
    return (np.clip((own[node] - o['own']) / .3, 0, 1) * np.clip((local - o['local']) / .2, 0, 1)).astype(np.float32), rides


def steady(S, o=DEFAULT):
    """-> 0..1 per piece (its surroundings), and the share over the whole band: is the count of the fit worth trusting here?  Measured on the papyrus itself: followed along one connected sheet, does the fit keep one number?"""
    m = len(S['tile']); node = S['node']; f = ni.median(S['phase'] - S['jump'], node, np.arange(m)); q = S['edge'][:, 2] == INSIDE; x, y, t = S['edge'][q][:, [0, 1, 3]].T
    a, b, t = np.r_[x, y], np.r_[y, x], np.r_[t, -t]; od = np.argsort(a, kind='stable'); a, b, t = a[od], b[od], t[od]; ptr = np.searchsorted(a, np.arange(m + 1)); n, comp = connected_components(coo_matrix((np.ones(len(a)), (a, b)), (m, m)), directed=False)
    P = np.full(m, 1 << 20); front = np.unique(comp, return_index=True)[1]; P[front] = 0
    while len(front):                                       # numbers along each sheet, from one root per sheet
        c = ptr[front + 1] - ptr[front]; e = np.repeat(ptr[front] - np.r_[0, np.cumsum(c)[:-1]], c) + np.arange(c.sum()); k = P[b[e]] == 1 << 20; e = e[k]; P[b[e]] = P[a[e]] + t[e]; front = np.unique(b[e])
    w = np.bincount(node, S['area'], m); size = np.bincount(comp, minlength=n)[comp]; ok = (np.abs(f - P - ni.median(f - P, comp, np.arange(n))[comp]) < .5) * 1.; w = np.where(size >= o['long'], w, 0)
    g = S['tile'] - S['tile'].min(0); shp = g.max(0) + 1; i = np.ravel_multi_index(g.T, shp); blur = lambda v: ni.gaussian_filter(np.bincount(i, v, np.prod(shp)).reshape(shp).astype(np.float32), 2.).ravel()[i]; q = blur(w * ok) / np.maximum(blur(w), 1e-3)
    return q.astype(np.float32), float(np.sum(w * ok) / max(w.sum(), 1e-6))


def number(S, o=DEFAULT, use=None, votes=None, verbose=True):
    """winding of every surfel, integer gauge K (psi = K + angle/2pi).  use: mask over pieces; votes: (piece, W, weight) from outside, e.g. the band below"""
    m = len(S['tile']); node, jump = S['node'], S['jump'].astype(np.float32); area = S['area'] / 60.; off = usual_offset(S); T0, rides = trust(S, off, o); keeps, share = steady(S, o); T = T0 * np.clip((keeps - o['steady']) / .15, 0, 1)[node]; k = np.ones(len(node), bool) if use is None else use[node]
    sn, sv, sw = node[k], (S['phase'] - jump)[k], (o['prior'] * area * (1 + o['trust'] * T))[k]
    if votes is not None: assert (votes[2] >= 0).all(); sn, sv, sw = np.r_[sn, votes[0]], np.r_[sv, votes[1]], np.r_[sw, votes[2]]
    x, y, kind, t, t2, thin = S['edge'].T; w = S['weight']; q = np.ones(len(x), bool) if use is None else use[x] & use[y]; x, y, kind, t, t2, thin, w = (v[q] for v in (x, y, kind, t, t2, thin, w)); t, t2 = np.where((kind == NEXT) & (thin > 0), t - 1, t), np.where((kind == NEXT + 1) & (thin > 0), t2 + 1, t2)      # a very thin gap: two faces of one sheet, or two sheets
    same = np.choose(np.minimum(kind, 3), [o['tie'], o['touch'], o['cross'], 0]); tight = t == t2; st = o['step']
    lo = np.where(kind < NEXT, same, np.where(kind == NEXT, np.where(tight, st, 0) + o['order'], np.where(tight, st, .1 * st))) * w; hi = np.where(kind < NEXT, same, np.where(kind == NEXT, np.where(tight, st, .1 * st), np.where(tight, st, 0) + o['order'])) * w
    W0 = np.zeros(m, int); u = np.unique(sn); f = np.zeros(m); f[u] = ni.median(sv, sn, u); W0 = np.rint(f).astype(int)
    # the fit counts more turns between two sheets than we see there: a sheet may be missing from the prediction, so its count is only weakly doubted
    n = kind >= NEXT; g = f[y] - f[x]; tf, tf2 = np.where(kind == NEXT + 1, np.minimum(t, np.rint(g)), t), np.where(kind == NEXT, np.maximum(t2, np.rint(g)), t2); r = np.flatnonzero(n & ((tf < t) | (tf2 > t2))); k_ = 1 - o['doubt']
    E = [np.r_[v, v[r]] for v in (x, y, t, t2, lo, hi)]; E[2][len(x):], E[3][len(x):] = tf[r], tf2[r]; up = kind[r] == NEXT
    for e, own_ in ((4, up), (5, ~up)): full = E[e][r]; E[e][r], E[e][len(x):] = np.where(own_, full, full * o['doubt']), np.where(own_, 0, full * k_)
    tt = time.time(); W, en, cuts = N.solve(m, sn, sv, sw, *E, W0)
    d = W[y] - W[x]; bad = lo * np.maximum(0, t - d) + hi * np.maximum(0, d - t2); tot = np.bincount(x, lo + hi, m) + np.bincount(y, lo + hi, m); strain = (np.bincount(x, bad, m) + np.bincount(y, bad, m)) / np.maximum(tot, 1e-6); K = W[node] + jump.astype(int)
    riding, moved = (round(float(np.average(v, weights=area[k])), 3) for v in (rides[k], np.abs(K[k] - S['phase'][k]) > .75)); kept = None if votes is None else round(float((np.abs(W[votes[0]] - votes[1]) < .5).mean()), 3)
    if verbose: log(f'  the fit rides on {100 * riding:.0f}% of the papyrus (offset {off:.2f}) and keeps one number along {100 * share:.0f}% of the long pieces')
    if verbose: log(f'  {m if use is None else use.sum()} pieces, {len(x)} relations, {cuts} cuts, {time.time() - tt:.1f} s; energy {en[0]:.0f} -> {en[1]:.0f}; {100 * moved:.0f}% of the papyrus is on another turn than the fit says' + ('' if kept is None else f'; {100 * kept:.0f}% of what the band below has seen keeps its number'))
    return dict(K=K, W=W, off=off, trust=T, step=T0, rides=rides, strain=strain, energy=en, keeps=keeps, steady=round(share, 3), riding=riding, moved=moved, kept=kept)


def local(S, R):
    """the cautious answer: numbers of the fit, changed by one turn at most and never where the fit already is in step with the papyrus"""
    f = np.rint(S['phase']).astype(int); return dict(R, K=np.where((np.abs(R['K'] - S['phase']) > 1.5) | (R['held'] & (R['K'] != f)), f, R['K']))


def stability(S, R, o=DEFAULT, n=4, use=None, votes=None, seed=0):
    """share of n re-solves, each with a random half of the relations between sheets, that give a piece the same number"""
    m = len(S['tile']); g = np.random.default_rng(seed); a = np.zeros(m); w0 = S['weight']
    for _ in range(n):
        T = dict(S, weight=np.where(S['edge'][:, 2] >= NEXT, w0 * 2 * (g.random(len(w0)) < .5), w0)); a += number(T, o, use, votes, verbose=False)['W'] == R['W']
    return a / n


def carry(S, fit, prev, weight=1000.):
    """votes for this band from the numbered surfels of the band below, on the papyrus both have seen: heavy enough to hold, or the mesh would tear at the seam"""
    t = cKDTree(prev['c']); lo, hi = prev['c'][:, 0].min() - 8, prev['c'][:, 0].max() + 8; i = np.flatnonzero((S['c'][:, 0] > lo) & (S['c'][:, 0] < hi)); d, j = t.query(S['c'][i], distance_upper_bound=12., workers=2); k = np.isfinite(d); i, j = i[k], j[k]
    na, nb, d = S['n'][i] / 127., prev['n'][j] / 127., S['c'][i] - prev['c'][j]; q = ((na * nb).sum(1) > .85) & (np.abs((d * nb).sum(1)) < 2) & (np.abs((d * na).sum(1)) < 2); i, j = i[q], j[q]
    return S['node'][i], (prev['K'][j] - np.rint(F.angle(fit, S['c'][i]) - F.angle(fit, prev['c'][j])) - S['jump'][i]).astype(np.float32), (weight * S['area'][i] / 60.).astype(np.float32)


# ---------------------------------------------------------------- moving the turns
def _smooth(v, w, s):
    """normalized convolution on a grid; returns value and support"""
    a, b = ni.gaussian_filter(np.where(w > 0, v * w, 0).astype(np.float32), s, truncate=3, mode='nearest'), ni.gaussian_filter(w.astype(np.float32), s, truncate=3, mode='nearest'); return a / np.maximum(b, 1e-6), b


def finer(step, refine=None):
    """output nodes per input node and direction: enough for a step of 7 to 16 voxels"""
    return refine or max(1, int(round(step / 11)))


def seat(S, R, fit, o=DEFAULT, refine=None, offset=0., dead=.5, soft=1.5, gmin=4., sigma=.8, strain_max=.5, verbose=True):
    """Every turn moves, along its own normals, onto the papyrus that carries its number.  Nodes without papyrus follow their neighbours.
    offset: where the mesh should lie, voxels outward from the middle of the predicted sheet.  Nodes the fit already holds at its own usual offset stay put.
    refine: output nodes per input node (None: enough for a step of 7 to 16 voxels)
    -> list of dict(P, state, shift, moved) per grid; state 3 on papyrus, 2 interpolated inside a turn, 1 carried by the turns around, 0 no mesh"""
    G = fit['grids']; ok = R['strain'][S['node']] < strain_max; c = S['c'][ok]; K = R['K'][ok]; fx = F.angle(fit, c); w = S['area'][ok] / 60. * (1.05 - R['strain'][S['node']][ok]); d, lat, k = N.locate(fit['pos'], fit['nor'], fit['psi'], c, K + fx)
    step = np.array([g['step'] for g in G]); g_ = k >= 0; g_[g_] = lat[g_] < np.maximum(12., .8 * step[fit['grid'][k[g_]]]); sure = (R.get('stable', 1.) * (1 - R['strain']))[S['node'][ok]][g_]; k, d, w = k[g_], d[g_] + offset, w[g_]; gi, row, col = fit['grid'][k], fit['row'][k], fit['col'][k]; od = np.argsort(gi, kind='stable'); gi, row, col, d, w, sure = (v[od] for v in (gi, row, col, d, w, sure)); cut = np.searchsorted(gi, np.arange(len(G) + 1)); out = []
    for i, g in enumerate(G):
        f = finer(g['step'], refine); H, L = g['P'].shape[0], g['P'].shape[1]; P, Nn, psi, okm = g['P'], g['N'], g['psi'], g['ok'] & (g['P'][..., 2] > fit['z'][0] - 24) & (g['P'][..., 2] < fit['z'][1] + 24)
        if f > 1:                                                                # finer output grid: cells between valid corners
            rr, cc = np.meshgrid((np.arange((H - 1) * f + 1) / f).astype(np.float32), (np.arange((L - 1) * f + 1) / f).astype(np.float32), indexing='ij'); z = lambda A: ni.map_coordinates(A, [rr, cc], order=1, mode='nearest', output=np.float32); P = np.stack([z(np.where(okm, P[..., q], 0)) for q in range(3)], -1); Nn = np.stack([z(Nn[..., q]) for q in range(3)], -1); Nn /= np.maximum(np.linalg.norm(Nn, axis=-1, keepdims=True), 1e-6).astype(np.float32); psi = z(np.where(okm, psi, 0)); okm = z(okm.astype(np.float32)) > .999
        H, L = okm.shape; a, b = cut[i], cut[i + 1]; r, q = row[a:b] * f, col[a:b] * f; ir, iq = np.minimum(np.rint(r).astype(int), H - 1), np.minimum(np.rint(q).astype(int), L - 1); cell = ir * L + iq; v, ww = d[a:b], w[a:b]; F0 = np.zeros((H, L), np.float32)
        for it in range(4):                                                       # two sheets with one number in one place: keep the one that continues the surroundings
            u = ww if it == 0 else ww * np.exp(-np.minimum(((v - F0[ir, iq]) / (4., 3., 2.)[it - 1]) ** 2, 30)); den = np.bincount(cell, u, H * L).reshape(H, L); num = np.bincount(cell, u * v, H * L).reshape(H, L) / np.maximum(den, 1e-9); den = np.minimum(den, 1.5); s1 = (2.5, 2., 1.5, sigma)[it]; m, sup = _smooth(num, den * okm, s1); F0 = m if it == 3 else np.where(sup > .02, m, _smooth(num, den * okm, 8.)[0])
        seated = (sup > .12) & okm; den = np.bincount(cell, u, H * L).reshape(H, L); q_, n_ = _smooth(np.bincount(cell, u * sure[a:b], H * L).reshape(H, L) / np.maximum(den, 1e-9), np.minimum(den, 1.5) * okm, 1.5); out.append(dict(sure=np.where(seated, np.clip(q_, 0, 1), 0).astype(np.float32), P0=P.astype(np.float32), N=Nn.astype(np.float32), psi=psi.astype(np.float32), ok=okm, s=np.where(seated, F0, 0).astype(np.float32), state=np.where(seated, 3, 0).astype(np.uint8), f=f))
        m, sup = _smooth(out[-1]['s'], seated.astype(np.float32), 3.); near = okm & ~seated & (sup > .05); out[-1]['s'][near] = m[near]; out[-1]['state'][near] = 2
    # nodes far from any papyrus of their own: weighted mean of the seated nodes around them in the original mesh, neighbour turns included
    q = np.concatenate([np.c_[g['P0'][g['state'] >= 2][:, ::-1], g['psi'][g['state'] >= 2] * 25.] for g in out]); v = np.concatenate([g['s'][g['state'] >= 2] for g in out]); th = max(1, len(q) // 1500000); tree = cKDTree(q[::th]) if len(q) else None; v = v[::th]
    for g in out:
        m = g['ok'] & (g['state'] == 0)
        if m.any() and tree is not None: x = np.c_[g['P0'][m][:, ::-1], g['psi'][m] * 25.]; dd, j = tree.query(x, k=24, workers=2); h = np.maximum(dd[:, 7:8], 12.); a = np.exp(-(dd / h) ** 2); g['s'][m] = (a * v[j]).sum(1) / a.sum(1); g['state'][m] = 1
        elif m.any(): g['state'][m] = 1
        s = g['s']
        for it in range(3): s = np.where(g['state'] == 3, s, _smooth(s, g['ok'].astype(np.float32), 1.)[0])
        u = R['off'] + offset; a = np.clip((np.maximum(s - max(0, u), min(0, u) - s) - dead) / soft, 0, 1); g['s'] = np.where(g['ok'], s * a * a * (3 - 2 * a), 0).astype(np.float32)                 # already on its sheet: leave it exactly where it was
    order(out, gmin)
    for g in out: g['P'] = np.where(g['ok'][..., None], g['P0'] + g['N'] * g['s'][..., None], -1).astype(np.float32)
    n = sum(g['ok'].sum() for g in out)
    if verbose: log('  nodes on papyrus %.2f, interpolated %.2f, carried by neighbours %.2f; left exactly in place %.2f' % tuple([sum((g['state'] == k).sum() for g in out) / n for k in (3, 2, 1)] + [sum(((g['s'] == 0) & g['ok']).sum() for g in out) / n]))
    return out


def confidence(out, S, R, fit):
    """conf 0..255 per node, and shift: how many turns away, in the numbering of the input fit, the node now lies"""
    for g in out:
        ok = g['ok']; x = g['P'][ok][:, ::-1].astype(np.float32); fx = F.angle(fit, x); ph, _, _ = N.phase(fit['pos'], fit['nor'], fit['psi'], x, fx); d = np.nan_to_num(ph - (g['psi'][ok] - fx)); sh = np.zeros(ok.shape, np.int16); sh[ok] = np.rint(np.where(np.abs(g['s'][ok]) < 3, 0, d)); g['shift'] = sh
        c = np.where(g['state'] == 3, g['sure'], 0); near = _smooth(g['sure'], (g['state'] == 3).astype(np.float32), 4.)[0]; c = np.where(g['state'] == 2, .5 * near, c); c = np.where(g['state'] == 1, .15, c); g['conf'] = np.where(ok, np.maximum(1, np.rint(255 * np.clip(c, 0, 1))), 0).astype(np.uint8)


def nodes(out):
    """flat node table of a list of output grids: position, normal (z, y, x), psi"""
    X, M, U = [], [], []
    for g in out:
        P = np.where(g['ok'][..., None], g['P0'] + g['N'] * g['s'][..., None], 0) if 'P' not in g else g['P']; ok = g['ok']; X.append(P[ok][:, ::-1]); M.append(g['N'][ok][:, ::-1]); U.append(g['psi'][ok])
    return np.concatenate(X).astype(np.float32), np.concatenate(M).astype(np.float32), np.concatenate(U).astype(np.float32)


def order(out, gmin, rounds=4):
    """neighbouring turns stay at least gmin apart: the node without papyrus gives way"""
    for it in range(rounds):
        X, M, U = nodes(out); st = np.concatenate([g['state'][g['ok']] for g in out]); s = np.concatenate([g['s'][g['ok']] for g in out]); w = np.flatnonzero(st < 3) if it < rounds - 1 else np.arange(len(st))
        if not len(w): break
        a, b = N.gap(X, M, U, w, 1), N.gap(X, M, U, w, -1); a, b = np.where(np.isfinite(a), a, 99), np.where(np.isfinite(b), b, 99); need = np.where((b < gmin) & (a < gmin), (a - b) / 2, np.where(a < gmin, np.maximum(a - gmin, -(np.maximum(b, 0)) / 2 - gmin), np.where(b < gmin, gmin - b, 0)))
        if not (np.abs(need) > .05).any(): break
        s[w] += need * (1. if it < rounds - 1 else .5); p = 0
        for g in out: n = int(g['ok'].sum()); g['s'][g['ok']] = s[p:p + n]; p += n
