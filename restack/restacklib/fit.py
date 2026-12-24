"""The spiral fit as a set of mesh nodes that know their winding.

psi = turns travelled along the spiral, a continuous number: +1 per 360 degrees around the scroll axis, whatever grid the
node came from.  psi - angle/2pi is an integer K, the winding in a gauge that only jumps where the angle wraps, so the end
of one published turn and the start of the next one are the same sheet for us (this is how the 360-degree closure enters)."""
import json
import numpy as np
from scipy import ndimage as ni
from . import io, native

TAU = 2 * np.pi


class Axis:
    """scroll axis: x, y as a function of z"""
    def __init__(self, z, xy): o = np.argsort(z); self.z, self.xy = np.asarray(z, float)[o], np.asarray(xy, float)[o]
    def __call__(self, z): return np.stack([np.interp(z, self.z, self.xy[:, k]) for k in (0, 1)], -1)
    @staticmethod
    def load(path):
        j = json.load(open(path)); p = j['control_points'] if isinstance(j, dict) else j; return Axis([q['z'] for q in p], [[q['x'], q['y']] for q in p])


def _innermost_axis(grids, z0, z1):
    """centre of the smallest turns: only has to lie inside the first turn"""
    pts = np.concatenate([g['P'][g['ok']] for g in grids[:1]]); b = np.arange(z0, z1 + 65, 64); z, c = [], []
    for a, e in zip(b[:-1], b[1:]):
        q = pts[(pts[:, 2] >= a) & (pts[:, 2] < e)]
        if len(q) > 20: z.append((a + e) / 2); c.append((np.percentile(q[:, :2], 2, 0) + np.percentile(q[:, :2], 98, 0)) / 2)
    if not z: raise SystemExit('restack: cannot find the scroll axis from the innermost turn; pass --umbilicus')
    c = np.array(c); return Axis(z, np.stack([ni.gaussian_filter1d(c[:, k], 2, mode='nearest') for k in (0, 1)], 1))


def _turns(P, ok, axis):
    """angle/2pi unwrapped along the columns: column-wise circular mean over the rows first, then every cell relative to it"""
    c = axis(P[..., 2]); a = np.arctan2(P[..., 1] - c[..., 1], P[..., 0] - c[..., 0]); e = np.where(ok, np.exp(1j * a), 0).sum(0); has = np.abs(e) > 0.3 * np.maximum(ok.sum(0), 1)
    k = np.flatnonzero(has & (ok.sum(0) > 0))
    if len(k) < 2: return None
    m = np.unwrap(np.angle(e[k])); ref = np.interp(np.arange(P.shape[1]), k, m); t = ref + np.angle(np.exp(1j * (a - ref))); return t / TAU


def load(path, z0, z1, axis=None, margin=60, node_step=10., scale=1.):
    """-> dict(grids, axis, pos/nor (z, y, x), psi, grid, row, col).  Grids keep their own rows and columns, cropped to the band."""
    grids = []
    for w, d in io.fit_folders(path):
        P, meta = io.read_tifxyz(d); ok = (P > 0).all(-1); P *= scale; inb = ok & (P[..., 2] > z0 - margin) & (P[..., 2] < z1 + margin)
        if inb.sum() < 9: continue
        r, c = np.flatnonzero(inb.any(1)), np.flatnonzero(inb.any(0)); r0, r1, c0, c1 = r[0], r[-1] + 1, c[0], c[-1] + 1
        grids.append(dict(w=w, folder=d, meta=meta, shape=P.shape[:2], r0=r0, c0=c0, P=P[r0:r1, c0:c1].copy(), ok=inb[r0:r1, c0:c1].copy(), step=1 / meta['scale'][0] if meta.get('scale') else None)); del P, ok, inb
    if not grids: raise SystemExit(f'restack: the fit has no node in z {z0}..{z1}')
    for g in grids:
        d = np.linalg.norm(np.diff(g['P'], axis=1), axis=-1)[g['ok'][:, 1:] & g['ok'][:, :-1]]; g['step'] = float(np.median(d)) if len(d) else g['step']
    wide = grids[0]['w'] is None
    if axis is None:
        if wide: raise SystemExit('restack: a one-grid fit needs --umbilicus')
        axis = _innermost_axis(grids, z0 - margin, z1 + margin)
    for g in grids: g['t'] = _turns(g['P'], g['ok'], axis)
    grids = [g for g in grids if g['t'] is not None]
    # direction of the spiral: following the sheet outwards must increase the angle
    if wide:
        g = grids[0]; c = axis(g['P'][..., 2]); r = np.hypot(g['P'][..., 0] - c[..., 0], g['P'][..., 1] - c[..., 1]); k = g['ok']; hand = 1. if np.corrcoef(g['t'][k], r[k])[0, 1] > 0 else -1.
        g['psi'] = hand * g['t']; g['psi'] -= np.floor(g['psi'][k].min())
        # one part per turn, 24 columns of overlap on each side; only the core columns are written back
        with np.errstate(all='ignore'): n = np.maximum(k.sum(0), 1); m = np.where(k, g['psi'], 0).sum(0) / n
        has = np.flatnonzero(k.any(0)); m = np.interp(np.arange(len(m)), has, m[has]); m = m if m[-1] > m[0] else -m; cut = [0] + [int(np.searchsorted(np.maximum.accumulate(m), t)) for t in range(int(np.floor(m[0])) + 1, int(np.floor(m[-1])) + 1)] + [len(m)]; cut = np.unique(cut); parts = []
        for a, b in zip(cut[:-1], cut[1:]):
            l, h = max(0, a - 24), min(len(m), b + 24); r = np.flatnonzero(g['ok'][:, l:h].any(1))
            if not len(r): continue
            u, d = max(0, r[0] - 2), r[-1] + 3; q = dict(g); q.update({v: g[v][u:d, l:h].copy() for v in ('P', 'ok', 't', 'psi')}); q['r0'] = g['r0'] + u; q['c0'] = g['c0'] + l; q['core'] = (a - l, b - l); parts.append(q)      # rows of this turn only: in a tilted grid the band is a narrow diagonal
        grids = parts; del g
    else:
        votes = []
        for a, b in zip(grids[:-1], grids[1:]):
            if b['w'] != a['w'] + 1: continue
            def ends(g):
                q = g['ok']; f = [np.nanmean(np.where(q[:, s, None], g['P'][:, s], np.nan), axis=1) for s in (slice(0, 3), slice(-3, None))]; return [x[np.isfinite(x).all(1)] for x in f]
            with np.errstate(all='ignore'):
                import warnings; warnings.simplefilter('ignore'); (af, al), (bf, bl) = ends(a), ends(b)
            from scipy.spatial import cKDTree
            near = lambda p, q: np.median(cKDTree(q).query(p)[0]) if len(p) and len(q) else np.inf
            d = np.sign(np.polyfit(np.arange(a['t'].shape[1]), np.nanmedian(np.where(a['ok'], a['t'], np.nan), 0), 1)[0]) if np.isfinite(np.nanmedian(np.where(a['ok'], a['t'], np.nan), 0)).all() else 0
            if d: votes.append(d if near(al, bf) < near(af, bl) else -d)
        hand = 1. if np.sum(votes) >= 0 else -1.; start = []
        for g in grids: g['psi'] = hand * g['t']; m = np.nanmedian(np.where(g['ok'], g['psi'], np.nan), 0); g['start'] = np.nanpercentile(m, 1); start.append(np.exp(1j * TAU * g['start']))
        seam = np.angle(np.sum(start)) / TAU % 1
        for g in grids: g['psi'] += np.rint(g['w'] + seam - g['start'])
    # denser nodes for look-ups, one global table
    T = dict(pos=[], nor=[], psi=[], grid=[], row=[], col=[])
    for i, g in enumerate(grids):
        P, ok, psi = g['P'], g['ok'], g['psi']; f = max(1, int(round(g['step'] / node_step))); g['f'] = f
        if min(P.shape[:2]) < 2: g['N'] = np.zeros_like(P); continue
        n = np.cross(np.gradient(P, axis=1), np.gradient(P, axis=0)); n /= np.maximum(np.linalg.norm(n, axis=-1, keepdims=True), 1e-9); c = axis(P[..., 2]); s = np.sign(np.sum((n[..., 0] * (P[..., 0] - c[..., 0]) + n[..., 1] * (P[..., 1] - c[..., 1]))[ok])) or 1.; n *= s; g['N'] = n.astype(np.float32); g['nsign'] = s
        # normals at mask borders mix invalid cells: take them from the nearest interior cell
        core = ni.binary_erosion(ok, np.ones((3, 3)), border_value=1)
        if core.any() and not core.all(): _, ij = ni.distance_transform_edt(~core, return_indices=True); n = np.where(core[..., None], n, n[ij[0], ij[1]]); g['N'] = n.astype(np.float32)
        v = ok[:-1, :-1] & ok[1:, :-1] & ok[:-1, 1:] & ok[1:, 1:] if f > 1 else ok
        r, c_ = np.nonzero(v)
        for a in range(f):
            for b in range(f):
                u, w_ = a / f, b / f; mix = (lambda A: A[r, c_]) if a == b == 0 else (lambda A: (A[r, c_].T * (1 - u) * (1 - w_) + A[r + 1, c_].T * u * (1 - w_) + A[r, c_ + 1].T * (1 - u) * w_ + A[r + 1, c_ + 1].T * u * w_).T)
                m = mix(n); T['pos'].append(mix(P)[:, ::-1]); T['nor'].append((m / np.maximum(np.linalg.norm(m, axis=1, keepdims=True), 1e-9))[:, ::-1]); T['psi'].append(mix(psi)); T['grid'].append(np.full(len(r), i, np.int32)); T['row'].append(r + u); T['col'].append(c_ + w_)
    T = {k: np.concatenate(v).astype(np.int32 if k == 'grid' else np.float32) for k, v in T.items()}; return dict(grids=grids, axis=axis, hand=hand, wide=wide, z=(z0, z1), **T)


def angle(fit, x):
    """angle/2pi (with the hand of the spiral) of points z, y, x"""
    c = fit['axis'](x[:, 0]); return (fit['hand'] * np.arctan2(x[:, 1] - c[:, 1], x[:, 2] - c[:, 0]) / TAU).astype(np.float32)
