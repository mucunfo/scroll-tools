"""The spiral fit as a set of mesh nodes that know their winding.

psi = turns travelled along the spiral, a continuous number: +1 per 360 degrees around the scroll axis, whatever grid the
node came from.  psi - angle/2pi is an integer K, the winding in a gauge that only jumps where the angle wraps, so the end
of one published turn and the start of the next one are the same sheet for us (this is how the 360-degree closure enters).

What has to be the same in every band of a scroll (axis, hand of the spiral, where each column of a grid sits on the spiral)
is worked out once, on the whole fit: `Frame`.  `load` then takes the nodes of one band."""
import hashlib, json, os
import numpy as np
from scipy import ndimage as ni
from . import io

TAU = 2 * np.pi


class Axis:
    """scroll axis: x, y as a function of z"""
    def __init__(self, z, xy): o = np.argsort(z); self.z, self.xy = np.asarray(z, float)[o], np.asarray(xy, float)[o]
    def __call__(self, z): return np.stack([np.interp(z, self.z, self.xy[:, k]) for k in (0, 1)], -1)
    @staticmethod
    def load(path, scale=1.):
        j = json.load(open(path)); p = j['control_points'] if isinstance(j, dict) else j; return Axis([q['z'] * scale for q in p], [[q['x'] * scale, q['y'] * scale] for q in p])


def _angle(P, axis):
    c = axis(P[..., 2]); return np.arctan2(P[..., 1] - c[..., 1], P[..., 0] - c[..., 0])


def _around(q, c, bins=24):
    """share of the directions around c in which there is a point of q"""
    return (np.histogram(np.arctan2(q[:, 1] - c[1], q[:, 0] - c[0]), bins, (-np.pi, np.pi))[0] > 0).mean()


def _closed(grids, h=64):
    """for every slab of h slices the innermost turn that closes around its own centre: (z, centre x y, size)"""
    lo = min(P[ok][:, 2].min() for _, P, ok in grids); hi = max(P[ok][:, 2].max() for _, P, ok in grids); out = []
    for a in np.arange(lo, hi, h):
        for _, P, ok in grids:
            q = P[ok & (P[..., 2] >= a) & (P[..., 2] < a + h)]
            if len(q) < 24: continue
            l, u = q[:, :2].min(0), q[:, :2].max(0); c = (l + u) / 2
            if _around(q, c) > .95: out.append((a + h / 2, *c, max(u - l))); break
    return np.array(out).reshape(-1, 4), lo, hi


def _innermost_axis(grids):
    """centre of the innermost closed turns, small turns counting more, carried over slices where no turn closes.  It only has to lie inside the first turn."""
    C, lo, hi = _closed(grids)
    if len(C) < 1: raise SystemExit('restack: no turn of the fit closes around a centre, so the scroll axis is not known; pass --umbilicus')
    z = np.arange(lo, hi + 64, 64); d = np.abs(z[:, None] - C[None, :, 0]); near = np.maximum(128., np.sort(d, 1)[:, :1] + 64); w = np.exp(-(d / near) ** 2) / C[None, :, 3] ** 2; w /= w.sum(1, keepdims=True); return Axis(z, w @ C[:, 1:3])


def _small(folder, scale, rows):
    """a grid with at most `rows` of its rows, all columns; one coordinate at a time, so a one-grid fit stays cheap"""
    P = []
    for k in 'xyz': a = io.read_grid(f'{folder}/{k}.tif'); P.append(a[::max(1, -(-a.shape[0] // rows))].astype(np.float32)); shape = a.shape; del a
    P = np.stack(P, -1); ok = (P > 0).all(-1); return P * scale, ok, shape


class Frame:
    """what all bands share.  hand: +1 when the angle atan2(y, x) grows while the sheet is followed outwards, else -1"""
    def __init__(self, path, axis=None, hand=None, scale=1.):
        G = [(w, d) + _small(d, scale, 128 if w is None else 400) for w, d in io.fit_folders(path)]; G = [g for g in G if g[3].sum() > 8]
        if not G: raise SystemExit(f'restack: no node in {path}')
        self.path, self.scale, self.wide, given = path, scale, G[0][0] is None, axis is not None
        self.z = min(float(P[ok][:, 2].min()) for _, _, P, ok, _ in G), max(float(P[ok][:, 2].max()) for _, _, P, ok, _ in G)
        if axis is None:
            if self.wide: raise SystemExit('restack: a one-grid fit needs --umbilicus')
            axis = _innermost_axis([(w, P, ok) for w, _, P, ok, _ in G])
        self.axis = axis; C = {}
        for w, d, P, ok, shape in G:                        # angle of every column, in turns, followed along the columns
            e = np.where(ok, np.exp(1j * _angle(P, axis)), 0).sum(0); n = ok.sum(0); k = np.flatnonzero((n > 0) & (np.abs(e) > .3 * np.maximum(n, 1)))
            if len(k) < 2: continue
            m = np.unwrap(np.angle(e[k])) / TAU; s = np.linalg.norm(np.diff(P, axis=1), axis=-1)[ok[:, 1:] & ok[:, :-1]]
            C[d] = dict(w=w, ref=np.interp(np.arange(shape[1]), k, m), k=k, m=m, shape=shape, step=float(np.median(s)) if len(s) else None)
        if not C: raise SystemExit('restack: the fit does not go around the scroll axis; is --umbilicus in the voxels of the fit?')
        self.grids = C; self.vote, self.note = self._hand([(C[d], P, ok) for w, d, P, ok, _ in G if d in C]); self.hand = float(hand) if hand else 1. if self.vote > 0 else -1.
        if given and not self.wide: self._check([(w, P, ok) for w, _, P, ok, _ in G])
        self.extent = np.array([[min(P[ok][:, i].min() for _, _, P, ok, _ in G), max(P[ok][:, i].max() for _, _, P, ok, _ in G)] for i in range(3)], float)
        self.count = np.sum([np.histogram(P[ok][:, 2], np.arange(0, self.z[1] + 33, 32))[0] for _, _, P, ok, _ in G], 0)      # nodes per 32 slices, on the thinned grids
        if not hand and abs(self.vote) < .6:
            raise SystemExit(f'restack: which way does this spiral turn?  The fit does not say ({self.note}).\nLook at one slice and follow a sheet away from the centre: pass --hand 1 if the angle atan2(y, x) grows on the way, --hand -1 if it shrinks.\nWith reference segments at hand, bench/hand.py finds it.')
        if self.wide:
            g = next(iter(C.values())); g['shift'] = -np.floor((self.hand * g['ref']).min())
        else:
            st = {d: min(self.hand * g['m'][0], self.hand * g['m'][-1]) for d, g in C.items()}; full = [d for d, g in C.items() if np.ptp(g['m']) > .8] or list(C); self.seam = float(np.angle(np.sum([np.exp(1j * TAU * st[d]) for d in full])) / TAU % 1)
            for d, g in C.items(): g['shift'] = np.rint(g['w'] + self.seam - st[d])

    def _hand(self, G):
        """-> vote -1..1, how it was found"""
        if self.wide:
            g, P, ok = G[0]; c = self.axis(P[..., 2]); r = np.hypot(P[..., 0] - c[..., 0], P[..., 1] - c[..., 1]); n = ok.sum(0); k = n > 0; r = np.where(ok, r, 0).sum(0)[k] / n[k]; t = g['ref'][k]; turns = np.ptp(t); v = float(np.corrcoef(t, r)[0, 1]) if turns > 1 else 0.
            d = np.diff(t) * np.sign(t[-1] - t[0]); back = float(-d[d < 0].sum() / max(np.abs(d).sum(), 1e-9))
            if turns < 1 or abs(v) < .5 or back > .1: raise SystemExit(f'restack: seen from this axis the spiral makes {turns:.1f} turns, going back on {100 * back:.0f}% of its way: the axis is not inside the innermost turn.\nThe umbilicus must be in the voxels of the fit (published files are often in 2.4 um voxels, 4 times as many as a 9.6 um fit).')
            return v, f'radius against angle, correlation {v:.2f} over {turns:.0f} turns'
        V = []
        for g, P, ok in G:                                  # a turn cut from a spiral ends one sheet further out, or in, than it began
            if np.ptp(g['m']) < .8: continue
            a, b = g['k'][0], g['k'][-1]; c = self.axis(P[..., 2]); r = np.where(ok, np.hypot(P[..., 0] - c[..., 0], P[..., 1] - c[..., 1]), np.nan)
            with np.errstate(all='ignore'): d = np.array([np.nan if not (ok[i, a:a + 3].any() and ok[i, b - 2:b + 1].any()) else np.nanmean(r[i, b - 2:b + 1]) - np.nanmean(r[i, a:a + 3]) for i in range(len(P))])
            d = d[np.isfinite(d)]
            if len(d): V.append(np.sign(np.median(d)) * np.sign(g['m'][-1] - g['m'][0]))
        up, down = sum(x > 0 for x in V), sum(x < 0 for x in V); v = (up - down) / max(len(V), 1); return v if len(V) > 4 else 0., f'{up} turns end further out along a growing angle, {down} the other way'

    def _check(self, G):
        """an axis given by hand must lie inside the innermost turns"""
        C, _, _ = _closed(G); far = [np.hypot(*(self.axis(z) - (x, y))) > .5 * s for z, x, y, s in C]
        if len(far) and np.mean(far) > .3: raise SystemExit(f'restack: the axis lies outside the innermost closed turn in {100 * np.mean(far):.0f}% of the slices.\nThe umbilicus must be in the voxels of the fit (published files are often in 2.4 um voxels, 4 times as many as a 9.6 um fit).')

    def digest(self):
        """changes with anything that changes the numbers: mesh, axis, hand, scale"""
        h = hashlib.sha1(json.dumps([self.hand, self.scale, np.round(self.axis.z, 3).tolist(), np.round(self.axis.xy, 3).tolist()]).encode())
        for w, d in io.fit_folders(self.path):
            for k in 'xyz':
                with open(f'{d}/{k}.tif', 'rb') as f:
                    h.update(f'{w}{os.path.basename(d)}{k}'.encode())
                    for b in iter(lambda: f.read(1 << 22), b''): h.update(b)
        return h.hexdigest()


def load(frame, z0, z1, margin=60, node_step=10.):
    """nodes of one band -> dict(grids, axis, pos/nor (z, y, x), psi, grid, row, col).  Grids keep their own rows and columns, cropped to the band."""
    if not isinstance(frame, Frame): frame = Frame(frame)
    axis, hand, scale, grids = frame.axis, frame.hand, frame.scale, []
    for d, q in frame.grids.items():
        P, ok, r0, c0 = io.read_rows(d, (z0 - margin) / scale, (z1 + margin) / scale)
        if ok is None or ok.sum() < 9: continue
        meta = json.loads(io._get(f'{d}/meta.json') or b'{}'); P *= scale; ref = q['ref'][c0:c0 + P.shape[1]]; t = ref + ((_angle(P, axis) / TAU - ref + .5) % 1 - .5)
        grids.append(dict(w=q['w'], folder=d, meta=meta, shape=q['shape'], r0=r0, c0=c0, P=P, ok=ok, step=q['step'] or 1 / meta['scale'][0], psi=hand * t + q['shift']))
    if not grids: raise SystemExit(f'restack: the fit has no node in z {z0}..{z1}')
    if frame.wide:                                          # one part per turn, 24 columns of overlap on each side; only the core columns are written back
        g = grids[0]; k = g['ok']; q = frame.grids[g['folder']]; m = np.maximum.accumulate(hand * q['ref'][g['c0']:g['c0'] + k.shape[1]] * (1 if hand * (q['ref'][-1] - q['ref'][0]) > 0 else -1)); cut = np.unique([0] + [int(np.searchsorted(m, t)) for t in range(int(np.floor(m[0])) + 1, int(np.floor(m[-1])) + 1)] + [len(m)]); parts = []
        for a, b in zip(cut[:-1], cut[1:]):
            l, h = max(0, a - 24), min(len(m), b + 24); r = np.flatnonzero(k[:, l:h].any(1))
            if not len(r): continue
            u, d = max(0, r[0] - 2), r[-1] + 3; v = dict(g); v.update({n: g[n][u:d, l:h].copy() for n in ('P', 'ok', 'psi')}); v['r0'] = g['r0'] + u; v['c0'] = g['c0'] + l; v['core'] = (a - l, b - l); parts.append(v)      # rows of this turn only: in a tilted grid the band is a narrow diagonal
        grids = parts; del g, k
    # denser nodes for look-ups, one global table
    T = dict(pos=[], nor=[], psi=[], grid=[], row=[], col=[])
    for i, g in enumerate(grids):
        P, ok, psi = g['P'], g['ok'], g['psi']; f = max(1, int(round(g['step'] / node_step)))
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
    T = {k: np.concatenate(v).astype(np.int32 if k == 'grid' else np.float32) for k, v in T.items()}; return dict(grids=grids, axis=axis, hand=hand, wide=frame.wide, z=(z0, z1), **T)


def angle(fit, x):
    """angle/2pi (with the hand of the spiral) of points z, y, x"""
    c = fit['axis'](x[:, 0]); return (fit['hand'] * np.arctan2(x[:, 1] - c[:, 1], x[:, 2] - c[:, 0]) / TAU).astype(np.float32)
