"""The two rulers. Both were fixed before the method was tuned, and neither ever looks at a method's own score.

A block is a cube of CT with (a) the sheets to be corrected and (b) published meshes of the same place, the reference.
Everything is in voxels of the block, zyx. The same vertices are judged before and after; which reference winding a vertex
belongs to is decided once, on the input.

Ruler 1, published meshes
  dist      distance from a vertex to the reference of ITS winding (the local majority under the input: 31x31 vertices, 80 % pure)
  switch    the vertex is closer to another winding than to its own by more than 1 voxel, and within 8 voxels of it
  trusted   the same, only where the reference can judge: it rides an air-to-papyrus step in the CT, and no other reference
            sheet is within 8 voxels of it
  on other  trusted, and the vertex sits on the other sheet: within 3.5 voxels of it and more than 3 voxels farther from its own
  air       mean CT over the 3 voxels just inside the surface is under the Otsu threshold of the block

Ruler 2, hand-guided fibres (VC3D line annotations on the 2.4 um scans)
  A horizontal fibre lies in the writing layer, so a sheet that follows the papyrus keeps a constant height to it.
  A piece of fibre belongs to a sheet if it runs beside the input for 40 voxels or more and 60 % of it is within 4 voxels.
  Then all of its points within 14 voxels of the input are judged: |height - median height|.
"""
import json, os, sys
import numpy as np
from scipy import ndimage as ni
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import kernel, snap

BINS = np.r_[np.arange(0, 8.01, 0.1), 99]


def otsu(a):
    h = np.bincount(a.ravel(), minlength=256).astype(float)
    h[0] = 0
    p = h / h.sum()
    w, m = np.cumsum(p), np.cumsum(p * np.arange(256))
    return float(np.argmax((m[-1] * w - m) ** 2 / np.maximum(w * (1 - w), 1e-12)))


def grid_step(P, ok):
    s = np.nanmedian(np.linalg.norm(np.diff(np.where(ok[..., None], P, np.nan), axis=0), axis=-1))
    return float(s) if np.isfinite(s) else 20.0


class Block:
    """folder with ct.npy (uint8 cube), geo.npz (L* = input sheets, G* = reference meshes, NaN where invalid) and info.json"""

    def __init__(self, folder):
        self.info = json.load(open(f"{folder}/info.json"))
        self.ct = np.load(f"{folder}/ct.npy")
        self.n, self.thr = self.info["n"], otsu(self.ct[::3, ::3, ::3])
        g = np.load(f"{folder}/geo.npz")
        load = lambda k: (np.nan_to_num(g[k]).astype(np.float32), np.isfinite(g[k][..., 0]))
        self.sheets = [load(f"L{i}") for i in range(len(self.info["leaf_cm2"]))]
        self.meshes = [load(f"G{i}") for i in range(len(self.info["gt"]))]
        self.w = [w for w, _ in self.info["gt"]]
        if self.meshes:
            self._reference()
            self._trust()

    def _reference(self):
        X, W, NN = [], [], []
        for (Z, ok), w in zip(self.meshes, self.w):
            Q, v = snap.refine(Z, ok, max(1, int(round(grid_step(Z, ok) / 2.0))))
            N = snap.normals(Q, v, 3.0)
            m = v & ((Q > 3) & (Q < self.n - 4)).all(-1)
            if m.sum() >= 20:
                X.append(Q[m]), NN.append(N[m]), W.append(np.full(m.sum(), w))
        self.X, self.N, self.W = np.concatenate(X), np.concatenate(NN), np.concatenate(W)
        if self.info["scroll"] not in ("PHerc0139", "PHerc0172"):    # there the ids are windings; elsewhere they are running numbers
            self._merge_doubles()
        self.u = np.unique(self.W)
        self.T = {w: (cKDTree(self.X[self.W == w]), self.X[self.W == w], self.N[self.W == w]) for w in self.u}
        self.all = cKDTree(self.X)

    def _merge_doubles(self):
        """two meshes that cover the same sheet are one sheet"""
        u = np.unique(self.W)
        T, root = {w: cKDTree(self.X[self.W == w]) for w in u}, {w: w for w in u}

        def find(a):
            while root[a] != a:
                a = root[a]
            return a
        for a in u:
            for b in u:
                if a < b:
                    d, _ = T[b].query(T[a].data[::4], distance_upper_bound=6)
                    k = np.isfinite(d)
                    if k.sum() > 25 and (d[k] < 3).mean() > 0.7:
                        root[find(b)] = find(a)
        self.W = np.array([find(w) for w in u])[np.searchsorted(u, self.W)]

    def _trust(self):
        k = np.arange(-8, 9).astype(np.float32)
        T = np.concatenate([kernel.sample(self.ct, self.X[a:a + 50000, None] + k[:, None] * self.N[a:a + 50000, None])
                            for a in range(0, len(self.X), 50000)])
        lo, hi = np.percentile(T[::11], [10, 90])
        T, c = np.clip((T - lo) / (hi - lo), 0, 1.3), 8
        up = np.max([T[:, c + j:c + j + 4].mean(1) - T[:, c + j - 3:c + j].mean(1) for j in range(-2, 3)], 0)
        dn = np.max([T[:, c + j - 3:c + j + 1].mean(1) - T[:, c + j + 1:c + j + 4].mean(1) for j in range(-2, 3)], 0)
        o = np.zeros(len(self.X), bool)
        for w in self.u:
            i = self.W == w
            o[i] = (up if T[i][:, c + 2:].mean() > T[i][:, :c - 1].mean() else dn)[i] >= 0.3
        self.on_face = float(o.mean())
        for w in self.u:
            i = np.flatnonzero(self.W == w)
            lo, hi = self.X[i].min(0) - 8, self.X[i].max(0) + 8
            j = np.flatnonzero((self.W != w) & ((self.X >= lo) & (self.X <= hi)).all(1))
            if len(j):
                o[i] &= ~np.isfinite(cKDTree(self.X[j]).query(self.X[i], distance_upper_bound=8)[0])
        self.trusted = {w: o[self.W == w] for w in self.u}

    def own(self, P, v):
        """winding of the reference that each vertex of the input belongs to; 0 = not judged"""
        lab = np.zeros(v.shape, int)
        d, i = self.all.query(P[v], distance_upper_bound=8)
        r = np.where(np.isfinite(d), self.W[np.minimum(i, len(self.W) - 1)], 0)
        lab[v] = r
        u = [w for w in np.unique(r) if w]
        if not u:
            return lab
        C = np.stack([ni.uniform_filter((lab == w).astype(np.float32), 31, mode="constant") for w in u])
        t = C.sum(0)
        return np.where(v & (C.max(0) >= 0.8 * t) & (t > 0.05), np.array(u)[C.argmax(0)], 0)

    def air(self, X, N):
        return np.mean([kernel.sample(self.ct, X + k * N) for k in (0.5, 1.5, 2.5)], 0) < self.thr

    def _against(self, x, own):
        """per vertex: distance to its own winding, the same straight-line, distance to any other winding, reference trusted"""
        n = len(x)
        d_own, line, other, tru = np.full(n, 20, np.float32), np.full(n, 20, np.float32), np.full(n, 20, np.float32), np.zeros(n, bool)
        for w in np.unique(own):
            j = np.flatnonzero(own == w)
            T, TX, TN = self.T[w]
            d, i = T.query(x[j], distance_upper_bound=20)
            g = np.isfinite(d)
            line[j] = np.minimum(d, 20)
            r = x[j[g]] - TX[i[g]]
            h = np.abs((r * TN[i[g]]).sum(1))
            lateral = np.sqrt(np.maximum((r**2).sum(1) - h**2, 0))
            d_own[j[g]] = np.where(lateral < 2.5, h, np.sqrt((r**2).sum(1)))
            tru[j[g]] = self.trusted[w][i[g]]
        near = line > 2.5
        if near.any():
            d, i = self.all.query(x[near], k=16, distance_upper_bound=20)
            w = np.r_[self.W, -1][i]
            other[near] = np.minimum(np.where((w != own[near][:, None]) & (w >= 0), d, 20).min(1), 20)
        return d_own, line, other, tru

    def judge(self, P, v, N, own, Q, vq, Nq):
        """P, v, N: input vertices, valid, normals into the papyrus. Q, vq, Nq: the same after. -> counts that can be added up"""
        inside = ((P > 6) & (P < self.n - 7)).all(-1)
        every2 = np.zeros(v.shape, bool)
        every2[::2, ::2] = True
        inside &= every2
        z, zq = v & inside, vq & inside
        ab, aa = self.air(P[z], N[z]), self.air(Q[zq], Nq[zq])
        R = dict(air_before=int(ab.sum()), n_before=int(z.sum()), air_after=int(aa.sum()), n_after=int(zq.sum()))
        if not self.meshes:
            return R
        m = (own > 0) & z
        o, alive = own[m], vq[m]
        d0, l0, o0, tru = self._against(P[m], o)
        d1, l1, o1, _ = self._against(Q[m], o)
        J = d0 < 10
        T = J & tru
        s0, s1 = (o0 < l0 - 1) & (o0 < 8), (o1 < l1 - 1) & (o1 < 8) & alive
        e0, e1 = (o0 <= 3.5) & (l0 > o0 + 3), (o1 <= 3.5) & (l1 > o1 + 3) & alive
        H = lambda d, k: np.histogram(d[k], BINS)[0].tolist()
        R.update(judged=int(J.sum()), judged_kept=int((J & alive).sum()), trusted=int(T.sum()),
                 dist_before=H(d0, J), dist_before_kept=H(d0, J & alive), dist_after=H(d1, J & alive),
                 switch_before=int((s0 & J).sum()), switch_after=int((s1 & J).sum()), switch_new=int((s1 & ~s0 & J).sum()),
                 trusted_before=int((s0 & T).sum()), trusted_after=int((s1 & T).sum()), trusted_new=int((s1 & ~s0 & T).sum()),
                 other_before=int((e0 & T).sum()), other_after=int((e1 & T).sum()), other_new=int((e1 & ~e0 & T).sum()))
        return R


# ---- fibres -------------------------------------------------------------------------------------------------------

def fibres_in(block, lines):
    """lines: (name, 'H'|'V', points zyx in voxels of the block's level, whole scroll) -> pieces inside the block, a point every 2 voxels"""
    out = []
    for name, hv, p in lines:
        q = p - np.array(block.info["o"])
        i = np.flatnonzero(((q > 8) & (q < block.n - 9)).all(1))
        if len(i) < 20:
            continue
        for r in np.split(i, np.flatnonzero(np.diff(i) > 1) + 1):
            if len(r) >= 20:
                s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(q[r], axis=0), axis=1))]
                t = np.arange(0, s[-1], 2.0)
                out.append((name, hv, np.stack([np.interp(t, s, q[r][:, k]) for k in range(3)], 1).astype(np.float32)))
    return out


def height(P, N, f):
    """signed height of the points f over the sheet with vertices P and normals N; NaN beside it"""
    d, i = cKDTree(P).query(f, k=4, distance_upper_bound=26)
    g = np.isfinite(d)
    i = np.where(g, i, 0)
    r = f[:, None] - P[i]
    h = (r * N[i]).sum(-1)
    lateral = np.where(g, np.sqrt(np.maximum((r**2).sum(-1) - h**2, 0)), 99)
    j, k = lateral.argmin(1), np.arange(len(f))
    return np.where(lateral[k, j] < 3.5, h[k, j], np.nan)


def fibre_runs(P, v, N, pieces):
    """pieces of fibre that belong to the input sheet -> (name, hv, points, height before)"""
    out = []
    for name, hv, f in pieces:
        h = height(P[v], N[v], f)
        i = np.flatnonzero(np.isfinite(h) & (np.abs(h) < 14))
        if len(i) < 20:
            continue
        for r in np.split(i, np.flatnonzero(np.diff(i) > 4) + 1):
            if len(r) >= 20 and (np.abs(h[r] - 1.5) <= 4).mean() >= 0.6:
                out.append((name, hv, f[r], h[r]))
    return out


# ---- adding up ----------------------------------------------------------------------------------------------------

def add(rows):
    """sum of counts over sheets and blocks"""
    o = {}
    for r in rows:
        for k, x in r.items():
            o[k] = (np.array(x) + o.get(k, 0)).tolist()
    return o


def quantile(h, q):
    c = np.cumsum(h) / max(1, sum(h))
    return float(np.interp(q, np.r_[0, c], np.arange(len(h) + 1) * 0.1))


def within(h, d):
    return float(sum(h[:int(round(d * 10))]) / max(1, sum(h)))
