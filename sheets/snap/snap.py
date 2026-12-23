#!/usr/bin/env python3
"""sheet-snap: seat a tifxyz surface on the writing face of the papyrus in the CT, fold by fold, without changing winding.

    python snap.py SHEET.tifxyz VOLUME.zarr OUT.tifxyz

See README.md for what it does, what it was measured on and where it fails.
"""
from __future__ import annotations
import argparse, dataclasses, json, os, sys, time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import kernel, vcio

UNIT = 9.4  # um. One step along the normal. Every length below is in these units, so the voxel size of the scan does not matter.


@dataclasses.dataclass
class Params:
    """Set on tuning blocks of PHerc0139, PHercParis4 and PHerc1451 (see bench/), then frozen."""
    step: float = 3.33      # grid step of the output, units
    reach: int = 12         # farthest move tried along the normal
    base: float = 8.0       # width of the smoothing that gives the normals
    inside: int = 3         # a face is paper over inside+1 samples ...
    outside: int = 3        # ... with air over this many samples in front of it
    slope1: float = 0.02    # cost of a slope between neighbours: slope1*k + slope2*k^2, at most max_step per cell
    slope2: float = 0.30
    max_step: int = 2
    free: float = 2.0       # moves up to here cost nothing; beyond, `stay` per unit
    stay: float = 0.20
    tilt: float = 0.04      # when the writing layer has come off the sheet, prefer the outer of the two faces
    over: float = 3.0       # cost of settling on a face after passing over another one
    over_min: float = 0.25  # faces weaker than this do not count as passed over
    over_gap: int = 3
    over_hole: float = 0.12  # a vertex that did pass over a face stronger than this is not trusted: it becomes a hole
    iters: int = 6
    depth: float = 1.3      # where the output lies: this far inside the face (middle of the writing layer)


# ---- grid helpers -------------------------------------------------------------------------------------------------

def refine(P, ok, f):
    """bilinear refinement of a grid by the integer factor f; a new vertex needs all the corners it is made of"""
    if f <= 1:
        return P.astype(np.float32), ok.copy()
    h, w = ok.shape
    Y, X = np.arange((h - 1) * f + 1) / f, np.arange((w - 1) * f + 1) / f
    y, x = np.minimum(Y.astype(int), h - 2), np.minimum(X.astype(int), w - 2)
    v, u = (Y - y)[:, None], (X - x)[None]
    Q, good = 0, True
    for a, b, k in ((y, x, (1 - v) * (1 - u)), (y, x + 1, (1 - v) * u), (y + 1, x, v * (1 - u)), (y + 1, x + 1, v * u)):
        q = np.ix_(a, b)
        Q = Q + np.where(ok[q][..., None], P[q], 0) * k[..., None]
        good = good & (ok[q] | (k < 1e-6))
    return Q.astype(np.float32), good


def _gauss(A, s, axis):
    r = int(3 * s + 0.5)
    k = np.exp(-0.5 * (np.arange(-r, r + 1) / s) ** 2)
    k = (k / k.sum()).astype(np.float32)
    A = np.moveaxis(A, axis, 0)
    n, out = len(A), np.zeros_like(A)
    for i, q in zip(range(-r, r + 1), k):
        a, b = max(0, -i), min(n, n - i)
        if b > a:
            out[a:b] += q * A[a + i:b + i]
    return np.moveaxis(out, 0, axis)


def smooth(A, ok, s):
    """gaussian mean over the valid cells only"""
    if s <= 0:
        return A
    m = ok.astype(np.float32)
    W = np.maximum(_gauss(_gauss(m, s, 0), s, 1), 1e-6)
    x = (1,) * (A.ndim - 2)
    return _gauss(_gauss((A * m.reshape(m.shape + x)).astype(np.float32), s, 0), s, 1) / W.reshape(W.shape + x)


def normals(P, ok, s):
    Q = smooth(P, ok, s)
    n = np.cross(np.gradient(Q, axis=0), np.gradient(Q, axis=1))
    return (n / (np.linalg.norm(n, axis=-1, keepdims=True) + 1e-9)).astype(np.float32)


def ties(ok):
    return ok[:, 1:] & ok[:, :-1], ok[1:] & ok[:-1]


# ---- the volume around the sheet ----------------------------------------------------------------------------------

def straighten(read, P, ok, N, offs, tile=96, threads=2):
    """CT sampled at P + d * N for every d in offs -> uint8 (h, w, len(offs)). `read(lo, hi)` gives a zyx box. One tile of the grid at a time."""
    h, w = ok.shape
    S = np.zeros((h, w, len(offs)), np.uint8)
    r = float(np.abs(offs).max()) + 2
    for i in range(0, h, tile):
        for j in range(0, w, tile):
            s = np.s_[i:i + tile, j:j + tile]
            m = ok[s]
            if not m.any():
                continue
            p, n = P[s][m], N[s][m]
            lo, hi = np.floor(p.min(0) - r).astype(int), np.ceil(p.max(0) + r).astype(int) + 1
            S[s][m] = np.rint(kernel.sample(read(lo, hi), (p - lo)[:, None] + offs[:, None] * n[:, None], threads)).astype(np.uint8)
    return S


# ---- where is the writing face ------------------------------------------------------------------------------------

def paper_levels(S, ok):
    """grey level of air and of papyrus around this sheet"""
    lo, hi = np.percentile(S[ok][::7], [10, 90])
    return float(lo), float(max(hi, lo + 8))


def _run(t, a, b):
    """mean of t over the samples a..b relative to each sample, clamped at the ends"""
    i = np.arange(t.shape[-1])
    return sum(t[..., np.clip(i + k, 0, len(i) - 1)] for k in range(a, b + 1)) / (b - a + 1)


def face_score(S, ok, levels, p):
    """1 = clean step from air to papyrus at this sample, 0 = no step, negative = papyrus in front, air behind"""
    t = smooth(np.clip((S.astype(np.float32) - levels[0]) / (levels[1] - levels[0]), 0, 1.3), ok, 0.7)
    return _run(t, 0, p.inside) - _run(t, -p.outside, -1)


def passed_over(F, c, weakest, gap):
    """strongest face strictly between the input position (sample c) and each sample"""
    m, X, L = np.maximum(F - weakest, 0), np.zeros_like(F), F.shape[-1]
    up = np.maximum.accumulate(m[..., c - 1:], -1)
    dn = np.maximum.accumulate(m[..., :c + 2][..., ::-1], -1)
    for d in range(gap + 1, L - c):
        X[..., c + d] = up[..., d - gap]
    for d in range(gap + 1, c + 1):
        X[..., c - d] = dn[..., d - gap]
    return X


def place(S, ok, c, p, levels):
    """-> move of every vertex along its normal (units), face score there, margin to the best different answer,
    and whether the move passed over another face"""
    F = face_score(S, ok, levels, p)
    X = passed_over(F, c, p.over_min, p.over_gap)
    X0 = passed_over(F, c, p.over_hole, p.over_gap)
    w = slice(c - p.reach, c + p.reach + 1)
    F, X, X0, d = F[..., w], X[..., w], X0[..., w], np.arange(-p.reach, p.reach + 1, dtype=np.float32)
    U = -F + p.stay * np.maximum(np.abs(d) - p.free, 0) + p.tilt * d + p.over * X
    U = np.where(ok[..., None], U, 0).astype(np.float32)
    k = np.arange(p.max_step + 1)
    l, M = kernel.solve(U, *ties(ok), p.slope1 * k + p.slope2 * k**2, p.iters)
    at = lambda A, i: np.take_along_axis(A, i[..., None], -1)[..., 0]
    far = np.where(np.abs(np.arange(len(d)) - l[..., None]) >= 3, M, 1e9).min(-1) - at(M, l)
    # below one sample: parabola through the face score around the chosen label
    i = np.clip(l, 1, len(d) - 2)
    a, b, e = at(F, i - 1), at(F, i), at(F, i + 1)
    q = a - 2 * b + e
    sub = np.where((q < -1e-3) & (i == l), np.clip(0.5 * (a - e) / np.where(q < -1e-3, q, -1), -0.5, 0.5), 0)
    over = np.pad(ok & (at(X0, l) > 0), 1)
    over = np.max([over[1 + a:over.shape[0] - 1 + a, 1 + b:over.shape[1] - 1 + b] for a in (-1, 0, 1) for b in (-1, 0, 1)], 0)
    return np.where(ok, d[l] + sub, 0).astype(np.float32), np.where(ok, at(F, l), 0), np.where(ok, np.minimum(far, 2), 0), over


def outward(S, ok, c):
    """the input rides the writing face, so the papyrus is on one side of it. True if the normal must be flipped"""
    k = np.mean(S[ok], 0, dtype=np.float64)
    return bool(k[c + 2:c + 9].mean() < k[c - 8:c - 1].mean())


# ---- confidence ---------------------------------------------------------------------------------------------------

# logistic fit on hand-guided fibres of the tuning blocks: P(the surface passes within 19 um of the writing layer)
CONF = (-1.37, 3.75, -0.33, -0.10, 1.13)


def confidence(face, margin, ok):
    m = np.minimum(margin, 1.5)
    x = CONF[0] + CONF[1] * face + CONF[2] * smooth(face, ok, 2.0) + CONF[3] * m + CONF[4] * smooth(m, ok, 2.0)
    return np.where(ok, 1 / (1 + np.exp(-x)), 0).astype(np.float32)


# ---- the whole job ------------------------------------------------------------------------------------------------

@dataclasses.dataclass
class Result:
    P: np.ndarray           # (h, w, 3) zyx in the voxels of the level that was read
    ok: np.ndarray          # vertices delivered
    asked: np.ndarray       # vertices of the input
    shift: np.ndarray       # signed move along the normal, um; positive = into the papyrus
    conf: np.ndarray        # 0..1
    air: tuple              # share of vertices in air before and after
    step: float             # grid step in voxels of that level


def snap(read, P, ok, um, p=Params(), hole=0.5, threads=2, log=lambda *_: None):
    """P (h, w, 3) zyx in voxels of size `um`; read(lo, hi) -> uint8 box of the same volume"""
    u = UNIT / um
    if min(ok.shape) < 2 or not (ok[1:, 1:] & ok[:-1, 1:] & ok[1:, :-1] & ok[:-1, :-1]).any():
        raise ValueError("the surface has no complete cell")
    e = np.concatenate([np.linalg.norm(np.diff(P, axis=a), axis=-1)[t] for a, t in ((1, ties(ok)[0]), (0, ties(ok)[1]))])
    f = max(1, int(round(float(np.median(e)) / (p.step * u))))
    P, ok = refine(P, ok, f)
    step = float(np.median(e)) / f
    N = normals(P, ok, p.base * u / step)
    c = p.reach + 10
    offs = (np.arange(-c, c + 1) * u).astype(np.float32)
    t = time.time()
    S = straighten(read, P, ok, N, offs, threads=threads)
    log(f"grid {ok.shape[0]}x{ok.shape[1]}, step {step:.1f} voxels; CT read and straightened in {time.time() - t:.1f} s")
    if outward(S, ok, c):
        S, N = S[..., ::-1], -N
    lv = paper_levels(S, ok)
    t = time.time()
    d, face, margin, over = place(S, ok, c, p, lv)
    conf = confidence(face, margin, ok)
    w = np.maximum(conf, 0.02) ** 2
    d = np.where(ok, smooth(d * w, ok, 0.6) / np.maximum(smooth(w, ok, 0.6), 1e-9), 0)
    log(f"solved in {time.time() - t:.1f} s; air {lv[0]:.0f}, papyrus {lv[1]:.0f}")
    z = np.where(ok, d + p.depth, 0).astype(np.float32)
    grey = lambda z: (np.mean([_at(S, c + z + k) for k in (0.5, 1.5, 2.5)], 0) - lv[0]) / (lv[1] - lv[0])
    air = lambda z: float((grey(z) < 0.5)[ok].mean())
    conf = np.where(smooth(grey(z), ok, 1.0) < 0.3, np.minimum(conf, 0.1), conf)       # nothing there but air
    keep = ok & (smooth(conf, ok, 1.0) >= hole) & ~(over & (hole > 0))
    conf = np.where(over, np.minimum(conf, 0.1), conf)
    return Result(P + (z * u)[..., None] * N, keep, ok, z * UNIT, conf, (air(0 * z), air(z)), step)


def _at(S, z):
    """linear interpolation along the normal"""
    z = np.clip(z, 0, S.shape[-1] - 1.001)
    i = z.astype(int)
    a = np.take_along_axis(S, i[..., None], -1)[..., 0].astype(np.float32)
    b = np.take_along_axis(S, i[..., None] + 1, -1)[..., 0]
    return a + (z - i) * (b - a)


def main(argv=None):
    a = argparse.ArgumentParser(description="Seat a tifxyz surface on the writing face of the papyrus, following its folds, without changing winding.")
    a.add_argument("sheet", help="input tifxyz folder, in voxels of level 0 of the volume (or see --sheet-level)")
    a.add_argument("volume", help="OME-Zarr of the CT, uint8: folder, https:// or s3://")
    a.add_argument("out", help="output tifxyz folder")
    a.add_argument("--voxel-um", type=float, help="voxel size of level 0 (default: from the metadata or the name of the volume)")
    a.add_argument("--level", type=int, help="level to read (default: the one closest to 9.4 um)")
    a.add_argument("--sheet-level", type=int, default=0, help="level whose voxels the input is written in")
    a.add_argument("--hole", type=float, default=0.5, help="vertices with less confidence than this are left out; 0 keeps all, marked in confidence.tif")
    a.add_argument("--depth-um", type=float, default=Params.depth * UNIT, help="how far inside the face the output lies")
    a.add_argument("--reach-um", type=float, default=Params.reach * UNIT, help="farthest move tried")
    a.add_argument("--threads", type=int, default=2)
    a = a.parse_args(argv)
    t0 = time.time()
    um0 = a.voxel_um or vcio.voxel_um(a.volume)
    if not um0:
        raise SystemExit("snap: voxel size not found in the volume; give --voxel-um")
    level = a.level if a.level is not None else max(0, int(round(np.log2(UNIT / um0))))
    P, ok, meta = vcio.read_tifxyz(a.sheet)
    ct = vcio.Level(a.volume, level)
    if ct.dtype != np.uint8:
        raise SystemExit(f"snap: expected a uint8 volume, got {ct.dtype}")
    to = lambda X, s, d: (X + 0.5) * 2.0 ** (s - d) - 0.5          # voxel centres of level s -> level d
    say = lambda m: print("snap:", m, file=sys.stderr, flush=True)
    say(f"{int(ok.sum())} vertices; reading level {level} ({um0 * 2**level:.2f} um)")
    r = snap(ct.read, to(P, a.sheet_level, level).astype(np.float32), ok, um0 * 2**level,
             Params(depth=a.depth_um / UNIT, reach=int(np.clip(round(a.reach_um / UNIT), 3, 31))), a.hole, a.threads, say)
    k = 2.0 ** (level - a.sheet_level)
    rep = dict(volume=a.volume, level=level, voxel_um=um0 * 2**level, vertices=int(r.asked.sum()), kept=round(float(r.ok.sum() / r.asked.sum()), 4),
               in_air_before=round(r.air[0], 4), in_air_after=round(r.air[1], 4), median_abs_shift_um=round(float(np.median(np.abs(r.shift[r.asked]))), 1),
               mean_confidence=round(float(r.conf[r.asked].mean()), 3), seconds=round(time.time() - t0, 1), read_mb=round(ct.bytes / 2**20))
    vcio.write_tifxyz(a.out, to(r.P, level, a.sheet_level), r.ok, r.step * k, {**meta, "snap": rep},
                      {"confidence": np.rint(r.conf * 255).astype(np.uint8), "shift_um": r.shift.astype(np.float32)})
    say(json.dumps(rep))


if __name__ == "__main__":
    main()
