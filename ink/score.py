"""How much an ink map looks like writing: strokes of pen width, letters of plausible size, and rows that run along the horizontal
fibres. Used to sort many sheets; it is not a detector of truth, and a high score is only an invitation to look."""
import numpy as np
from scipy import ndimage as ni

PX = 0.075                                     # mm per pixel of the working image


def small(a, um, mask=None):
    """Area average to PX mm per pixel."""
    f = PX * 1000 / um; h, w = max(1, int(a.shape[0] / f)), max(1, int(a.shape[1] / f)); m = np.ones(a.shape, np.float32) if mask is None else mask.astype(np.float32)
    s = max(f / 2.355, 0); q = ni.gaussian_filter(m, s); b = ni.gaussian_filter(a.astype(np.float32) * m, s) / np.maximum(q, 1e-3)
    y = ((np.arange(h) + .5) * f).astype(int); x = ((np.arange(w) + .5) * f).astype(int); return b[y][:, x], q[y][:, x] > .5


def fibre_angle(A, mask, um):
    """Direction of the horizontal papyrus fibres (degrees from the image rows, positive = clockwise on screen) and how clearly they
    dominate the crossing ones (-1 vertical .. 1 horizontal), from the structure tensor of the layers just inside the sheet."""
    a, m = small(A.mean(0), um / 1.0, mask); a = a - ni.gaussian_filter(a, 1.0 / PX); m = ni.binary_erosion(m, iterations=6)
    if m.sum() < 400: return 0., 0.
    gy, gx = ni.gaussian_filter(a, 1.2, (1, 0)), ni.gaussian_filter(a, 1.2, (0, 1)); t = np.arctan2(gy, gx); e = (gy ** 2 + gx ** 2) * m
    along = (np.degrees(t) + 90 + 90) % 180 - 90                                        # orientation of the line, -90..90
    h, v = e[np.abs(along) < 30].sum(), e[np.abs(along) > 60].sum(); H = np.histogram(along, bins=61, range=(-30.5, 30.5), weights=e)[0]
    H = ni.gaussian_filter1d(H, 2); return float(np.argmax(H) - 30), float((h - v) / max(h + v, 1e-9))


def rows(z, m, ang):
    """Row contrast of a map at an angle: weighted variance of the row profile, and the same after sliding vertical strips at random."""
    sh = np.tan(np.radians(ang)); h, w = z.shape; X = np.arange(w); col = np.round((X - w / 2) * sh).astype(int); Y = np.arange(h)[:, None]
    yy = Y + col[None]; ok = (yy >= 0) & (yy < h); yy = np.clip(yy, 0, h - 1); return np.where(ok, z[yy, X], 0), ok & m[yy, X]


def row_power(z, m, k):
    """Strips of k columns -> [strips, rows] sums and weights."""
    w = z.shape[1] // k * k; return (z * m)[:, :w].reshape(len(z), -1, k).sum(2).T, m[:, :w].reshape(len(z), -1, k).sum(2).T.astype(float)


def profile_var(S, W, lag):
    """Variance across height of the mean of all strips, each strip slid by its own lag (circular)."""
    h = S.shape[1]; i = (np.arange(h)[None] + lag[:, None]) % h; r = np.arange(len(S))[:, None]; s, w = S[r, i].sum(0), W[r, i].sum(0); g = w > .25 * w.max()
    p = s[g] / w[g]; return ((p - np.average(p, weights=w[g])) ** 2 * w[g]).sum() / w[g].sum()


def writing(P, mask, um, A=None, base=None, seed=0):
    """-> dict. base: the same map read from the wrong face, used as the level this sheet gives without ink."""
    p, m = small(P, um, mask); r = dict(area_cm2=round(float(mask.sum()) * (um * 1e-4) ** 2, 3))
    if m.sum() < 1500: return {**r, 'score': 0.0}
    v = p[m]; lo = np.median(v); r['contrast'] = round(float(np.percentile(v, 98) - lo), 4)
    if base is not None: b, _ = small(base, um, mask); r['contrast_wrong_face'] = round(float(np.percentile(b[m], 98) - np.median(b[m])), 4)
    # strokes: connected ink of letter size (1.2 to 6 mm) and pen width (0.15 to 0.9 mm)
    t = lo + max(.12, .5 * (np.percentile(v, 99.5) - lo)); I = (p > t) & m; lb, n = ni.label(I, np.ones((3, 3))); D = ni.distance_transform_edt(I); k = 0; ink = 0
    for i, s in enumerate(ni.find_objects(lb), 1):
        o = lb[s] == i; hh, ww = o.shape[0] * PX, o.shape[1] * PX; a = o.sum() * PX ** 2; q = 2 * D[s][o].max() * PX
        if max(hh, ww) >= 1.0 and hh <= 6 and .15 <= q <= 1.1 and .15 < a < 9: k += min(4, max(1, ww / 3)); ink += a
    r['letters_cm2'] = round(k / r['area_cm2'], 3); r['ink_fraction'] = round(float(I.sum() / m.sum()), 4)
    # rows along the horizontal fibres
    z = np.clip((p - lo) / max(np.percentile(v, 99) - lo, .05), 0, 1); z = ni.gaussian_filter(z, .4 / PX) * m; f, dom = fibre_angle(A, mask, um) if A is not None else (0., 0.)
    g = np.random.default_rng(seed); best = None; K = max(8, int(2.5 / PX)); z = z - z[m].mean()
    for a in np.arange(-9, 9.1, 1.5) + f:
        zz, mm = rows(z, m, a); S, W = row_power(zz, mm, K); keep = W.sum(1) > .3 * W.sum(1).max(); S, W = S[keep], W[keep]
        if len(S) < 2: continue
        o = profile_var(S, W, np.zeros(len(S), int))
        if best is None or o > best[0]: best = (o, a, S, W)
    if best is not None:
        o, a, S, W = best; h = S.shape[1]; null = [max(profile_var(S, W, g.integers(0, h, len(S))) for _ in range(5)) for _ in range(60)]      # 5: the angles that were tried
        r['row_z'] = round(float((o - np.mean(null)) / max(np.std(null), 1e-9)), 2); r['row_angle'] = round(float(a), 1)
    else: r['row_z'] = 0.; r['row_angle'] = 0.
    r['fibre_angle'] = f; r['fibre_horizontal'] = round(dom, 3)
    gain = r['contrast'] - (r.get('contrast_wrong_face') or 0) * .5
    r['score'] = round(float(max(gain, 0) * np.sqrt(max(r['letters_cm2'], 0)) * (1 + max(r['row_z'], 0) / 2)), 4)
    return r
