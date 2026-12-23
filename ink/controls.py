"""The same model where no letter of this page can be: what it draws there is what it invents.

  wrong face    the stack read from the back of the sheet
  between       half a winding away from the sheet, in the gap or in the bulk of the papyrus
  shuffled      the right stack cut in columns of 0.3 mm that are put back in random order: same papyrus, no letters
  next winding  the neighbouring sheet: it may carry its own letters, but not these ones
"""
import numpy as np
from scipy import ndimage as ni
import sheet as sh


def profiles(P, ok, st, vol, reach, k=4):
    """Density along the normal at every k-th grid point -> [points, 2 reach + 1], grid index."""
    n = sh.normals(P, ok); g = np.zeros_like(ok); g[k // 2::k, k // 2::k] = True; g &= ok & (np.abs(n).sum(-1) > 0); i = np.argwhere(g); lay = np.arange(-reach, reach + 1, dtype=np.float32)
    R = np.zeros((len(i), len(lay)), np.float32); o = np.lexsort((i[:, 1] // 24, i[:, 0] // 24))
    for a in range(0, len(o), 36):
        j = o[a:a + 36]; q = tuple(i[j].T); p, m = P[q][:, None, ::-1], n[q][:, None, ::-1]
        t = np.cross(m, np.float32([0, 0, 1])); t = np.where(np.linalg.norm(t, axis=-1, keepdims=True) < .1, np.cross(m, np.float32([1, 0, 0])), t); t /= np.linalg.norm(t, axis=-1, keepdims=True); b = np.cross(m, t); s = np.arange(-6, 7, 3)
        pp = np.concatenate([p + t * u + b * v for u in s for v in s], 1); nn = np.repeat(m, 25, 1); R[j] = vol.sample(pp.astype(np.float32), nn.astype(np.float32), lay, np.ones(pp.shape[:2], bool)).mean(2).T
    return R, i


def spacing(R, um):
    """Distance between windings in voxels: the first clear peak of the mean autocorrelation between 90 and 400 um."""
    X = R - ni.uniform_filter1d(R, 41, axis=1); X = X[R.min(1) >= 0]; n = X.shape[1]; f = np.abs(np.fft.rfft(X, 2 * n, axis=1)) ** 2; c = np.fft.irfft(f.mean(0))[:n] / np.arange(n, 0, -1); a, b = int(90 / um), int(min(400 / um, n * .7)); c = ni.gaussian_filter1d(c, 1)
    pk = [k for k in range(max(a, 1), b) if c[k] >= c[k - 1] and c[k] >= c[k + 1]]; return pk[int(np.argmax([c[k] for k in pk]))] if pk else int(155 / um)


def next_winding(P, ok, st, vol, um, side=1, k=4):
    """Grid of offsets that puts the sheet on its neighbour: near one spacing away, where the density repeats that of this sheet."""
    r = int(520 / um); R, i = profiles(P, ok, st, vol, r, k); d = spacing(R, um); w = max(4, d // 2); far = int(1.45 * d) + 1 + w
    if far > r: r = far; R, i = profiles(P, ok, st, vol, r, k)         # wide spacing: sample as deep as the search goes
    T = R - R.mean(1, keepdims=True); H = np.arange(int(.6 * d), int(1.45 * d) + 1) * side
    ref = T[:, r - w:r + w + 1]; c = np.stack([(ref * T[:, r + h - w:r + h + w + 1]).sum(1) / np.sqrt((ref ** 2).sum(1) * (T[:, r + h - w:r + h + w + 1] ** 2).sum(1) + 1e-6) for h in H], 1)
    G = np.zeros((ok.shape[0] // k + 1, ok.shape[1] // k + 1, len(H)), np.float32); G[i[:, 0] // k, i[:, 1] // k] = c; o = H[ni.gaussian_filter(G, (2, 2, 1)).argmax(-1)]; o = ni.median_filter(o, 5).astype(np.float32)
    y, x = (np.minimum(np.maximum(np.arange(n) / k - .5, 0), m - 1) for n, m in zip(ok.shape, o.shape)); return ni.map_coordinates(o, np.meshgrid(y, x, indexing='ij'), order=1, mode='nearest'), d


def shuffle(A, m, um, seed=0):
    """Columns of 0.3 mm in random order, taken only from inside the sheet."""
    k = max(8, int(300 / um)); g = np.random.default_rng(seed); q = [(y, x) for y in range(0, m.shape[0] - k + 1, k) for x in range(0, m.shape[1] - k + 1, k) if m[y:y + k, x:x + k].all()]; B = np.zeros_like(A); M = np.zeros_like(m)
    for (y, x), j in zip(q, g.permutation(len(q))): u, v = q[j]; B[:, y:y + k, x:x + k] = A[:, u:u + k, v:v + k]; M[y:y + k, x:x + k] = True
    return B, M


def run(P, ok, st, vol, nets, p, mask, um, half, overlap, depth=0., side=1400):
    """Every control over the most written window of the page. -> [(name, map, mask)], window, winding spacing in micrometres"""
    from read import infer
    H, W = p.shape; h, w = min(side, H), min(side, W); t = np.median(p[mask]) + .2; I = np.pad(((p > t) * mask + .02 * mask).astype(np.float64).cumsum(0).cumsum(1), ((1, 0), (1, 0))); S = I[h::32, w::32] - I[:H - h + 1:32, w::32] - I[h::32, :W - w + 1:32] + I[:H - h + 1:32, :W - w + 1:32]
    y, x = (32 * int(q) for q in np.unravel_index(S.argmax(), S.shape)); roi = (y, y + h, x, x + w); off, d = next_winding(P, ok, st, vol, um); gap = max(5, round(d / 2)); A, m = sh.render(P, ok, st, vol, half, depth or None, roi=roi); R = [('this sheet', infer(nets, A, m, half, overlap), m), ('wrong face', infer(nets, A, m, half, overlap, True), m)]
    B, mb = shuffle(A, m, um); R.append(('shuffled papyrus', infer(nets, B, mb, half, overlap), mb))
    for name, o in ((f'{gap * um:.0f} um above', depth + gap), (f'{gap * um:.0f} um below', depth - gap), ('next winding in', depth + off), ('next winding out', None)):
        if o is None: o = depth + next_winding(P, ok, st, vol, um, -1)[0]
        A, k = sh.render(P, ok, st, vol, 8, np.broadcast_to(np.float32(o), ok.shape), roi=roi); R.append((name, infer(nets, A, k, 8, overlap), k))
    return R, roi, d * um


def table(R, um):
    """How much each map looks like writing, and how much of this page's ink it repeats (correlation; 0 = none)."""
    import score
    q = ni.gaussian_filter(R[0][1], 4); T = []
    for n, p, m in R:
        k = m & R[0][2]; r = score.writing(p, m, um); g = ni.gaussian_filter(p, 4); T.append(dict(map=n, score=r['score'], contrast=r.get('contrast', 0), letters_cm2=r.get('letters_cm2', 0), ink_over_half=round(float((p[m] > .5).mean()), 4), correlation=round(float(np.corrcoef(q[k][::16], g[k][::16])[0, 1]), 3)))
    return T
