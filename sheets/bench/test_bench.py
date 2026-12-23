"""Checks of the ruler itself on made-up surfaces with a known answer. They only look for defects in the scoring; they say nothing about any method.

usage: python test_bench.py
"""
import numpy as np
import reference, common
from score import score

UM = 10.; N = 512; PITCH = 20.; AXIS = np.array([[0, 256., -600.], [N, 256., -600.]])         # spiral axis far to the left of the block


def spiral(t0, t1, k=0, z0=0, z1=N, step=20.):
    """sheet of a spiral that runs inwards as the angle grows: radius = 1000 - pitch * turns. Angles in degrees"""
    r = 1000 - PITCH * k; m = int(np.radians(t1 - t0) * r / step) + 1; t = np.radians(np.linspace(t0, t1, m)); z = np.arange(z0, z1, step); R = 1000 - PITCH * (k + t / (2 * np.pi))
    P = np.stack(np.broadcast_arrays(z[:, None], 256 + R * np.sin(t), -600 + R * np.cos(t)), -1).astype(np.float32); return P, np.ones(P.shape[:2], bool)


def ref_of(sheets):
    X, M, W, S = [], [], [], []
    for s, (P, ok) in enumerate(sheets):
        x, m, w, _ = common.sample(P, ok, 4.); i = ((x >= 0) & (x < N)).all(1); X.append(x[i]); M.append(m[i]); W.append(w[i]); S.append(np.full(i.sum(), s))
    K = len(sheets); return dict(x=np.concatenate(X), n=np.concatenate(M), w=np.concatenate(W), s=np.concatenate(S), ok=np.ones(sum(map(len, S)), bool), rel=1 - np.eye(K, dtype=int))


def test_score():
    L = [spiral(-25, 25, k) for k in range(-4, 5)]; ref = ref_of(L); good = [(f'g{k}', *spiral(-10, 10, k)) for k in range(-4, 5)]; r = score(ref, good, N, UM)['0.1']
    assert r['purity'] == 1 and r['mixed'] == 0 and r['judged'] == 9 and .65 < r['coverage'] < .73, r
    assert abs(r['area'] - r['unique']) < .01 * r['area'] and r['dist_median_um'] < 3 and r['off_sheet'] < .01, r
    twice = score(ref, good + [(a + 'b', P + .5, ok) for a, P, ok in good], N, UM)['0.1']; assert abs(twice['unique'] / r['unique'] - 1) < .03 and abs(twice['coverage'] - r['coverage']) < .01, twice
    A, ok = spiral(-10, 10, 0); B, _ = spiral(-10, 10, 1); h = A.shape[1]; w = np.clip((np.arange(h) - .6 * h) / 1.5, 0, 1)[None, :, None]; J = (A * (1 - w) + B[:, :h] * w).astype(np.float32)       # follows one layer, then slips to the next at 60 %
    r = score(ref, [('jump', J, ok)], N, UM)['0.1']; assert r['mixed'] == 1 and .62 < r['purity'] < .74, r
    r = score(ref, [('shift', *(lambda P, o: (P + np.float32([0, 0, 3.]), o))(*spiral(-10, 10, 0)))], N, UM)['0.1']; assert r['mixed'] == 0 and 24 < r['dist_median_um'] < 31, r
    ref['rel'][:] = 0; r = score(ref, [('jump', J, ok)], N, UM)['0.1']; assert r['mixed'] == 0 and r['unknown_cm2'] > 0, r           # layers with no known relation are not held against anybody


def test_seam():
    """numbered wraps of one turn each: the papyrus goes on where the number changes, and the layer id must go on too"""
    old = reference.umbilicus, reference.meshes, reference.cached, common.WORK
    M = [(f'w{w:03d}', w, *spiral(-5, 365, 40 - w)) for w in range(36, 45)]                          # number falls towards the inside; seam at 0 degrees, in the middle of the block
    try:
        reference.umbilicus = lambda s: AXIS; reference.meshes = lambda s: M; reference.cached = lambda n, f: f(); L = reference.wraps('PHerc0139', (0, 0, 0), N)
    finally: reference.umbilicus, reference.meshes, reference.cached = old[:3]
    assert len(L) >= 2 * 7, len(L)
    for name, layer, P, m in L:
        x = P[m]; t = np.degrees(np.arctan2(x[:, 1] - 256, x[:, 2] + 600)); r = np.hypot(x[:, 1] - 256, x[:, 2] + 600); turns = (1000 - r) / PITCH - t / 360; k = np.round(turns.mean()); assert np.ptp(turns) < .1 and layer == 40 - k, (name, layer, k)


def test_segments():
    from figures import segments
    P, ok = spiral(-10, 10, 0); s = segments(P, ok, 100.5); y, x = s[:, 0], s[:, 1]; R = np.hypot(y - 256, x + 600); assert len(s) > 20 and abs(R.mean() - 1000) < 2


if __name__ == '__main__':
    for k, f in list(globals().items()):
        if k.startswith('test_'): f(); print(k, 'ok')
