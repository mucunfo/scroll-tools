"""Draws the benchmark blocks. Reads published references only; run once, result committed as blocks.json before any method was measured.

usage: draw_blocks.py            needs WORK/ref for the candidates it accepts; prints why a candidate is refused
"""
from common import *
from reference import build, meshes, umbilicus, P4, cached
from collections import defaultdict

SEED, N, LATTICE = 20261223, 1024, 512
# (scroll, measured blocks, tuning blocks)
WANT = [('PHerc0139', 2, 0), ('PHercParis4', 2, 0), ('PHerc0814', 1, 1), ('PHerc0500P2', 1, 1), ('PHerc0343P', 1, 0), ('PHercMANBp', 1, 0), ('PHerc1447', 1, 0)]
MIN_PUBLISHED, MIN_OK, MIN_LAYERS = 3.0, 2.0, 4          # cm2 on published meshes to be a candidate; cm2 that can be trusted and layers to be accepted
# blocks the prototype was built on: they stay as tuning blocks
FIXED = [dict(id='0139-t1', scroll='PHerc0139', role='tune', o=[3584, 2048, 2560], n=N), dict(id='P4-t1', scroll='PHercParis4', role='tune', o=[14848, 4096, 4096], n=N)]
# places the prototype or the method's author had already looked at (scroll, z y x, size): never measured
SEEN = [('PHerc0139', (3000, 0, 0), (1700, 9999, 9999)), ('PHerc0139', (7168, 2048, 2048), (1024,) * 3), ('PHerc0139', (7168, 2304, 2304), (512,) * 3)] + \
       [('PHercParis4', o, (s,) * 3) for o, s in (((7168, 1536, 3584), 512), ((13312, 4096, 5632), 512), ((4608, 2048, 2560), 512), ((15360, 4608, 4096), 512), ((7680, 4608, 6144), 512), ((14848, 4096, 4096), 1024))]


def cross(a, b, n=(N,) * 3, m=(N,) * 3): return all(x < y + k and y < x + j for x, y, j, k in zip(a, b, n, m))


def candidates(sc):
    """published area per block of the lattice"""
    um = SCROLLS[sc]['um']; A = defaultdict(float); shape = prediction(sc).shape
    if sc == 'PHercParis4':
        cached(f'{sc}/verified_boxes', lambda: (_ for _ in ()).throw(SystemExit('build one PHercParis4 reference first')))
        b = np.load(f'{WORK}/cache/{sc}/verified_boxes.npz')['box']; c = b.mean(1); cells = np.floor(c / LATTICE).astype(int); e = np.sort(b[:, 1] - b[:, 0], 1); w = e[:, 2] * e[:, 1] * (um * 1e-4) ** 2 * .5
        for k, a in zip(map(tuple, cells), w): A[k] += a
    else:
        for _, _, P, ok in meshes(sc):
            v = quads(ok); c = np.floor(((P[:-1, :-1] + P[1:, 1:]) / 2)[v] / LATTICE).astype(int); a = quad_area(P, v) * (um * 1e-4) ** 2
            u, i = np.unique(c, axis=0, return_inverse=True)
            for k, t in zip(map(tuple, u), np.bincount(i.ravel(), np.minimum(a, 9 * np.median(a)))): A[k] += t
    out = []
    for k in {(z - i, y - j, x - l) for z, y, x in A for i in (0, 1) for j in (0, 1) for l in (0, 1)}:
        o = tuple(int(q) * LATTICE for q in k)
        if min(o) < 0 or any(a + N > s for a, s in zip(o, shape)): continue
        t = sum(A.get((k[0] + i, k[1] + j, k[2] + l), 0) for i in (0, 1) for j in (0, 1) for l in (0, 1))
        if t >= MIN_PUBLISHED and not held_out(prediction_path(sc), o[0], o[0] + N, SCROLLS[sc]['lvl']) and core_out(sc, o): out.append(o)
    return sorted(out)


def core_out(sc, o):
    """the axis of the scroll stays 150 voxels away: with the axis inside, one layer would meet itself after a full turn"""
    if sc not in ('PHerc0139', 'PHercParis4'): return True          # no published axis; the contradiction check of the reference covers it
    q = umbilicus(sc); z = np.arange(o[0], o[0] + N, 32); y, x = np.interp(z, q[:, 0], q[:, 1]), np.interp(z, q[:, 0], q[:, 2])
    return bool((np.hypot(np.maximum(0, np.maximum(o[1] - y, y - o[1] - N)), np.maximum(0, np.maximum(o[2] - x, x - o[2] - N))) >= 150).all())


def made(b):
    """a reference built by an earlier run of this program for the same block"""
    f = f"{WORK}/ref/{b['id']}.json"; J = json.load(open(f)) if os.path.isfile(f) else {}; return J if list(J.get('o', [])) == b['o'] and J['scroll'] == b['scroll'] else None


if __name__ == '__main__':
    g = np.random.default_rng(SEED); out = []; log = []
    for sc, nm, nt in WANT:
        C = candidates(sc); g2 = g.spawn(1)[0]; C = [C[i] for i in g2.permutation(len(C))]; log.append(f'{sc}: {len(C)} candidates'); print(log[-1], flush=True); took = []; short = sc[5:].replace('Paris', 'P')
        for o in C:
            if len(took) == nm + nt: break
            if any(cross(o, p) for p in took) or any(s == sc and cross(o, p, m=m) for s, p, m in SEEN): continue
            i = len(took); b = dict(id=f'{short}-{i + 1}' if i < nm else f'{short}-t{i - nm + 1}', scroll=sc, role='measure' if i < nm else 'tune', o=list(o), n=N); J = made(b) or build(b)
            good = J['area_ok'] >= MIN_OK and J['layers_ok'] >= MIN_LAYERS and J['area_ok'] >= .4 * J['area_published']
            log.append(f"{b['id']} {o} published {J['area_published']:.1f} trusted {J['area_ok']:.1f} cm2 layers {J['layers_ok']} in air {J.get('in_air', 0):.2f} contradicting {J['contradicting']:.2f} crowded {J['crowded']:.2f} -> {'taken' if good else 'refused'}"); print(log[-1], flush=True)
            if good: took.append(o); out.append(b)
    json.dump(dict(seed=SEED, note='written by draw_blocks.py', log=log, blocks=out + FIXED), open(f'{HERE}/blocks.json', 'w'), indent=1)
