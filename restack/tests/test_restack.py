"""python -m unittest discover -s tests      (invented data: these tests look for defects, the results in README.md are on real scrolls)"""
import csv, itertools, os, subprocess, sys, tempfile, unittest
import numpy as np
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, HERE)
from restacklib import core as C, fit as F, io, native as N

PITCH, R0, TURNS, C0 = 16., 26., 5, 128.


def radius(psi): return R0 + PITCH * psi


def volume(nz):
    """one spiral sheet, 4 voxels thick, axis at x = y = 128"""
    y, x = np.mgrid[:256, :256]; a = np.arctan2(y - C0, x - C0) / (2 * np.pi) % 1; r = np.hypot(y - C0, x - C0); q = (r - R0) / PITCH - a; k = np.rint(q); m = (np.abs(q - k) * PITCH < 2) & (k >= 0) & (k < TURNS); return np.repeat(m[None].astype(np.uint8), nz, 0)


def write_fit(d, nz, error, step=8.):
    """one tifxyz per turn; error(psi, z) = how many turns the fit is wrong"""
    z = np.arange(0, nz + 1, step)
    for w in range(TURNS):
        n = max(12, int(2 * np.pi * radius(w + .5) / step)); psi = w + np.linspace(0, 1, n); Z, U = np.meshgrid(z, psi, indexing='ij'); r = radius(U + error(U, Z)); a = 2 * np.pi * U; P = np.stack([C0 + r * np.cos(a), C0 + r * np.sin(a), Z + .5], -1); io.write_tifxyz(f'{d}/w{w:03d}', P.astype(np.float32), dict(scale=[1 / step] * 2))


def write_one_grid(d, nz, error, step=20.):
    """the same spiral as one grid, columns about one step apart, and its axis"""
    import json
    psi = [0.]
    while psi[-1] < TURNS: psi.append(psi[-1] + step / (2 * np.pi * radius(psi[-1])))
    Z, U = np.meshgrid(np.arange(0, nz + 1, step), np.array(psi), indexing='ij'); r = radius(U + error(U, Z)); a = 2 * np.pi * U; P = np.stack([C0 + r * np.cos(a), C0 + r * np.sin(a), Z + .5], -1); io.write_tifxyz(d, P.astype(np.float32), dict(scale=[1 / step] * 2)); json.dump(dict(control_points=[dict(x=C0, y=C0, z=z) for z in (0, nz)]), open(d + '/axis.json', 'w'))


def write_zarr(d, a):
    import json, numcodecs
    os.makedirs(d); c = numcodecs.Blosc(cname='zstd', clevel=1); n = 64; json.dump(dict(zarr_format=2, shape=a.shape, chunks=[n] * 3, dtype='|u1', compressor=c.get_config(), fill_value=0, order='C', filters=None, dimension_separator='/'), open(d + '/.zarray', 'w'))
    for i in itertools.product(*[range(-(-s // n)) for s in a.shape]):
        b = np.zeros((n,) * 3, np.uint8); s = a[tuple(slice(k * n, k * n + n) for k in i)]; b[tuple(slice(0, k) for k in s.shape)] = s; os.makedirs(f'{d}/{i[0]}/{i[1]}', exist_ok=True); open(f'{d}/{i[0]}/{i[1]}/{i[2]}', 'wb').write(c.encode(b))


class Solver(unittest.TestCase):
    def test_exact(self):
        """the cuts reach the true optimum: compared with every possible assignment"""
        g = np.random.default_rng(0)
        for _ in range(12):
            n, m = 5, 9; a = g.integers(0, n, m); b = (a + g.integers(1, n, m)) % n; t = g.integers(-1, 2, m); t2 = t + g.integers(0, 2, m); lo, hi = g.uniform(0, 3, (2, m)); sn = np.repeat(np.arange(n), 3); sv = g.uniform(-2, 2, 3 * n); sw = g.uniform(0, 1, 3 * n)
            def energy(W): d = W[b] - W[a]; return (sw * np.abs(W[sn] - sv)).sum() + (lo * np.maximum(0, t - d) + hi * np.maximum(0, d - t2)).sum()
            W, e, _ = N.solve(n, sn, sv, sw, a, b, t, t2, lo, hi, np.zeros(n)); best = min(energy(np.array(w)) for w in itertools.product(range(-2, 4), repeat=n)); self.assertAlmostEqual(energy(W), best, delta=.05)


class Pipeline(unittest.TestCase):
    def go(self, error, nz=96, extra=()):
        d = tempfile.mkdtemp(); write_fit(d + '/fit', nz, error); write_zarr(d + '/pred.zarr', volume(nz)); subprocess.run([sys.executable, HERE + '/restack.py', '--fit', d + '/fit', '--pred', d + '/pred.zarr', '--out', d + '/out', '--z', '0', str(nz), *extra], check=True, stderr=subprocess.DEVNULL); bad = []; tot = 0
        for w in range(TURNS):
            P, m = io.read_tifxyz(f'{d}/out/w{w:03d}'); ok = (P > 0).all(-1); n = P.shape[1]; psi = w + np.linspace(0, 1, n); r = np.hypot(P[..., 0] - C0, P[..., 1] - C0); e = np.abs(r - radius(psi)[None])[ok]; bad.append((e > 2).sum()); tot += ok.sum()
        return sum(bad) / tot, list(csv.DictReader(open(d + '/out/changes.csv')))

    def test_good_fit_is_left_alone(self):
        bad, rows = self.go(lambda p, z: 0 * p); self.assertLess(bad, .01); self.assertEqual(rows, [])

    def test_wrong_turns_are_renumbered(self):
        """between angle .3 and .7 the fit rides one full turn too far out"""
        f = lambda p, z: np.interp(p % 1, [0, .25, .35, .65, .75, 1], [0, 0, 1, 1, 0, 0]); raw = np.mean(np.abs(f(np.linspace(0, 5, 999), 0)) * PITCH > 2); bad, rows = self.go(f); self.assertGreater(raw, .4); self.assertLess(bad, .1); self.assertTrue(rows); self.assertEqual({r['moved_by'] for r in rows}, {'-1'})

    def test_one_grid(self):
        """a whole spiral in one coarse grid: written back in one grid, refined twice, good parts exactly in place"""
        d = tempfile.mkdtemp(); f = lambda p, z: np.interp(p % 1, [0, .25, .35, .65, .75, 1], [0, 0, 1, 1, 0, 0]); write_one_grid(d + '/fit', 100, f); write_zarr(d + '/pred.zarr', volume(100)); subprocess.run([sys.executable, HERE + '/restack.py', '--fit', d + '/fit', '--umbilicus', d + '/fit/axis.json', '--pred', d + '/pred.zarr', '--out', d + '/out', '--z', '0', '100'], check=True, stderr=subprocess.DEVNULL)
        A, B = io.read_tifxyz(d + '/fit')[0], io.read_tifxyz(d + '/out')[0]; self.assertEqual(B.shape[:2], tuple(2 * n - 1 for n in A.shape[:2])); r = lambda P: (np.hypot(P[..., 0] - C0, P[..., 1] - C0) - R0) / PITCH - np.arctan2(P[..., 1] - C0, P[..., 0] - C0) / (2 * np.pi) % 1; off = lambda P: np.abs(r(P) - np.rint(r(P))) * PITCH; ok = (B > 0).all(-1); self.assertLess(np.mean(off(B)[ok] > 2.5), .12); self.assertFalse([x for x in os.listdir(d + '/out') if x.startswith('.parts')])

    def test_bands_agree(self):
        bad, _ = self.go(lambda p, z: .3 * np.sin(2 * np.pi * p) * (z > 60), nz=224, extra=('--band', '128', '--overlap', '64')); self.assertLess(bad, .05)


if __name__ == '__main__': unittest.main()
