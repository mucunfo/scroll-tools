"""python -m unittest discover -s tests      (invented data: these tests look for defects, the results in README.md are on real scrolls)"""
import csv, glob, itertools, json, os, shutil, subprocess, sys, tempfile, unittest
import numpy as np
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, HERE)
from restacklib import core as C, fit as F, io, native as N, run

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
    psi = [0.]
    while psi[-1] < TURNS: psi.append(psi[-1] + step / (2 * np.pi * radius(psi[-1])))
    Z, U = np.meshgrid(np.arange(0, nz + 1, step), np.array(psi), indexing='ij'); r = radius(U + error(U, Z)); a = 2 * np.pi * U; P = np.stack([C0 + r * np.cos(a), C0 + r * np.sin(a), Z + .5], -1); io.write_tifxyz(d, P.astype(np.float32), dict(scale=[1 / step] * 2)); json.dump(dict(control_points=[dict(x=C0, y=C0, z=z) for z in (0, nz)]), open(d + '/axis.json', 'w'))


def write_zarr(d, a):
    import numcodecs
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
        self.report = json.load(open(d + '/out/report.json')); return sum(bad) / tot, list(csv.DictReader(open(d + '/out/changes.csv')))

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
        """three bands; the fit is wrong in the upper ones only"""
        bad, _ = self.go(lambda p, z: .3 * np.sin(2 * np.pi * p) * (z > 60), nz=352, extra=('--band', '160', '--overlap', '64')); self.assertLess(bad, .05); r = self.report; self.assertEqual(len(r['bands']), 3); self.assertLess(r['seam_nodes_on_two_sheets'], .02); self.assertLess(r['jumps']['at_seams'], .02)

    def test_a_mistake_does_not_climb(self):
        """the lowest 130 of 352 slices ride one whole turn off, and are sure of it; the bands above are right and must stay where they are"""
        bad, _ = self.go(lambda p, z: 1. * (z < 130) + 0 * p, nz=352, extra=('--band', '160', '--overlap', '64')); self.assertLess(bad, .38)


class Use(unittest.TestCase):
    """what goes wrong at the command line must say so"""
    @classmethod
    def setUpClass(c): c.d = tempfile.mkdtemp(); write_fit(c.d + '/fit', 160, lambda p, z: 0 * p); write_fit(c.d + '/bad', 160, lambda p, z: np.interp(p % 1, [0, .25, .35, .65, .75, 1], [0, 0, 1, 1, 0, 0])); write_zarr(c.d + '/pred.zarr', volume(160))
    def cli(self, fit, out, *extra, pred='pred.zarr'): r = subprocess.run([sys.executable, HERE + '/restack.py', '--fit', f'{self.d}/{fit}', '--pred', f'{self.d}/{pred}', '--out', f'{self.d}/{out}', *extra], capture_output=True, text=True); return r.returncode, r.stderr
    def mesh(self, out): return [io.read_tifxyz(f'{self.d}/{out}/w{w:03d}')[0] for w in range(TURNS)]

    def test_too_few_slices(self): code, e = self.cli('fit', 'o1', '--z', '10', '90'); self.assertNotEqual(code, 0); self.assertIn('at least 96', e)

    def test_outside_the_fit(self): code, e = self.cli('fit', 'o2', '--z', '4000', '4200'); self.assertNotEqual(code, 0); self.assertIn('no node', e)

    def test_wrong_scale(self): code, e = self.cli('fit', 'o3', '--scale', '4'); self.assertNotEqual(code, 0); self.assertIn('--scale', e)

    def test_out_is_not_the_fit(self): code, e = self.cli('fit', 'fit'); self.assertNotEqual(code, 0); self.assertIn('overwritten', e)

    def test_out_is_not_the_fit_by_a_link(self):
        """a link to the fit, a fit that is a link, a fit made of links to turns or to files: the input survives"""
        d = self.d + '/ln'; shutil.copytree(self.d + '/bad', d + '/v'); write_one_grid(d + '/one', 160, lambda p, z: 0 * p); os.symlink('v', d + '/l'); os.symlink('one', d + '/lone'); os.makedirs(d + '/turns'); before = [open(f, 'rb').read() for f in sorted(glob.glob(d + '/v/*/*') + glob.glob(d + '/one/*'))]
        for w in range(TURNS): os.symlink(f'../v/w{w:03d}', f'{d}/turns/w{w:03d}')
        shutil.copytree(d + '/v', d + '/hard', copy_function=os.link); ax = '--umbilicus', d + '/one/axis.json'
        for f, o, *x in (('v', 'l'), ('l', 'v'), ('one', 'lone', *ax), ('lone', 'one', *ax), ('turns', 'v'), ('v', 'hard')): code, e = self.cli('ln/' + f, 'ln/' + o, *x); self.assertNotEqual(code, 0, (f, o)); self.assertIn('overwritten', e)
        self.assertTrue(before == [open(f, 'rb').read() for f in sorted(glob.glob(d + '/v/*/*') + glob.glob(d + '/one/*'))])

    def test_out_holds_another_fit(self):
        """turns of an earlier, larger fit are not left lying among those of this one"""
        write_fit(self.d + '/more', 160, lambda p, z: 0 * p); os.rename(self.d + '/more/w004', self.d + '/more/w009'); self.assertEqual(self.cli('fit', 'st')[0], 0); self.assertEqual(self.cli('fit', 'st')[0], 0); code, e = self.cli('more', 'st'); self.assertNotEqual(code, 0); self.assertIn('w004', e); self.assertFalse(os.path.exists(self.d + '/st/w009'))

    def test_work_folder_knows_its_fit(self):
        """the same --work with another fit gives what a clean run gives, and a second run finds its bands"""
        for f, o, x in (('fit', 'a', ('--work', self.d + '/wk')), ('bad', 'b', ('--work', self.d + '/wk')), ('bad', 'c', ())): self.assertEqual(self.cli(f, o, *x)[0], 0)
        for p, q in zip(self.mesh('b'), self.mesh('c')): self.assertTrue((p == q).all())
        code, e = self.cli('bad', 'e', '--work', self.d + '/wk'); self.assertIn('finished before', e)
        for p, q in zip(self.mesh('b'), self.mesh('e')): self.assertTrue((p == q).all())

    def test_the_same_fit_by_another_path(self):
        """finished bands are found again, and used, when the fit has moved; one grid per turn, then one single grid"""
        bad = lambda p, z: np.interp(p % 1, [0, .25, .35, .65, .75, 1], [0, 0, 1, 1, 0, 0]); write_one_grid(self.d + '/here/one', 160, bad); shutil.copytree(self.d + '/bad', self.d + '/here/bad'); shutil.copytree(self.d + '/here', self.d + '/there')
        for f, *x in (('bad',), ('one', '--umbilicus', self.d + '/here/one/axis.json')):
            x += ['--work', f'{self.d}/wp_{f}']; self.assertEqual(self.cli('here/' + f, 'p1_' + f, *x)[0], 0); code, e = self.cli('there/' + f, 'p2_' + f, *x); self.assertEqual(code, 0); self.assertIn('finished before', e); n = ['/w%03d' % w for w in range(TURNS)] if f == 'bad' else ['']
            for w in n:
                p, q = (io.read_tifxyz(f'{self.d}/{o}_{f}{w}')[0] for o in ('p1', 'p2')); self.assertTrue((p == q).all(), f + w)
            self.assertTrue(list(csv.DictReader(open(f'{self.d}/p2_{f}/changes.csv'))))

    def test_bands_of_another_fit_are_refused(self):
        """a finished band whose turns are not in the fit stops the run instead of leaving the fit as it was"""
        x = '--work', self.d + '/wr'; self.assertEqual(self.cli('bad', 'r1', *x)[0], 0); f, = glob.glob(self.d + '/wr/*/band_*.npz'); d = dict(np.load(f)); i = json.loads(str(d['info']))
        for g in i['parts']: g['folder'] += '_old'
        np.savez(f, **dict(d, info=json.dumps(i))); code, e = self.cli('bad', 'r2', *x); self.assertNotEqual(code, 0); self.assertIn('--work', e); self.assertFalse(os.path.exists(self.d + '/r2/changes.csv'))

    def test_a_prediction_completed_later(self):
        """a local prediction still being downloaded: no papyrus at all stops the run, and what was solved on a part of it is not used once it is complete"""
        x = '--work', self.d + '/wd'; p = self.d + '/dl.zarr'; shutil.copytree(self.d + '/pred.zarr', p, ignore=lambda d, n: [i for i in n if i.isdigit()]); code, e = self.cli('bad', 'd1', *x, pred='dl.zarr'); self.assertNotEqual(code, 0); self.assertIn('no papyrus', e); self.assertFalse(os.path.exists(self.d + '/d1/w000'))
        code, e = self.cli('bad', 'd1', *x, pred='dl.zarr'); self.assertNotEqual(code, 0); self.assertIn('finished before', e); self.assertIn('no papyrus', e)
        shutil.copytree(self.d + '/pred.zarr/0', p + '/0'); self.assertEqual(self.cli('bad', 'd2', *x, pred='dl.zarr')[0], 0); shutil.copytree(self.d + '/pred.zarr', p, dirs_exist_ok=True); code, e = self.cli('bad', 'd3', *x, pred='dl.zarr'); self.assertEqual(code, 0); self.assertNotIn('finished before', e); self.assertEqual(self.cli('bad', 'd4')[0], 0)
        for a, b in zip(self.mesh('d3'), self.mesh('d4')): self.assertTrue((a == b).all())
        shutil.copytree(p, self.d + '/moved.zarr'); self.assertIn('finished before', self.cli('bad', 'd3', *x, pred='moved.zarr')[1])

    def test_work_of_earlier_versions(self):
        """the folder of a remote prediction keeps its name (runs of days are under way); that of a local one, which did not say what was in the prediction, is refused with the way out"""
        class V: path, shape = 'https://a.b/p.zarr/0', (1, 2, 3); files = lambda self: None
        class G: digest = lambda self: 'fit'
        self.assertEqual(os.path.basename(run.folder(self.d + '/wv', G(), V())), 'c50e3544a198')
        w = self.d + '/wo'; self.assertEqual(self.cli('bad', 'v1', '--work', w)[0], 0); new, = os.listdir(w); v = io.Zarr(self.d + '/pred.zarr'); old = run.key(C.VERSION, F.Frame(self.d + '/bad').digest(), v.path, v.shape, {k: C.DEFAULT[k] for k in C.BLOCK}); os.rename(f'{w}/{new}', f'{w}/{old}'); code, e = self.cli('bad', 'v2', '--work', w); self.assertNotEqual(code, 0); self.assertIn(f'mv {w}/{old} {w}/{new}', e); os.rename(f'{w}/{old}', f'{w}/{new}'); self.assertIn('finished before', self.cli('bad', 'v2', '--work', w)[1])

    def test_a_name_for_the_mesh(self): os.makedirs(self.d + '/nm'); io.write_meta(self.d + '/nm/', {}, [[0, 0]] * 3); self.assertEqual(json.load(open(self.d + '/nm/meta.json'))['uuid'], 'nm')

    def test_axis_outside_the_first_turn(self):
        write_one_grid(self.d + '/one', 160, lambda p, z: 0 * p); json.dump(dict(control_points=[dict(x=4 * C0, y=4 * C0, z=4 * z) for z in (0, 160)]), open(self.d + '/ax4.json', 'w')); code, e = self.cli('one', 'o4', '--umbilicus', self.d + '/ax4.json'); self.assertNotEqual(code, 0); self.assertIn('innermost', e)

    def test_rings_do_not_tell_the_hand(self):
        """turns closed on themselves instead of a spiral: the run asks, and goes on when told"""
        d = self.d + '/rings'; z = np.arange(0, 161, 8.); g = np.random.default_rng(0)
        for w in range(TURNS): n = int(2 * np.pi * radius(w + .5) / 8); Z, U = np.meshgrid(z, np.linspace(0, 1, n), indexing='ij'); r = radius(w + .5) + g.normal(0, .2, Z.shape); io.write_tifxyz(f'{d}/w{w:03d}', np.stack([C0 + r * np.cos(2 * np.pi * U), C0 + r * np.sin(2 * np.pi * U), Z + .5], -1).astype(np.float32), dict(scale=[1 / 8] * 2))
        code, e = self.cli('rings', 'o5'); self.assertNotEqual(code, 0); self.assertIn('--hand', e); self.assertEqual(self.cli('rings', 'o5', '--hand', '1')[0], 0)

    def test_a_gap_in_the_innermost_turn(self):
        """slices where the innermost turn has no mesh do not stop the run"""
        d = self.d + '/gap'; shutil.copytree(self.d + '/fit', d); P, m = io.read_tifxyz(d + '/w000'); P[6:18] = -1; io.write_tifxyz(d + '/w000', P, m); self.assertEqual(self.cli('gap', 'o6')[0], 0)

    def test_opens_in_vc3d(self):
        """VC3D refuses the whole surface when one tif next to x, y, z has a type or a size it does not store (surfaceChannel in vc_object_store)"""
        import json, tifffile
        self.assertEqual(self.cli('bad', 'vc3d')[0], 0); ready = os.path.join(HERE, 'ready', 'PHerc0814')
        for d in [f'{self.d}/vc3d/w{w:03d}' for w in range(TURNS)] + sorted(os.path.join(ready, n) for n in os.listdir(ready) if os.path.isdir(os.path.join(ready, n))):
            m = json.load(open(d + '/meta.json')); self.assertEqual((m['format'], len(m['scale']), len(m['bbox'])), ('tifxyz', 2, 2)); a = {n[:-4]: tifffile.imread(f'{d}/{n}') for n in os.listdir(d) if n.endswith('.tif')}; self.assertLessEqual({'x', 'y', 'z', 'turn_shift'}, set(a))
            for n, v in a.items(): self.assertIn(v.dtype.str, ('<f4',) if n in 'xyz' else ('|u1', '<u2', '<u8', '<i4', '<i8', '<f4', '<f8'), f'{d}/{n}.tif'); self.assertEqual(v.shape, a['x'].shape)


if __name__ == '__main__': unittest.main()
