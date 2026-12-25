"""python -m pytest tests      (or: python tests/test_sheets.py)

A small synthetic scroll with a known answer: one spiral of 11 turns, 5 voxels thick, bent, with holes and with bridges that glue
neighbouring turns together. The program must give back large sheets that never change turn, the same bytes with 1 and with 4
threads, and the same bytes after being killed half way.
"""
import csv, hashlib, http.server, io, json, os, pathlib, signal, subprocess, sys, tempfile, threading, time, unittest, urllib.parse, zlib

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); CLI = os.path.join(HERE, '..', 'sheets.py')
SHAPE, PITCH, CENTRE, HAND = (160, 704, 704), 24.0, (352.0, 352.0), -1


def winding(z, y, x):
    """turn number as a real number: whole on the papyrus. The branch of the angle changes at 180 degrees."""
    z, y, x = (np.asarray(a, float) for a in (z, y, x)); dy, dx = y - CENTRE[0] - 6 * np.sin(z / 40), (x - CENTRE[1]) * 1.12; t = np.arctan2(dy, dx)
    return (np.hypot(dy, dx) + 5 * np.sin(3 * t) * np.minimum(1, np.hypot(dy, dx) / 80) + 3 * np.sin(z / 30)) / PITCH + HAND * t / (2 * np.pi)


def volume():
    z, y, x = np.ogrid[:SHAPE[0], :SHAPE[1], :SHAPE[2]]; V = np.zeros(SHAPE, np.uint8)
    for k in range(0, SHAPE[0], 32):
        w = winding(z[k:k + 32], y, x); V[k:k + 32] = (np.abs(w - np.rint(w)) * PITCH < 2.6) & (w > 1.5) & (w < 12.5)
    g = np.random.default_rng(1)
    for _ in range(40):                                              # holes
        c = g.integers((0, 60, 60), (160, 640, 640)); V[max(0, c[0] - 9):c[0] + 9, c[1] - 9:c[1] + 9, c[2] - 9:c[2] + 9] = 0
    for _ in range(14):                                              # bridges: solid lumps over two or three turns
        c = g.integers((20, 90, 90), (140, 610, 610)); V[c[0] - 5:c[0] + 5, c[1] - 14:c[1] + 14, c[2] - 14:c[2] + 14] = 1
    return V * 255


def write_zarr(d, V, C=128, level=0):
    import numcodecs
    cod = numcodecs.Blosc('zstd', 3, numcodecs.Blosc.SHUFFLE); d = pathlib.Path(d); (d / f'{level}').mkdir(parents=True); (d / '.zgroup').write_text(json.dumps({'zarr_format': 2}))
    (d / f'{level}/.zarray').write_text(json.dumps({'zarr_format': 2, 'shape': V.shape, 'chunks': [C] * 3, 'dtype': '|u1', 'compressor': cod.get_config(), 'fill_value': 0, 'order': 'C', 'filters': None, 'dimension_separator': '/'}))
    (d / '.zattrs').write_text(json.dumps({'multiscales': [{'version': '0.4', 'datasets': [{'path': str(level)}]}]}))
    for z in range(0, V.shape[0], C):
        for y in range(0, V.shape[1], C):
            for x in range(0, V.shape[2], C):
                c = np.zeros((C,) * 3, np.uint8); a = V[z:z + C, y:y + C, x:x + C]; c[:a.shape[0], :a.shape[1], :a.shape[2]] = a
                f = d / f'{level}/{z // C}/{y // C}/{x // C}'
                if c.any(): f.parent.mkdir(parents=True, exist_ok=True); f.write_bytes(cod.encode(c))


def read_tiff(f):
    """float32 strips, deflate: enough for the files written here, so that the test needs no TIFF package"""
    b = pathlib.Path(f).read_bytes(); u = lambda o, n=4: int.from_bytes(b[o:o + n], 'little'); o = u(4); t = {u(o + 2 + 12 * i, 2): (u(o + 6 + 12 * i), u(o + 10 + 12 * i)) for i in range(u(o, 2))}
    arr = lambda k: [t[k][1]] if t[k][0] == 1 else [u(t[k][1] + 4 * i) for i in range(t[k][0])]
    return np.frombuffer(b''.join(zlib.decompress(b[p:p + n]) for p, n in zip(arr(273), arr(279))), '<f4').reshape(t[257][1], t[256][1])


def digest(d):
    h = {}
    for r, _, fs in os.walk(d):
        if os.sep + 'work' in r: continue
        for f in fs:
            if f != 'cost.json': h[os.path.relpath(os.path.join(r, f), d)] = hashlib.sha256(pathlib.Path(r, f).read_bytes()).hexdigest()
    return h


class Bucket(http.server.SimpleHTTPRequestHandler):
    """a folder served like the open data bucket: files, 404, and the list of folders under a prefix"""

    def do_GET(self):
        q = urllib.parse.parse_qs(urllib.parse.urlparse(self.path).query)
        if 'prefix' not in q: return super().do_GET()
        d, _, start = q['prefix'][0].rpartition('/'); b = ''.join(f'<Prefix>{d}/{n}/</Prefix>' for n in sorted(os.listdir(os.path.join(self.directory, d))) if n.startswith(start)).encode(); self.send_response(200); self.end_headers(); self.wfile.write(b)

    def log_message(self, *a): pass


class Spiral(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory(); d = cls.d = cls.tmp.name; cls.V = volume(); write_zarr(d + '/pred.zarr', cls.V); cls.run_cli('one', 1)

    @classmethod
    def tearDownClass(cls): cls.tmp.cleanup()

    @classmethod
    def command(cls, out, threads): return [sys.executable, CLI, cls.d + '/pred.zarr', f'{cls.d}/{out}', '--um', '9.362', '--threads', str(threads), '--min-area', '0.02']

    @classmethod
    def run_cli(cls, out, threads): subprocess.run(cls.command(out, threads), check=True, stdout=subprocess.DEVNULL)

    def test_sheets_keep_their_turn(self):
        rows = list(csv.DictReader(io.StringIO(pathlib.Path(self.d, 'one/index.csv').read_text()))); area = 0; wrong = 0; total = 0; offset = []
        for r in rows:
            z, y, x = (read_tiff(f'{self.d}/one/sheets/{r["name"]}/{k}.tif') for k in 'zyx'); ok = x > 0; w = winding(z[ok], y[ok], x[ok]); self.assertLess(np.median(np.abs(w - np.rint(w))) * PITCH, 1.0)
            # follow the turn number along the grid: it may jump by one only where the angle passes 180 degrees
            t = np.arctan2(y - CENTRE[0] - 6 * np.sin(z / 40), (x - CENTRE[1]) * 1.12); W = np.rint(winding(z, y, x)); u = np.where(ok, W * 2 * np.pi - HAND * t, np.nan); base = []
            for a, b, m in ((u[:, 1:], u[:, :-1], ok[:, 1:] & ok[:, :-1]), (u[1:], u[:-1], ok[1:] & ok[:-1])): base.append(np.abs(a - b)[m])
            j = np.concatenate(base); wrong += (j > np.pi).sum(); total += len(j); area += float(r['area_cm2'])
        self.assertLess(wrong / total, 0.001); truth = (self.V > 0).sum() / 5.2 * (9.362e-4) ** 2; self.assertGreater(area / truth, 0.75); self.assertGreater(float(rows[0]['area_cm2']), 1.2)

    def test_index(self):
        r = json.loads(pathlib.Path(self.d, 'one/index.json').read_text()); s = {e['name']: e for e in r['sheets']}; self.assertEqual(sorted(s), sorted(os.listdir(self.d + '/one/sheets')))
        for e in r['sheets']:
            for o in e['outside']: self.assertIn(e['name'], [i['sheet'] for i in s[o['sheet']]['inside']])

    def test_other_settings_leave_nothing_behind(self):
        self.run_cli('two', 2); os.mkdir(self.d + '/two/sheets/s00999'); subprocess.run([*self.command('two', 2), '--step', '14'], check=True, stdout=subprocess.DEVNULL)
        steps = sorted(pathlib.Path(self.d, 'two/work/solve').glob('*.step*')); self.assertTrue(steps); at = [p.stat().st_mtime_ns for p in steps]
        subprocess.run([*self.command('two', 2), '--step', '14', '--set', 'touch=8'], check=True, stdout=subprocess.DEVNULL); self.assertEqual(at, [p.stat().st_mtime_ns for p in steps])   # only joined again, not solved again
        s = json.loads(pathlib.Path(self.d, 'two/index.json').read_text())['sheets']; self.assertEqual(sorted(e['name'] for e in s), sorted(os.listdir(self.d + '/two/sheets')))

    def test_box_without_the_core(self):
        """one side of the same scroll: the program must notice that the core is not in it, say so, and still never join two turns"""
        r = subprocess.run(self.command('side', 2) + ['--y', '0:300'], check=True, capture_output=True, text=True); self.assertIn('core of the scroll does not seem to be in this box', r.stdout)
        j = json.loads(pathlib.Path(self.d, 'side/index.json').read_text()); self.assertEqual(j['axis_from'], 'outside the box'); self.assertIsNone(j['handedness']); _, y, x = j['axis_zyx'][0]; self.assertGreater(y, 300); self.assertLess(abs(x - CENTRE[1]), 100); self.assertGreater(len(j['sheets']), 3)
        for e in j['sheets']:
            z, y, x = (read_tiff(f'{self.d}/side/sheets/{e["name"]}/{k}.tif') for k in 'zyx'); ok = x > 0; w = np.rint(winding(z[ok], y[ok], x[ok])).astype(int); self.assertGreater(np.bincount(w - w.min()).max() / len(w), .97, e['name'])
        self.assertEqual(json.loads(pathlib.Path(self.d, 'one/index.json').read_text())['axis_from'], 'found')

    def test_volume_coordinates(self):
        """the name says that the prediction was made on level 2: the sheets are written in voxels of level 0, with the volume in meta.json"""
        p = self.d + '/20250101000000-surface-20260413222639-surface-m7-L2-th0.2.zarr'; os.symlink(self.d + '/pred.zarr', p); c = self.command('level2', 2); c[2] = p; subprocess.run(c, check=True, stdout=subprocess.DEVNULL)
        a, b = (json.loads(pathlib.Path(self.d, o, 'sheets/s00000/meta.json').read_text()) for o in ('one', 'level2')); self.assertEqual((b['volume'], b['volume_level']), ('20250101000000', 2)); self.assertAlmostEqual(a['scale'][0], 4 * b['scale'][0]); self.assertEqual(a['area_cm2'], b['area_cm2'])
        x, y = (read_tiff(f'{self.d}/{o}/sheets/s00000/x.tif') for o in ('one', 'level2')); ok = x > 0; self.assertTrue(np.allclose(y[ok], (x[ok] + .5) * 4 - .5, atol=1e-2)); self.assertTrue((y[~ok] == -1).all())
        j = json.loads(pathlib.Path(self.d, 'level2/index.json').read_text()); self.assertEqual(j['per_prediction_voxel'], 4); self.assertTrue(np.allclose(j['sheets'][0]['bbox_xyz'], b['bbox'], atol=.06))

    def test_opens_in_vc3d(self):
        """VC3D refuses a surface whose meta.json has a text in "coordinates" (it wants an object), or a tif of a type or a size that it does not store"""
        for d in pathlib.Path(self.d, 'one/sheets').iterdir():
            m = json.loads((d / 'meta.json').read_text()); self.assertIn('voxels_of', m); self.assertIsInstance(m.get('coordinates', {}), dict); self.assertEqual((m['format'], len(m['scale']), len(m['bbox'])), ('tifxyz', 2, 2))
            a = {f.stem: read_tiff(f) for f in d.glob('*.tif')}; self.assertEqual(set(a), {'x', 'y', 'z', 'confidence'}); self.assertEqual(len({v.shape for v in a.values()}), 1); ok = a['x'] > 0; self.assertTrue(((a['x'] == -1) | ok).all())
            for k, c in enumerate('xyz'): self.assertAlmostEqual(m['bbox'][0][k], a[c][ok].min(), delta=.01); self.assertAlmostEqual(m['bbox'][1][k], a[c][ok].max(), delta=.01)

    def test_ready_opens_in_vc3d(self):
        """the 444 sheets of ../ready: no text in "coordinates", four tifs of one shape, the voxels where meta.json says, the weakest tenth where index.csv says"""
        import tifffile
        ready = sorted(pathlib.Path(__file__).parents[1].glob('ready/*/s*')); self.assertEqual(len(ready), 444); weak = {(f.parent.name, r['name']): float(r['confidence_p10']) for f in ready[0].parents[1].glob('*/index.csv') for r in csv.DictReader(open(f))}
        for d in ready:
            m = json.loads((d / 'meta.json').read_text()); self.assertIn(m['volume'] + ', level 0', m['voxels_of']); self.assertNotIn('coordinates', m); self.assertEqual(m['uuid'], d.name)
            x, y, z, c = (tifffile.imread(d / f'{k}.tif') for k in ('x', 'y', 'z', 'confidence')); self.assertEqual({x.shape, y.shape, z.shape}, {c.shape}); self.assertEqual({v.dtype for v in (x, y, z, c)}, {np.dtype('f4')}); ok = x > 0
            self.assertAlmostEqual(weak[d.parent.name, d.name], np.percentile(c[ok], 10), delta=.006)
            for k, v in enumerate((x, y, z)): self.assertAlmostEqual(m['bbox'][0][k], v[ok].min(), delta=.3); self.assertAlmostEqual(m['bbox'][1][k], v[ok].max(), delta=.3)

    def test_nothing_outside_the_scroll(self):
        """the prediction shows a surface where the masked CT is 0: no sheet may lie there, and the papyrus must come out as if it had never been there"""
        d = pathlib.Path(self.d, 'bucket'); r = np.hypot(np.arange(SHAPE[1])[:, None] - CENTRE[0], np.arange(SHAPE[2]) - CENTRE[1]); ghost = self.V.copy(); ghost[:, np.abs(r - 400) < 2.6] = 255; ct = np.broadcast_to(np.uint8(90 * (r < 345)), SHAPE)
        ct = ct.reshape(SHAPE[0] // 16, 16, SHAPE[1] // 16, 16, SHAPE[2] // 16, 16).mean((1, 3, 5)).round().astype(np.uint8); env = {**os.environ, 'NO_PROXY': '127.0.0.1', 'no_proxy': '127.0.0.1'}
        for scroll, V in (('clean', self.V), ('ghost', ghost)): write_zarr(d / scroll / 'representations/predictions/surfaces/20250101000000-surface-20260413222639-surface-m7-L0-th0.2.zarr', V); write_zarr(d / scroll / 'volumes/20250101000000-9.362um-masked.zarr', ct, level=4)
        server = http.server.ThreadingHTTPServer(('127.0.0.1', 0), lambda *a, **k: Bucket(*a, directory=str(d), **k)); threading.Thread(target=server.serve_forever, daemon=True).start()
        for scroll in ('clean', 'ghost'):
            c = self.command('ct_' + scroll, 2); c[2] = f'http://127.0.0.1:{server.server_port}/{scroll}/representations/predictions/surfaces/20250101000000-surface-20260413222639-surface-m7-L0-th0.2.zarr'; subprocess.run(c, check=True, stdout=subprocess.DEVNULL, env=env)
        server.shutdown(); server.server_close(); far = 0
        for s in pathlib.Path(self.d, 'ct_ghost/sheets').iterdir(): y, x = (read_tiff(s / f'{k}.tif') for k in 'yx'); ok = x > 0; far = max(far, np.hypot(y[ok] - CENTRE[0], x[ok] - CENTRE[1]).max())
        self.assertLess(far, 370); tif = lambda o: {k: v for k, v in digest(f'{self.d}/{o}').items() if k.endswith('.tif')}; self.assertEqual(tif('ct_clean'), tif('ct_ghost')); self.assertEqual(tif('one'), tif('ct_clean'))

    def test_bulge_is_written_whole(self):
        """one sheet with a bulge, which no plane can take without slipping: where the flattening slips along the sheet the papyrus must still be written"""
        z, x = np.mgrid[:256, :320].astype(float); top = 100 + 100 * np.exp(-((z - 128) ** 2 + (x - 160) ** 2) / 5000); a, b = np.gradient(top); V = np.uint8(255 * (np.abs(np.arange(256)[:, None] - top[:, None]) < 2.6 * np.sqrt(1 + a ** 2 + b ** 2)[:, None]))
        V[:16] = V[-16:] = 0; V[..., :16] = V[..., -16:] = 0; true = np.sqrt(1 + a ** 2 + b ** 2)[16:-16, 16:-16].sum() * 9.362e-4 ** 2; write_zarr(self.d + '/bulge.zarr', V); pathlib.Path(self.d, 'axis.txt').write_text('0 -2000 160\n256 -2000 160\n')
        c = self.command('bulge', 2) + ['--umbilicus', self.d + '/axis.txt']; c[2] = self.d + '/bulge.zarr'; subprocess.run(c, check=True, stdout=subprocess.DEVNULL)
        s = json.loads(pathlib.Path(self.d, 'bulge/index.json').read_text())['sheets']; self.assertEqual(len(s), 1); self.assertGreater(s[0]['area_cm2'], .95 * true)

    def test_handedness_is_decided_once(self):
        """the index says by how much one sense wins; a run takes the sense from the runs on other parts of the scroll, and the surest of them decides"""
        j = json.loads(pathlib.Path(self.d, 'one/index.json').read_text()); self.assertGreater(j['handedness_margin'], 0); names = []
        for k, (h, m) in enumerate(((-1, .004), (1, .001), (1, .002))): names.append(f'{self.d}/vote{k}.json'); pathlib.Path(names[-1]).write_text(json.dumps(dict(handedness=h, handedness_margin=m)))
        for given, want in ((names, -1), (names[1:], 1)):
            subprocess.run(self.command(f'sense{want}', 2) + ['--handedness', *given], check=True, stdout=subprocess.DEVNULL); r = json.loads(pathlib.Path(self.d, f'sense{want}/index.json').read_text()); self.assertEqual((r['handedness'], r['handedness_margin']), (want, None))

    def test_threads(self): self.run_cli('four', 4); self.assertEqual(digest(self.d + '/one'), digest(self.d + '/four'))

    def test_killed_and_resumed(self):
        """killed once with some blocks done, once right after the solve"""
        d = pathlib.Path(self.d, 'killed/work')
        for ready in (lambda: len(list(d.glob('blocks/*.blk'))) >= 2, lambda: (d / 'solve/solution.bin').exists()):
            p = subprocess.Popen(self.command('killed', 2), stdout=subprocess.DEVNULL)
            while p.poll() is None and not ready(): time.sleep(.01)
            self.assertIsNone(p.poll(), 'finished before it could be killed'); p.send_signal(signal.SIGKILL); p.wait()
        self.assertFalse(os.path.exists(self.d + '/killed/index.json')); self.run_cli('killed', 2); self.assertEqual(digest(self.d + '/one'), digest(self.d + '/killed'))
        self.assertEqual(json.loads(pathlib.Path(self.d, 'killed/cost.json').read_text())['starts'], 3)      # the cost adds up all pieces


if __name__ == '__main__': unittest.main()
