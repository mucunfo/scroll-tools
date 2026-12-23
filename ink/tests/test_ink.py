"""python -m pytest ink/tests    (synthetic volume, no download, a few seconds)"""
import json, os, pickle, subprocess, sys, zipfile
import numpy as np, pytest
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(HERE))
import controls, ink, net, read, score, sheet as sh
from vol import Volume, write_zarr


def make_volume(path, a, chunk=32):
    os.makedirs(f'{path}/0'); json.dump(dict(zarr_format=2, shape=list(a.shape), chunks=[chunk] * 3, dtype='|u1', compressor=None, fill_value=0, order='C', filters=None, dimension_separator='/'), open(f'{path}/0/.zarray', 'w'))
    for i in np.ndindex(*[-(-n // chunk) for n in a.shape]):
        q = a[tuple(slice(k * chunk, (k + 1) * chunk) for k in i)]; p = np.zeros((chunk,) * 3, np.uint8); p[tuple(slice(0, n) for n in q.shape)] = q; f = f'{path}/0/' + '/'.join(map(str, i)); os.makedirs(os.path.dirname(f), exist_ok=True); open(f, 'wb').write(p.tobytes())


def cylinder(r=60., step=8., n=(24, 20), c=(80., 80.), z0=20., arc=2.4):
    """a piece of a rolled sheet: rows along z, columns around the axis, normal pointing to the axis as in published meshes"""
    z = z0 + step * np.arange(n[0]) * .7; t = np.arange(n[1]) * step * .9 / r; Z, T = np.meshgrid(z, t, indexing='ij'); return np.stack([c[0] + r * np.cos(T), c[1] + r * np.sin(T), Z], -1).astype(np.float32), np.ones(n, bool), step


def test_render_reads_the_right_voxels(tmp_path):
    z, y, x = np.mgrid[:170, :160, :160]; a = np.clip(200 - 4 * np.abs(np.hypot(y - 80, x - 80) - 60), 0, 255).astype(np.uint8); make_volume(tmp_path / 'v', a)
    P, ok, st = cylinder(); A, m = sh.render(P, ok, st, Volume(tmp_path / 'v'), half=6); p = A[:, m].mean(1); assert m.mean() > .8
    assert np.argmax(p) == 6 and abs(p[6] - 199) < 3 and abs(p[2] - 184) < 3 and abs(p[10] - 184) < 3


def test_held_out_range_is_blanked(tmp_path):
    make_volume(tmp_path / 'v', np.full((96, 64, 64), 90, np.uint8)); v = Volume(tmp_path / 'v', hold=[(32.4, 63.5)]); b = v.box((0, 0, 0), (96, 8, 8)); assert (b[32:64] == 0).all() and (b[:32] == 90).all() and (b[64:] == 90).all()


def test_flatten_is_isometric_and_keeps_the_page_unmirrored():
    P, ok, st = cylinder(); s, t = sh.stretch(P, ok, st); assert np.median(s) < .75; n0 = sh.normals(P, ok)[ok]; Q, k, st = sh.flatten(P, ok, st); s, t = sh.stretch(Q, k, st)
    assert abs(np.median(s) - 1) < .02 and abs(np.median(t) - 1) < .02
    inward = lambda P, ok: ((sh.normals(P, ok)[ok][:, :2] * (80 - P[ok][:, :2])).sum(1) > 0).mean(); assert inward(P, ok) > .99 and inward(Q, k) > .95
    q = sh.quads(k); assert np.median((Q[1:, :-1, 2] - Q[:-1, :-1, 2])[q]) > .95 * st                        # the scroll axis runs down the page


def test_normalise_matches_the_training_rule():
    a = np.random.default_rng(0).integers(0, 200, (17, 40, 40)).astype(np.uint8); b = a.astype(float); b = np.clip(b, *np.percentile(b, [1, 99])); m = np.median(b); assert np.abs((b - m) / (1.4826 * np.median(np.abs(b - m))) - net.normalise(a)).max() < 1e-5


def test_checkpoint_reader_refuses_code(tmp_path):
    class Bad:
        def __reduce__(self): return os.system, ('true',)
    with zipfile.ZipFile(tmp_path / 'x.pth', 'w') as z: z.writestr('x/data.pkl', pickle.dumps(Bad()))
    with pytest.raises(pickle.UnpicklingError): net.load_pth(tmp_path / 'x.pth')


def test_rows_score_prefers_rows():
    g = np.random.default_rng(1); um = 9.4; m = np.ones((1700, 1700), bool); page = np.full(m.shape, .1, np.float32); mess = page.copy(); L = 260                       # 2.4 mm letters, 5 mm between rows
    letter = np.zeros((L, 200), bool); letter[:, :40] = letter[:, -40:] = True; letter[L // 2 - 20:L // 2 + 20] = True
    for y in range(120, 1400, 530):
        for x in range(40, 1450, 270):
            page[y:y + L, x:x + 200][letter] = .8; u = g.integers(0, 1400); mess[u:u + L, x:x + 200][letter] = .8
    a, b = score.writing(page, m, um), score.writing(mess, m, um); assert a['row_z'] > 4 and a['row_z'] > b['row_z'] + 3 and a['score'] > b['score'] and score.writing(np.full(m.shape, .1, np.float32), m, um)['score'] == 0


class Dark:
    """stands in for a network: 'ink' is what is darker than the rest"""
    def __init__(self, *_, tile=64, **k): self.tile = 64
    def __call__(self, s): return (s[8] < s.mean() - 20).astype(np.float32)


@pytest.mark.parametrize('gap', [20, 40])
def test_next_winding_is_one_spacing_away(tmp_path, gap):
    """windings 190 and 380 um apart; the wide case has to look deeper than the first sampling"""
    z, y, x = np.mgrid[:140, :330, :330]; r = np.hypot(y - 165, x - 165); a = np.clip(40 + 160 * np.exp(-(((r - 80 + gap / 2) % gap - gap / 2) / 3.) ** 2), 0, 255).astype(np.uint8); make_volume(tmp_path / 'v', a)
    P, ok, st = cylinder(r=80., c=(165., 165.), n=(16, 20)); v = Volume(tmp_path / 'v')
    for side in (1, -1):
        o, d = controls.next_winding(P, ok, st, v, 9.4, side); assert abs(d - gap) <= 2 and abs(np.median(o[3:-3, 3:-3]) - side * gap) <= 3


def test_batch_resumes_and_survives_a_bad_sheet(tmp_path, monkeypatch):
    z, y, x = np.mgrid[:160, :160, :160]; a = np.where(np.abs(np.hypot(y - 80, x - 80) - 60) < 8, 180, 60).astype(np.uint8); a[60:70] //= 2; make_volume(tmp_path / 'vol_9.4um.zarr', a); P, ok, st = cylinder()
    for i in range(3): sh.save(tmp_path / f's/a{i}.tifxyz', P + (0, 0, i), ok, st, f'a{i}')
    os.makedirs(tmp_path / 's/broken'); [open(tmp_path / f's/broken/{c}.tif', 'w').write('no') for c in 'xyz']; monkeypatch.setattr('net.Net', Dark); monkeypatch.setattr(ink, 'model_file', lambda m, d: m); n = []; real = ink.read
    monkeypatch.setattr(ink, 'read', lambda *k: (n.append(k[-1]), real(*k))[1]); arg = ['ink.py', 'batch', str(tmp_path / 's'), str(tmp_path / 'vol_9.4um.zarr'), '-o', str(tmp_path / 'o'), '--min-cm2', '.001']; monkeypatch.setattr(sys, 'argv', arg)
    ink.main(); assert sorted(n) == ['a0', 'a1', 'a2'] and os.path.isfile(tmp_path / 'o/broken/error.txt'); os.remove(tmp_path / 'o/a1/report.json'); n.clear(); ink.main(); assert n == ['a1']
    r = json.load(open(tmp_path / 'o/a0/report.json')); assert r['um'] == 9.4 and os.path.isfile(tmp_path / 'o/a0/a0.png'); Q, k, s = sh.load(tmp_path / 'o/a0/a0.tifxyz'); assert k.any() and len(open(tmp_path / 'o/ranking.csv').readlines()) == 4
