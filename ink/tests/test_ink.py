"""python -m pytest ink/tests    (synthetic volume, no download, a few seconds)"""

import hashlib
import io
import json
import os
import pickle
import sys
import zipfile

import numpy as np
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import controls
import face
import flatten
import ink
import models
import net
import overlay
import rows
import score
import sheet as sheets
from sheet import Sheet
from vol import Volume

CENTRE = 80.0


def write_volume(path, a, chunk=32, level=0):
    meta = dict(zarr_format=2, shape=list(a.shape), chunks=[chunk] * 3, dtype='|u1', compressor=None, fill_value=0)
    meta.update(order='C', filters=None, dimension_separator='/')
    os.makedirs(f'{path}/{level}')
    with open(f'{path}/{level}/.zarray', 'w') as f:
        json.dump(meta, f)
    for index in np.ndindex(*[-(-n // chunk) for n in a.shape]):
        part = a[tuple(slice(k * chunk, (k + 1) * chunk) for k in index)]
        full = np.zeros((chunk,) * 3, np.uint8)
        full[tuple(slice(0, n) for n in part.shape)] = part
        name = f'{path}/{level}/' + '/'.join(map(str, index))
        os.makedirs(os.path.dirname(name), exist_ok=True)
        with open(name, 'wb') as f:
            f.write(full.tobytes())


def rolled(radius=60.0, step=8.0, shape=(24, 20), centre=CENTRE, z0=20.0):
    """A piece of a rolled sheet: rows along z, columns around the axis, front towards the axis as in published meshes."""
    z = z0 + step * np.arange(shape[0]) * 0.7
    t = np.arange(shape[1]) * step * 0.9 / radius
    z, t = np.meshgrid(z, t, indexing='ij')
    points = np.stack([centre + radius * np.cos(t), centre + radius * np.sin(t), z], -1).astype(np.float32)
    return Sheet(points, np.ones(shape, bool), step)


def papyrus(size=160, thickness=8, behind=False):
    """A sheet of papyrus at radius 60. behind: it lies behind the surface at 60 (outside), as under a recto surface."""
    _, y, x = np.mgrid[:size, :size, :size]
    distance = np.hypot(y - CENTRE, x - CENTRE) - 60
    inside = (distance >= 0) & (distance < 2 * thickness) if behind else np.abs(distance) < thickness
    return np.where(inside, 180, 60).astype(np.uint8)


class Dark:
    """Stands in for a network: 'ink' is what is darker than the rest."""

    def __init__(self, *_, **__):
        self.tile = 64

    def __call__(self, slab):
        return (slab[8] < slab.mean() - 20).astype(np.float32)


@pytest.fixture
def run(monkeypatch, tmp_path, capsys):
    """run('batch', ...) with the stand-in network -> what was printed. run.volume is a synthetic scan."""
    a = papyrus()
    a[60:70] //= 2
    write_volume(tmp_path / 'vol_9.4um.zarr', a)
    monkeypatch.setattr('net.Net', Dark)
    monkeypatch.setattr(ink, 'model_file', lambda name, folder: name)

    def call(command, folder, out, *extra):
        small = ('--min-cm2', '.0001', '--min-piece-cm2', '.0001')
        ink.main([command, str(folder), str(tmp_path / 'vol_9.4um.zarr'), '-o', str(out), *small, *extra])
        return capsys.readouterr().out

    return call


def report(folder):
    with open(folder / 'report.json') as f:
        return json.load(f)


# ---------------------------------------------------------------- reading the scan
def test_render_reads_the_right_voxels(tmp_path):
    _, y, x = np.mgrid[:170, :160, :160]
    a = np.clip(200 - 4 * np.abs(np.hypot(y - 80, x - 80) - 60), 0, 255).astype(np.uint8)
    write_volume(tmp_path / 'v', a)
    stack, mask = sheets.render(rolled(), Volume(tmp_path / 'v'), half=6)
    profile = stack[:, mask].mean(1)
    assert mask.mean() > 0.8
    assert np.argmax(profile) == 6
    assert np.allclose(profile[[2, 6, 10]], [184, 199, 184], atol=3)


def test_held_out_range_is_blanked(tmp_path):
    write_volume(tmp_path / 'v', np.full((96, 64, 64), 90, np.uint8))
    block = Volume(tmp_path / 'v', hold=[(32.4, 63.5)]).box((0, 0, 0), (96, 8, 8))
    assert (block[32:64] == 0).all() and (block[:32] == 90).all() and (block[64:] == 90).all()


def test_far_points_do_not_read_what_lies_between(tmp_path, monkeypatch):
    a = np.random.default_rng(0).integers(0, 255, (96, 160, 160), np.uint8)
    write_volume(tmp_path / 'v.zarr', a)
    volume, blocks = Volume(tmp_path / 'v.zarr'), []
    box = volume.box
    monkeypatch.setattr(volume, 'box', lambda lo, hi: (blocks.append(int(np.prod(hi - lo))), box(lo, hi))[1])
    monkeypatch.setattr('vol.MAX_BOX', 10000)
    far = np.random.default_rng(1).uniform(8, 88, (3, 5, 3)).astype(np.float32)  # fewer than 8 pixels, all over the scan
    up = np.broadcast_to(np.float32([1, 0, 0]), far.shape)
    mask = np.ones(far.shape[:2], bool)

    got = volume.sample(far, up, [-2, 0, 2], mask)
    assert max(blocks) <= 10000
    for i in np.ndindex(mask.shape):
        one = np.zeros(mask.shape, bool)
        one[i] = True
        assert (volume.sample(far, up, [-2, 0, 2], one)[(slice(None),) + i] == got[(slice(None),) + i]).all()


# ---------------------------------------------------------------- flattening
def looks_inwards(sheet):
    to_axis = CENTRE - sheet.points[sheet.valid][:, :2]
    return ((sheet.normals()[sheet.valid][:, :2] * to_axis).sum(1) > 0).mean()


@pytest.mark.parametrize('step', [8.0, 2.0])
def test_flatten_is_isometric_and_keeps_the_front(step):
    sheet = rolled(step=step, shape=(int(192 / step), int(160 / step)))
    assert np.median(sheet.stretch()[0]) < 0.75
    flat, pieces, left_out = flatten.flatten(sheet)
    low, high = flat.stretch()
    assert abs(np.median(low) - 1) < 0.02 and abs(np.median(high) - 1) < 0.02 and (pieces, left_out) == (1, 0)
    assert looks_inwards(sheet) > 0.99 and looks_inwards(flat) > 0.95
    down = flat.edges()[1][flat.cells()][:, 2]
    assert np.median(down) > 0.95 * step  # the scroll axis runs down the page
    assert abs(flat.area_cm2(9.4) / sheet.area_cm2(9.4) - 1) < 0.05


def test_flatten_keeps_every_piece_in_its_place():
    sheet = rolled(step=4.0, shape=(48, 40))
    sheet.valid[20:23] = False
    sheet.valid[20:, 15:18] = False
    flat, pieces, _ = flatten.flatten(sheet)
    assert pieces == 3
    assert abs(flat.area_cm2(9.4) / sheet.area_cm2(9.4) - 1) < 0.08
    z = np.where(flat.valid, flat.points[..., 2], np.nan)
    middle = np.nanmean(z[:, :10], 1)
    assert (np.diff(middle[np.isfinite(middle)]) > 0).all()  # pieces above stay above


# ---------------------------------------------------------------- the written side
def axis_file(path, scale=1.0, **meta):
    points = [dict(x=CENTRE * scale, y=CENTRE * scale, z=z * scale) for z in (0, 400)]
    path.write_text(json.dumps(dict(control_points=points, metadata=meta)))
    return str(path)


def test_axis_is_scaled_to_the_scan_that_is_read(tmp_path):
    fine = axis_file(tmp_path / 'u.json', 4.0, voxelsize_um=2.4, volume='20260102150214-2.4um.zarr')
    assert np.allclose(face.load_axis(fine, 'scan.zarr', 9.6)(100.0), CENTRE)
    unsaid = axis_file(tmp_path / 'v.json', 4.0)
    with pytest.raises(SystemExit, match='umbilicus-um'):
        face.load_axis(unsaid, 'scan.zarr', 9.6)
    assert np.allclose(face.load_axis(unsaid, 'scan.zarr', 9.6, file_um=2.4)(100.0), CENTRE)
    index = tmp_path / 'index.json'
    index.write_text(json.dumps(dict(voxel_um=9.6, axis_zyx=[[0, 81, 80], [400, 81, 80]])))
    assert np.allclose(face.load_axis(str(index), 'scan.zarr', 9.6)(100.0), (80, 81))


def test_neighbours_are_turned_the_same_way_and_the_bend_shows_the_inside():
    random = np.random.default_rng(0)
    group, truth = [], []
    for radius in (400.0, 420.0, 440.0):
        for start in range(5):
            sheet = rolled(radius, 10.0, (30, 100), centre=0.0)
            turn = start * 1.2
            x, y = sheet.points[..., 0].copy(), sheet.points[..., 1].copy()
            sheet.points[..., 0] = x * np.cos(turn) - y * np.sin(turn)
            sheet.points[..., 1] = x * np.sin(turn) + y * np.cos(turn)
            over = random.random() < 0.5
            group.append(sheet.turned_over() if over else sheet)
            truth.append(not over)
    sides = face.decide(group, 9.4)
    assert [s.front for s in sides] == truth and all(s.decided for s in sides)
    flat = Sheet(np.stack([*np.meshgrid(np.arange(30.0) * 10, np.arange(30.0) * 10), np.ones((30, 30))], -1), np.ones((30, 30), bool), 10.0)  # fmt: skip
    assert not face.decide([flat], 9.4)[0].decided


def test_density_shows_the_side(tmp_path):
    write_volume(tmp_path / 'v', papyrus(behind=True))
    volume = Volume(tmp_path / 'v')
    good = rolled()
    assert min(face.seat(good, volume, 9.4)) > 50
    assert max(face.seat(good.turned_over(), volume, 9.4)) < -50
    for sheet in (good, good.turned_over()):
        alone = face.decide([sheet], 9.4, volume)[0]  # traced on the back of the papyrus it would look just the same
        assert not alone.decided and alone.front == (sheet is good)
        apart = [Sheet(sheet.points + np.float32([0, 0, i]), sheet.valid, sheet.step) for i in range(5)]
        group = face.decide(apart, 9.4, volume)
        assert all(s.decided and s.front == (sheet is good) and 'seat' in s.evidence['clear'] for s in group)


def test_an_undecided_side_follows_the_density_not_the_grid(tmp_path):
    """A flat sheet has no bend, so its side stays open; the better guess is still where the papyrus is."""
    a = np.full((64, 160, 160), 60, np.uint8)
    a[20:32] = 180
    write_volume(tmp_path / 'v', a)
    x, y = np.meshgrid(np.arange(16.0) * 8 + 10, np.arange(16.0) * 8 + 10)
    flat = Sheet(np.stack([x, y, np.full(x.shape, 32.0)], -1).astype(np.float32), np.ones(x.shape, bool), 8.0)
    for sheet, written_in_front in ((flat, False), (flat.turned_over(), True)):
        side = face.decide([sheet], 9.4, Volume(tmp_path / 'v'))[0]
        assert not side.decided and side.front == written_in_front


# ---------------------------------------------------------------- the networks
def test_normalise_matches_the_training_rule():
    a = np.random.default_rng(0).integers(0, 200, (17, 40, 40)).astype(np.uint8)
    b = np.clip(a.astype(float), *np.percentile(a, [1, 99]))
    expected = (b - np.median(b)) / (1.4826 * np.median(np.abs(b - np.median(b))))
    assert np.abs(expected - net.normalise(a)).max() < 1e-5


def test_checkpoint_reader_refuses_code(tmp_path):
    class Bad:
        def __reduce__(self):
            return os.system, ('true',)

    with zipfile.ZipFile(tmp_path / 'x.pth', 'w') as z:
        z.writestr('x/data.pkl', pickle.dumps(Bad()))
    with pytest.raises(pickle.UnpicklingError):
        net.load_checkpoint(tmp_path / 'x.pth')


def test_two_runs_can_download_the_same_model_at_once(tmp_path, monkeypatch):
    data = b'weights'
    known = models.MODELS['argus-v3']._replace(sha256=hashlib.sha256(data).hexdigest())
    monkeypatch.setitem(models.MODELS, 'argus-v3', known)
    started = []

    class Reply(io.BytesIO):
        def read(self, *size):
            if not started:  # while the first run downloads, a second one starts and finishes
                started.append(1)
                models.model_file('argus-v3', str(tmp_path))
            return super().read(*size)

    monkeypatch.setattr('urllib.request.urlopen', lambda *a, **k: Reply(data))
    path = models.model_file('argus-v3', str(tmp_path))
    assert os.listdir(tmp_path) == ['argus-v3.pth'] and open(path, 'rb').read() == data


def test_views_come_back_to_the_same_place():
    slab = np.random.default_rng(0).random((3, 8, 8))
    assert len(list(models.views(slab, 8))) == 8
    for seen, undo in models.views(slab, 8):
        assert np.array_equal(undo(seen[1]), slab[1])


# ---------------------------------------------------------------- score and controls
def test_rows_score_prefers_rows():
    random = np.random.default_rng(1)
    um, height = 9.4, 260  # letters of 2.4 mm, 5 mm between the rows
    mask = np.ones((1700, 1700), bool)
    page, mess = np.full(mask.shape, 0.1, np.float32), np.full(mask.shape, 0.1, np.float32)
    letter = np.zeros((height, 200), bool)
    letter[:, :40] = letter[:, -40:] = True
    letter[height // 2 - 20 : height // 2 + 20] = True
    for y in range(120, 1400, 530):
        for x in range(40, 1450, 270):
            page[y : y + height, x : x + 200][letter] = 0.8
            u = random.integers(0, 1400)
            mess[u : u + height, x : x + 200][letter] = 0.8
    a, b = score.writing(page, mask, um), score.writing(mess, mask, um)
    assert a['row_z'] > 4 and a['row_z'] > b['row_z'] + 3 and a['score'] > b['score']
    assert score.writing(np.full(mask.shape, 0.1, np.float32), mask, um)['score'] == 0

    found = rows.find_rows(page, mask, um, a['row_angle'])
    assert len(found) == 3
    assert np.allclose(np.diff([r['baseline'] for r in found]), 530 * um / 1000, atol=0.2)
    assert all(abs(np.median(r['letters']) - height * um / 1000) < 0.3 and len(r['letters']) == 6 for r in found)
    assert rows.picture(page, mask, um, a['row_angle'], found).width > 1700


def test_flooded_papyrus_is_not_scored_as_writing():
    page, mask = np.zeros((1600, 4000), np.float32), np.ones((1600, 4000), bool)
    for row in range(200, 1500, 500):
        for col in range(100, 1800, 260):
            page[row : row + 250, col : col + 45] = 0.9
    plain = score.writing(page, mask, 10)
    page[:, 2400:] = 0.9
    page[::7, 2400:] = 0
    spoiled = score.writing(page, mask, 10)
    assert plain['flooded'] == 0
    assert 0.35 < spoiled['flooded'] < 0.5
    assert spoiled['score'] < 1.3 * plain['score']


def test_controls_look_at_letters_not_at_flooded_papyrus():
    """More ink on the right, where the network floods; the letters are on the left."""
    page, mask = np.zeros((1600, 4000), np.float32), np.ones((1600, 4000), bool)
    for row in range(200, 1500, 500):
        for col in range(100, 1300, 260):
            page[row : row + 250, col : col + 45] = 0.9
    page[:, 2400:] = 0.9
    page[::7, 2400:] = 0
    row0, row1, col0, col1 = controls.most_written_window(page, mask, 10, 1400)
    assert (row1 - row0, col1 - col0) == (1400, 1400)
    assert col0 <= 100 and col1 >= 1185  # all five columns of letters, whole
    assert row0 <= 200 and row1 >= 1450
    page[:, :2400] = 0  # no letters at all: the most ink, as before
    assert controls.most_written_window(page, mask, 10, 1400)[2] >= 2400 - 32


@pytest.mark.parametrize('spacing', [11, 13, 16, 20, 30, 40])
def test_winding_spacing_is_one_winding_not_two(spacing):
    """Tight scrolls have 110 to 150 um from winding to winding: 12 to 16 voxels."""
    random = np.random.default_rng(0)
    layer = np.arange(111)[None] - random.uniform(0, spacing, (400, 1))
    from_sheet = (layer + spacing / 2) % spacing - spacing / 2
    density = 40 + 120 * np.exp(-((from_sheet / 3) ** 2)) + random.normal(0, 25, layer.shape)
    assert abs(controls.winding_spacing(density.astype(np.float32), 9.4) - spacing) <= 1


def test_a_control_that_shows_the_ink_of_a_neighbour_does_not_vote():
    shape = 1200, 1200
    mask = np.ones(shape, bool)

    def text(seed, strength=0.9):
        random, page = np.random.default_rng(seed), np.full(shape, 0.05, np.float32)
        for row in range(100, 1000, 400):
            for col in random.choice(np.arange(60, 1100, 20), 9, False):
                page[row : row + 250, col : col + 40] = strength
        return page

    names = 'this sheet', 'wrong side', 'shuffled papyrus', '70 um above', '70 um below', 'next winding in', 'next winding out'
    empty = [text(9, 0.2)] * 3
    maps = [text(1), *empty[:2], text(2), empty[2], text(2), text(3)]
    maps[0][:, 600:] = 0.05  # fewer letters than its neighbour
    lines = controls.table([(n, m, mask) for n, m in zip(names, maps)], 10)
    above, below = lines[3], lines[4]
    assert above['score'] > lines[0]['score']  # it would have failed the page
    assert above['mixed'] and above['repeats_next'] > 0.9 and not below['mixed'] and not lines[1]['mixed']
    assert controls.verdict(lines)['above_controls']

    maps[1] = text(1)  # ink that shows through the papyrus, more of it than on the page
    lines = controls.table([(n, m, mask) for n, m in zip(names, maps)], 10)
    assert lines[1]['score'] > lines[0]['score'] and lines[1]['mixed']
    assert controls.verdict(lines)['above_controls']


def rings(path, size=330, centre=165, gap=20):
    _, y, x = np.mgrid[:140, :size, :size]
    phase = (np.hypot(y - centre, x - centre) - 80 + gap / 2) % gap - gap / 2
    write_volume(path, np.clip(40 + 160 * np.exp(-((phase / 3.0) ** 2)), 0, 255).astype(np.uint8))
    return Volume(path)


def test_next_winding_is_the_same_when_only_the_sheet_around_the_window_is_looked_at(tmp_path):
    volume = rings(tmp_path / 'v')
    sheet = rolled(80.0, step=1.0, centre=165.0, shape=(130, 400), z0=22.0)
    roi = 40, 70, 260, 300
    looked = []
    sample = volume.sample
    volume.sample = lambda points, *a: (looked.append(points.shape[0]), sample(points, *a))[1]
    whole = [controls.next_winding(sheet, volume, 9.4, side)[0] for side in (1, -1)]
    points, looked[:] = sum(looked), []
    *near, spacing = controls.neighbours(sheet, volume, 9.4, roi)
    assert abs(spacing - 20) <= 2 and sum(looked) < points / 3
    for a, b in zip(whole, near):
        assert np.abs(a - b)[roi[0] : roi[1] + 1, roi[2] : roi[3] + 1].max() < 1e-4


@pytest.mark.parametrize('gap', [20, 40])
def test_next_winding_is_one_spacing_away(tmp_path, gap):
    """Windings 190 and 380 um apart; the wide case has to look deeper than the first sampling."""
    volume = rings(tmp_path / 'v', gap=gap)
    sheet = rolled(80.0, centre=165.0, shape=(16, 20))
    for side in (1, -1):
        offset, spacing = controls.next_winding(sheet, volume, 9.4, side)
        assert abs(spacing - gap) <= 2 and abs(np.median(offset[3:-3, 3:-3]) - side * gap) <= 3


# ---------------------------------------------------------------- the command
def test_batch_goes_on_and_survives_a_bad_sheet(tmp_path, run):
    sheet = rolled()
    for i in range(3):
        moved = Sheet(sheet.points + np.float32([0, 0, i]), sheet.valid, sheet.step)
        sheets.save(tmp_path / f's/a{i}.tifxyz', moved, f'a{i}')
    os.makedirs(tmp_path / 's/broken')
    for axis in 'xyz':
        (tmp_path / f's/broken/{axis}.tif').write_text('no')
    assert '3 to go' in run('batch', tmp_path / 's', tmp_path / 'o')
    assert (tmp_path / 'o/broken/error.txt').is_file()
    os.remove(tmp_path / 'o/a1/report.json')
    assert '2 already read, 1 to go' in run('batch', tmp_path / 's', tmp_path / 'o')
    assert report(tmp_path / 'o/a0')['um'] == 9.4 and (tmp_path / 'o/a0/a0.png').is_file()
    assert sheets.load(tmp_path / 'o/a0/a0.tifxyz').valid.any()
    assert len((tmp_path / 'o/ranking.csv').read_text().splitlines()) == 4


def test_a_stopped_page_goes_on_where_it_was(tmp_path, run, monkeypatch):
    sheets.save(tmp_path / 'b.tifxyz', rolled(), 'b')
    options = '--block', '64', '--face', 'front'
    run('read', tmp_path / 'b.tifxyz', tmp_path / 'whole', *options)
    render, calls = sheets.render, []

    def stops(*a, **k):
        calls.append(a)
        if len(calls) == 3:
            raise KeyboardInterrupt
        return render(*a, **k)

    monkeypatch.setattr(sheets, 'render', stops)
    with pytest.raises(KeyboardInterrupt):
        run('read', tmp_path / 'b.tifxyz', tmp_path / 'o', *options)
    run('read', tmp_path / 'b.tifxyz', tmp_path / 'o', *options)
    a, b = ((tmp_path / d / 'b_ink.tif').read_bytes() for d in ('whole', 'o'))
    blocks = np.prod([-(-n // 64) for n in report(tmp_path / 'o')['page_px']])
    assert a == b and len(calls) == blocks + 1  # the two finished blocks were not read again
    assert not (tmp_path / 'o/part').exists()


def test_batch_reads_again_when_anything_changes(tmp_path, run):
    sheet = rolled()
    folder, out = tmp_path / 's', tmp_path / 'o'
    sheets.save(folder / 'a.tifxyz', sheet, 'a')
    changes = [[], ['--um', '8.0'], ['--um', '8.0', '--views', '2'], ['--um', '8.0', '--face', 'back']]
    for extra in changes:
        assert '0 already read, 1 to go' in run('batch', folder, out, *extra)
        assert '1 already read, 0 to go' in run('batch', folder, out, *extra)
    assert report(out / 'a')['um'] == 8.0
    sheets.save(folder / 'a.tifxyz', sheet.scaled(0.5), 'a')  # same name, other sheet: now in voxels of level 1
    assert '0 already read, 1 to go' in run('batch', folder, out, '--mesh-level', '1')


def test_two_sheets_never_share_a_folder(tmp_path, run):
    for name in ('x/y', 'x_y'):
        sheets.save(tmp_path / f's/{name}.tifxyz', rolled(), name)
    run('batch', tmp_path / 's', tmp_path / 'o')
    assert len([d for d in os.listdir(tmp_path / 'o') if (tmp_path / 'o' / d).is_dir()]) == 2


def test_loose_pieces_are_read_and_loss_is_reported(tmp_path, run):
    sheet = rolled()
    sheet.valid[9:11] = False
    sheets.save(tmp_path / 'b.tifxyz', sheet, 'b')
    run('read', tmp_path / 'b.tifxyz', tmp_path / 'o', '--flatten', 'always', '--no-layers')
    r = report(tmp_path / 'o')
    assert r['pieces'] == 2 and r['area_not_read'] < 0.1
    run('read', tmp_path / 'b.tifxyz', tmp_path / 'p', '--flatten', 'always', '--no-layers', '--min-piece-cm2', '.006')
    assert report(tmp_path / 'p')['area_not_read'] > 0.3


def test_undecided_side_gives_both_pictures(tmp_path, run):
    sheets.save(tmp_path / 'b.tifxyz', rolled(), 'b')
    printed = run('read', tmp_path / 'b.tifxyz', tmp_path / 'o', '--face', 'both')
    assert 'not decided' in printed and (tmp_path / 'o/b_other_side.png').is_file()
    assert Volume(tmp_path / 'o/layers.zarr').shape[0] == 33


def test_a_sheet_read_again_keeps_the_side_of_the_batch(tmp_path, run, monkeypatch):
    """Alone, a sheet has fewer cues than in its batch and may come out the other way round."""
    sheets.save(tmp_path / 's/a.tifxyz', rolled(), 'a')
    monkeypatch.setattr(face, 'decide', lambda group, *a, **k: [face.Side(False, True, dict(group=0, clear=['seat']))])
    run('batch', tmp_path / 's', tmp_path / 'o')
    monkeypatch.setattr(face, 'decide', lambda group, *a, **k: [face.Side(True, False, dict(group=0, clear=[]))])
    for where in ('o', 'o/a', 'o/a/report.json'):
        run('read', tmp_path / 's/a.tifxyz', tmp_path / 'again', '--face-from', str(tmp_path / where))
        assert report(tmp_path / 'again')['face'] == 'back' and report(tmp_path / 'again')['face_decided']
    run('read', tmp_path / 'o/a/a.tifxyz', tmp_path / 'saved')  # turned over when it was saved, and it says so
    assert report(tmp_path / 'saved')['face'] == 'front' and report(tmp_path / 'saved')['face_decided']
    sheets.save(tmp_path / 's/b.tifxyz', rolled(), 'b')
    with pytest.raises(SystemExit, match='face-from'):
        run('read', tmp_path / 's/b.tifxyz', tmp_path / 'p', '--face-from', str(tmp_path / 'o'))


def test_controls_look_where_they_are_told(tmp_path, run):
    sheets.save(tmp_path / 'b.tifxyz', rolled(), 'b')
    window = '40', '130', '10', '100'
    run('read', tmp_path / 'b.tifxyz', tmp_path / 'o', '--face', 'front', '--window', *window)
    assert report(tmp_path / 'o')['controls']['window'] == [40, 130, 10, 100]
    seen = []
    inner = controls.run
    try:
        controls.run = lambda *a, **k: (seen.append(k['window']), inner(*a, **k))[1]
        run('read', tmp_path / 'b.tifxyz', tmp_path / 't', '--face', 'front', '--turn', '--window', *window)
    finally:
        controls.run = inner
    height, width = report(tmp_path / 't')['page_px']
    assert seen == [(height - 130, height - 40, width - 100, width - 10)]
    assert report(tmp_path / 't')['controls']['window'] == [40, 130, 10, 100]
    with pytest.raises(SystemExit, match='--window'):
        run('read', tmp_path / 'b.tifxyz', tmp_path / 'w', '--face', 'front', '--window', '900', '999', '0', '99')
    assert not (tmp_path / 'w').exists()  # refused before anything was read
    run('read', tmp_path / 'b.tifxyz', tmp_path / 'u', '--face', 'both', '--controls')
    assert report(tmp_path / 'u')['controls']['side'] in ('page', 'other side')


def test_the_other_side_of_a_page_lies_where_the_turned_sheet_is_read(tmp_path):
    write_volume(tmp_path / 'v', papyrus())
    volume, sheet = Volume(tmp_path / 'v'), rolled()
    sheet.valid[5:9, 3:6] = False
    front, mask = sheets.render(sheet, volume, 8)
    back, back_mask = sheets.render(sheet.turned_over(), volume, 8)
    assert (ink.mirrored(mask, sheet.step) == back_mask).mean() > 0.99
    both = ink.mirrored(mask, sheet.step) & back_mask
    assert np.abs(ink.mirrored(front[8], sheet.step)[both].astype(int) - back[8][both]).max() <= 1


def test_sheet_outside_the_scan_is_refused(tmp_path, run):
    sheets.save(tmp_path / 'b.tifxyz', rolled().scaled(4.0), 'b')
    with pytest.raises(ValueError, match='mesh-level'):
        run('read', tmp_path / 'b.tifxyz', tmp_path / 'o')


# ---------------------------------------------------------------- ink back in the scan
def ink_folder(folder, scan, sheet, page, level=0, **more):
    """what ink.py leaves behind, as far as overlay.py reads it"""
    import tifffile

    os.makedirs(folder)
    sheets.save(folder / 'a.tifxyz', sheet.scaled(2.0**level), 'a')
    tifffile.imwrite(folder / 'a_ink.tif', page)
    (folder / 'report.json').write_text(json.dumps(dict(sheet='a', volume=str(scan), level=level, um=9.4, **more)))


def ramp(sheet, down, across):
    """A page that rises evenly both ways, 0 where the grid has no cells."""
    y, x = np.mgrid[tuple(slice(0, n) for n in sheets.page_size(sheet))]
    h, w = ((n - 1) * sheet.step for n in sheet.valid.shape)
    return np.where((y < h) & (x < w), np.rint(20 + down * y + across * x), 0).astype(np.uint8)


@pytest.mark.parametrize('level', [0, 1])
@pytest.mark.parametrize('down, across', [(1, 0), (0, 1)])
def test_overlay_puts_the_ink_on_the_papyrus(tmp_path, level, down, across):
    """a page that brightens by 1 per pixel: a shift by a pixel, in either direction, is a difference of 1"""
    for k in range(level + 3):
        shape = [-(-n * 2**level // 2**k) for n in (170, 160, 161)]
        write_volume(tmp_path / 'scan', np.zeros(shape, np.uint8), 32, k)
    sheet = rolled()
    page = ramp(sheet, down, across)
    ink_folder(tmp_path / 'o/a', tmp_path / 'scan', sheet, page, level)
    overlay.build([str(tmp_path / 'o/a')], str(tmp_path / 'ink.zarr'), thick=2)

    volume = Volume(tmp_path / 'ink.zarr', level)
    assert volume.shape == Volume(tmp_path / 'scan', level).shape
    a = volume.box((0, 0, 0), volume.shape)
    # sampled along the sheet it gives the page back; 6 voxels off the sheet there is nothing
    stack, mask = sheets.render(sheet, volume, half=6)
    edge = np.zeros_like(mask)
    edge[8:-16, 8:-16] = True
    mask &= edge
    off = stack[6][mask].astype(int) - page[mask]
    # the larger of two values stays, which rounds up: on average under half a pixel, and the same all over the page
    assert mask.sum() > 10000 and np.abs(off).max() <= 2 and -0.1 < off.mean() < 0.9
    assert not stack[0][mask].any() and not stack[12][mask].any()
    # the coarse level keeps the ink: the largest of eight voxels
    b = Volume(tmp_path / 'ink.zarr', level + 1).box((0, 0, 0), [-(-n // 2) for n in a.shape])
    padded = np.pad(a, [(0, n % 2) for n in a.shape])
    eight = padded.reshape(b.shape[0], 2, b.shape[1], 2, b.shape[2], 2).max((1, 3, 5))
    assert (b == eight).all()
    attrs = json.loads((tmp_path / 'ink.zarr/.zattrs').read_text())['multiscales'][0]['datasets']
    assert [d['path'] for d in attrs] == [str(k) for k in range(level, level + 3)]
    assert attrs[0]['coordinateTransformations'][0]['scale'] == [2.0**level] * 3


@pytest.mark.parametrize('axis', [0, 1])
def test_overlay_is_not_half_a_pixel_off(tmp_path, axis):
    """keeping the larger value brightens every page alike; a shift brightens one ramp and darkens the opposite one"""
    write_volume(tmp_path / 'scan', np.zeros((170, 160, 160), np.uint8))
    sheet, off = rolled(), []
    for sign in (1, -1):
        page = ramp(sheet, 1, 0) if axis == 0 else ramp(sheet, 0, 1)
        page = np.where(page, 128 + sign * (page.astype(int) - 128), 0).astype(np.uint8)
        ink_folder(tmp_path / f'{sign}', tmp_path / 'scan', sheet, page)
        overlay.build([str(tmp_path / f'{sign}')], str(tmp_path / f'{sign}.zarr'), thick=2)
        stack, mask = sheets.render(sheet, Volume(tmp_path / f'{sign}.zarr', 0), half=0)
        inner = slice(8, -16), slice(8, -16)
        off.append((stack[0][inner].astype(int) - page[inner])[mask[inner]].mean())
    assert abs(off[0] - off[1]) / 2 < 0.15, off


def test_overlay_of_turned_other_and_moved_pages(tmp_path, run):
    """the ink of this scan lies in the slices 60 to 70, however the page was turned, mirrored or read"""
    sheets.save(tmp_path / 'b.tifxyz', rolled(), 'b')
    for i, extra in enumerate(([], ['--turn'], ['--face', 'both'], ['--face', 'both', '--turn'], ['--depth', '4'])):
        run('read', tmp_path / 'b.tifxyz', tmp_path / f'o{i}', '--flatten', 'never', *extra)
        for other in (False, True):
            out = tmp_path / f'{i}{other}.zarr'
            overlay.build([str(tmp_path / f'o{i}')], str(out), thick=1, other_side=other)
            a = Volume(out, 0).box((0, 0, 0), (160, 160, 160))
            z, y, x = np.nonzero(a > 200)
            assert len(z) and abs(z.mean() - 64.5) < 0.6 and z.min() >= 58 and z.max() <= 71, (extra, other)
            # the front looks to the axis: 4 voxels along its normal is a radius of 56, along that of the back 64
            radius = np.hypot(y - CENTRE, x - CENTRE).mean()
            deep = -4 if report(tmp_path / f'o{i}')['face'] == 'front' else 4
            assert abs(radius - 60 - (deep if '--depth' in extra else 0)) < 0.6


def test_overlay_refuses_a_page_that_is_off_its_sheet(tmp_path):
    write_volume(tmp_path / 'scan', np.zeros((170, 160, 160), np.uint8))
    sheet = rolled()
    ink_folder(tmp_path / 'a', tmp_path / 'scan', sheet, ramp(sheet, 1, 0)[::-1, ::-1])  # as --turn once wrote it
    with pytest.raises(ValueError, match='does not lie on its sheet'):
        overlay.build([str(tmp_path / 'a')], str(tmp_path / 'ink.zarr'))
    assert not (tmp_path / 'ink.zarr').exists()


def test_overlay_replaces_only_what_it_wrote(tmp_path):
    scan, out, sheet = tmp_path / 'scan', tmp_path / 'ink.zarr', rolled()
    write_volume(scan, np.zeros((170, 160, 160), np.uint8))
    (scan / '.zgroup').write_text('{"zarr_format": 2}')
    ink_folder(tmp_path / 'a', scan, sheet, ramp(sheet, 1, 0))
    build = lambda to, **k: overlay.build([str(tmp_path / 'a')], str(to), **k)
    with pytest.raises(ValueError, match='it stays'):
        build(scan, overwrite=True)
    assert Volume(scan, 0).shape == (170, 160, 160)
    build(out)
    with pytest.raises(ValueError, match='exists'):
        build(out)
    build(out, thick=1, overwrite=True)
    before = sorted(p.name for p in tmp_path.iterdir())
    os.rename(scan, tmp_path / 'gone')
    with pytest.raises(FileNotFoundError):
        build(out, overwrite=True)  # it cannot be made again: the old one stays
    assert Volume(out, 0).shape == (170, 160, 160)
    assert len(before) == len(list(tmp_path.iterdir()))


def test_overlay_writes_as_it_goes_up(tmp_path, monkeypatch):
    """sheets one above the other: the same volume as from one pass, with only a few layers of chunks in memory"""
    write_volume(tmp_path / 'scan', np.zeros((1300, 160, 160), np.uint8), 160)
    folders = []
    for i in range(8):
        sheet = rolled(z0=20.0 + 145 * (i * 5 % 8))
        ink_folder(tmp_path / f'o/{i}', tmp_path / 'scan', sheet, ramp(sheet, 1, 0))
        folders.append(str(tmp_path / f'o/{i}'))
    most, paint = [], overlay.Painter.paint

    def watched(self, target, row, col):
        paint(self, target, row, col)
        most.append(len({index[0] for index in target.chunks}))

    monkeypatch.setattr(overlay.Painter, 'paint', watched)
    overlay.build(folders, str(tmp_path / 'some.zarr'))
    assert max(most) <= 4
    monkeypatch.setattr(overlay.Level, 'finish', lambda self, z=None, f=overlay.Level.finish: z is None and f(self))
    overlay.build(folders, str(tmp_path / 'all.zarr'))
    assert max(most) >= 9
    boxes = [Volume(tmp_path / n, 0).box((0, 0, 0), (1300, 160, 160)) for n in ('some.zarr', 'all.zarr')]
    assert boxes[0].any() and (boxes[0] == boxes[1]).all()


def test_a_run_that_shares_the_machine_is_not_tied_to_a_core(monkeypatch):
    import openvino as ov
    from openvino import opset8 as op

    def small(path, tile):
        x = op.parameter([1, 1, net.DEPTH, tile, tile], np.float32)
        return ov.Model([op.sigmoid(op.reduce_mean(x, op.constant([1, 2]), False))], [x])

    monkeypatch.setattr(net, 'build', small)
    monkeypatch.setattr(net.os, 'cpu_count', lambda: 4)
    tied = {n: net.Net('', 64, threads=n, precision='f32').model.get_property('ENABLE_CPU_PINNING') for n in (1, 2, 4)}
    assert tied == {1: False, 2: False, 4: True}
