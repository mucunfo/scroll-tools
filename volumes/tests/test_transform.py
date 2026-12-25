"""The change of coordinates: fit, inverse, and sheets moved with it. No download."""

import glob
import json
import os
import sys

import numpy as np
import pytest
from scipy import ndimage

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
sys.path.insert(0, ROOT)
import fit
import measure
import move
from transform import Transform

SHAPE = (20000, 8000, 8000)
AXIS = [3999.5, 3999.5]
TRUE = dict(
    axis_yx=AXIS,
    moves=[
        [[-40, -3, 0.1, 0, 0.1, 0, 0.05], [0.1, 0, 0.02, 0, 0, 0, 0], [0, 0.01, 0, 0.03, 0, 0, 0]],
        [[-39, -3, 0.1, 0, 0.1, 0, 0.05], [0.1, 0, 0.02, 0, 0, 0, 0], [0, 0.01, 0, 0.03, 0, 0, 0]],
    ],
    seams=[11000],
    seam_width=64,
    rings=dict(r=[0, 300, 1800, 2300], z=[0, 0.1, 0.1, -0.2], outward=[0, 0.9, 0.9, -0.3]),
    helix=dict(period=-1100.0, core=300, cos=0.5, sin=-0.4),
)


def places(n, seed=0):
    rng = np.random.default_rng(seed)
    r, a = 3500 * np.sqrt(rng.random(n)), rng.uniform(0, 2 * np.pi, n)
    return np.stack([rng.uniform(500, 19500, n), AXIS[0] + r * np.sin(a), AXIS[1] + r * np.cos(a)], 1)


def test_there_and_back():
    t, p = Transform(TRUE), places(20000)
    assert np.abs(t.to_new(t.to_old(p)) - p).max() < 1e-3
    assert np.abs(t.to_old(t.to_new(p)) - p).max() < 1e-3
    assert t.to_old(p.reshape(100, 200, 3)).shape == (100, 200, 3)
    assert t.to_new(np.zeros((0, 3))).shape == (0, 3)


def test_the_fit_finds_a_known_transform_through_noise_and_wrong_points():
    truth, new = Transform(TRUE), places(700)
    old = truth.to_old(new) + np.random.default_rng(1).normal(0, 0.1, new.shape)
    old[::50] += 6
    t = Transform(fit.fit(new, old, AXIS))
    assert len(t.seams) == 1 and abs(t.seams[0] - 11000) < 80
    assert abs(t.helix['period'] + 1100) < 10
    p = places(5000, 2)
    p = p[np.abs(p[:, 0] - 11000) > 150]
    assert np.percentile(np.linalg.norm(t.to_old(p) - truth.to_old(p), axis=1), 95) < 0.12


def test_the_fit_adds_nothing_that_is_not_there():
    new = places(700)
    simple = dict(TRUE, moves=TRUE['moves'][:1], seams=[], helix=None, rings=dict(r=[0], z=[0], outward=[0]))
    old = Transform(simple).to_old(new) + np.random.default_rng(1).normal(0, 0.15, new.shape)
    about = fit.fit(new, old, AXIS)
    assert about['seams'] == [] and about['helix'] is None


class Block:
    def __init__(self, a):
        self.a = a

    def box(self, lo, hi):
        return self.a[tuple(slice(p, q) for p, q in zip(lo, hi))]


def test_a_cube_is_found_to_a_fraction_of_a_voxel():
    a = ndimage.gaussian_filter(np.random.default_rng(0).normal(0, 1, (140, 140, 140)), 2)
    a = 120 + 30 * a / a.std()
    b = 100 + 1.2 * (ndimage.shift(a, (3.3, -1.4, 0.6), order=3, mode='reflect') - 120)  # brighter and with more contrast
    old, new = (Block(np.clip(np.rint(v), 1, 255).astype(np.uint8)) for v in (a, b))
    place, _, r, edge = measure.locate(old, new, (70, 70, 70), (1, 0, 0))
    assert not edge and r > 0.99
    assert np.abs(place - (69.5 + np.array([3.3, -1.4, 0.6]))).max() < 0.03


def write_sheet(path, P):
    import tifffile

    os.makedirs(path)
    for k, c in enumerate('zyx'):
        tifffile.imwrite(f'{path}/{c}.tif', P[..., k].astype(np.float32))
    tifffile.imwrite(f'{path}/labels.tif', np.arange(6, dtype=np.uint8).reshape(2, 3))
    with open(f'{path}/meta.json', 'w') as f:
        json.dump(dict(uuid='a', scale=[0.05, 0.05], bbox=[[0, 0, 0], [1, 1, 1]]), f)


def test_a_sheet_goes_there_and_comes_back(tmp_path):
    import tifffile

    about = dict(TRUE, scroll='PHercX', new='20270101000000-9.362um', old='20250101000000-9.362um')
    (tmp_path / 't.json').write_text(json.dumps(about))
    P = np.array([[[5000, 3000, 3000], [5000, 3010, 3000], [-1, -1, -1]], [[12000, 5000, 4000], [12, 3000, 3000], [0, 0, 0]]], float)
    write_sheet(tmp_path / 'a-on-20250101000000-9.4um.tifxyz', P)
    source, there, back = (str(tmp_path / n) for n in ('a-on-20250101000000-9.4um.tifxyz', 'there', 'back'))
    name = str(tmp_path / 't.json')
    move.main([name, 'old-to-new', source, there])
    move.main([name, 'new-to-old', there, back])
    Q, R = (np.stack([tifffile.imread(f'{d}/{c}.tif') for c in 'zyx'], -1) for d in (there, back))
    good = (P > 0).all(-1)
    assert np.allclose(Q[good], Transform(TRUE).to_new(P[good]), atol=0.002)
    assert np.allclose(R[good], P[good], atol=0.005)
    assert (Q[~good] == -1).all() and (R[~good] == -1).all()
    assert (tifffile.imread(f'{there}/labels.tif') == np.arange(6).reshape(2, 3)).all()
    meta = json.load(open(f'{there}/meta.json'))
    assert meta['scale'] == [0.05, 0.05] and meta['moved']['to'].startswith('20270101')
    assert np.allclose(meta['bbox'][1], Q[good].max(0)[::-1])
    with pytest.raises(SystemExit, match='lies on volume 20250101000000'):
        move.main([name, 'new-to-old', source + '/.', str(tmp_path / 'no')])
    with pytest.raises(SystemExit, match='lies on volume 20270101000000'):  # moved twice
        move.main([name, 'old-to-new', there, str(tmp_path / 'no')])
    with pytest.raises(SystemExit, match='exists already'):
        move.main([name, 'old-to-new', source, there])
    os.symlink(there, tmp_path / 'link')
    with pytest.raises(SystemExit):
        move.main([name, 'new-to-old', str(tmp_path / 'link'), there])


def test_points_in_a_text_file(tmp_path, capsys):
    (tmp_path / 't.json').write_text(json.dumps(dict(TRUE, scroll='X', new='1', old='0')))
    p = places(5)
    np.savetxt(tmp_path / 'p.txt', p)
    move.main([str(tmp_path / 't.json'), 'new-to-old', str(tmp_path / 'p.txt'), str(tmp_path / 'q.txt')])
    assert np.allclose(np.loadtxt(tmp_path / 'q.txt'), Transform(TRUE).to_old(p), atol=0.001)
    (tmp_path / 'r.txt').write_text('z,y,x\n\n1000, 3000, 4000\n2000\t3000 4000 # here\n')
    assert move.read_points(tmp_path / 'r.txt').tolist() == [[1000, 3000, 4000], [2000, 3000, 4000]]
    for bad in ('', '1 2\n', '1 2 3 4\n', '1 2 3\na b c\n'):
        (tmp_path / 'r.txt').write_text(bad)
        with pytest.raises(SystemExit):
            move.read_points(tmp_path / 'r.txt')


@pytest.mark.parametrize('path', sorted(glob.glob(f'{ROOT}/transforms/*.json')), ids=os.path.basename)
def test_the_published_transforms(path):
    t = Transform.load(os.path.basename(path)[:-5])
    about = t.about
    depth, height, width = about['new_shape_zyx']
    rng = np.random.default_rng(0)
    r, a = width / 2 * np.sqrt(rng.random(20000)), rng.uniform(0, 2 * np.pi, 20000)
    p = np.stack([rng.uniform(0, depth, 20000), t.axis[0] + r * np.sin(a), t.axis[1] + r * np.cos(a)], 1)
    assert np.abs(t.to_new(t.to_old(p)) - p).max() < 0.001
    assert np.abs(t.shift(p)).max() < 120
    assert about['error']['test']['distance']['median'] < 0.5
    (folder,) = glob.glob(f'{path[:-5]}/*-r1/fit/transform.json')
    with open(folder) as f:
        d = json.load(f)
    M, moving, fixed = (np.array(d[k]) for k in ('transformation_matrix', 'moving_landmarks', 'fixed_landmarks'))
    assert d['fixed_volume'] == about['old'] + '.zarr'
    assert np.median(np.abs(moving @ M[:, :3].T + M[:, 3] - fixed)) < 0.5
    assert np.median(np.linalg.norm(t.to_old(moving[:, ::-1])[:, ::-1] - fixed, axis=1)) < 0.5
