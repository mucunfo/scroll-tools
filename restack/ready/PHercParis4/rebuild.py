#!/usr/bin/env python3
"""Rebuild the repaired mesh of PHercParis4 from the published fit and the small files next to this one.

    python rebuild.py out/PHercParis4               download the published fit (0.9 GB) and write the repaired mesh
    python rebuild.py out/PHercParis4 --fit FOLDER  the same from x.tif, y.tif, z.tif already on disk
    python rebuild.py out/PHercParis4 --check       only compare a finished mesh with checksums.json

What is stored is how far every node moved along the normal of the published fit, in eighths of a voxel (along.xz), and a
correction for the few nodes that went elsewhere (rest.npz).  Everything is computed in whole numbers of 1/8 voxel, so the
result is the same on every machine: the checksums say so.  Only numpy and tifffile are needed, and imagecodecs for the published files."""
import argparse, hashlib, io, json, lzma, os, sys, time, urllib.request
import numpy as np, tifffile
HERE = os.path.dirname(os.path.abspath(__file__)); ROWS = 64
FIT = 'https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHercParis4/segments/20260926044226-spiral-output-generation-19/mesh/'


def get(name, tries=6):
    for i in range(tries):
        try: return urllib.request.urlopen(urllib.request.Request(FIT + name, headers={'User-Agent': 'restack-rebuild'}), timeout=300).read()
        except Exception as e: err = e; time.sleep(2 * i + 1)
    raise err


def eighths(a): return np.rint(a.astype(np.float64) * 8).astype(np.int32)


def normal(F, ok, r0, r1):
    """unit normal of rows r0..r1 of a grid of whole numbers.  Differences and products are exact, so only one division and one root are rounded, and those are fixed by the standard for floating point"""
    H, L = ok.shape; r, c = np.arange(r0, r1), np.arange(L)
    def side(i, j): v = F[:, i][:, :, j].astype(np.int64); return np.where(ok[i][:, j], v, F[:, r0:r1])
    a = side(r, np.minimum(c + 1, L - 1)) - side(r, np.maximum(c - 1, 0)); b = side(np.minimum(r + 1, H - 1), c) - side(np.maximum(r - 1, 0), c)
    n = np.stack([a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]); d = np.sqrt((n.astype(np.float64) ** 2)[0] + (n.astype(np.float64) ** 2)[1] + (n.astype(np.float64) ** 2)[2]); return n / np.where(d > 0, d, 1)


def moved(F, ok, along):
    """the published nodes F, moved by `along` eighths of a voxel along their normals"""
    M = F.copy()
    for r in range(0, len(ok), ROWS):
        e = min(r + ROWS, len(ok)); M[:, r:e] += np.rint(normal(F, ok, r, e) * along[r:e]).astype(np.int32)
    return M


def encode(F, ok, M):
    """along, and the nodes that need more than that: (flat position, three small numbers)"""
    along = np.zeros(ok.shape, np.int16); D = np.where(ok, M - F, 0)
    for r in range(0, len(ok), ROWS): e = min(r + ROWS, len(ok)); along[r:e] = np.rint((normal(F, ok, r, e) * D[:, r:e]).sum(0))
    R = np.where(ok, M - moved(F, ok, along), 0); at = np.flatnonzero((np.abs(R) > 1).any(0)); return along, at, R.reshape(3, -1)[:, at].astype(np.int16)


def rebuild(F, ok, along, at, rest):
    M = moved(F, ok, along).reshape(3, -1); M[:, at] += rest; return M.reshape(F.shape)


def pack(a):
    """16-bit numbers, all low bytes first and then all high bytes, xz"""
    return lzma.compress(np.frombuffer(a.astype('<i2').tobytes(), np.uint8).reshape(-1, 2).T.tobytes(), preset=6)


def unpack(b, shape): return np.frombuffer(np.frombuffer(lzma.decompress(b), np.uint8).reshape(2, -1).T.tobytes(), '<i2').reshape(shape)


def digest(a, use): return hashlib.sha256(np.where(use, a, 0).astype('<i4').tobytes()).hexdigest()


def save(path, a): tifffile.imwrite(path + '.part', a, compression='zlib', rowsperstrip=16); os.replace(path + '.part', path)


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); a.add_argument('out'); a.add_argument('--fit'); a.add_argument('--check', action='store_true'); a.add_argument('--skip-z', nargs=2, type=int, metavar=('Z0', 'Z1'), help='leave these slices of the published fit empty (for work with a held-out slab)'); a = a.parse_args(); os.makedirs(a.out, exist_ok=True)
    want = json.load(open(f'{HERE}/checksums.json')); state = tifffile.imread(f'{HERE}/state.tif')
    if not a.check:
        X = [None] * 3; ok = None
        for i in (2, 0, 1):
            k = 'xyz'[i]; v = tifffile.imread(f'{a.fit}/{k}.tif' if a.fit else io.BytesIO(get(f'intermediate/tifxyz_normalized/{k}.tif'))).astype(np.float32)
            if ok is None: ok = v > 0
            if a.skip_z and i == 2: ok &= ~((v >= a.skip_z[0]) & (v < a.skip_z[1]))
            X[i] = eighths(np.where(ok, v, 0)); print('read', k, flush=True)
        F = np.stack(X); del X; q = np.load(f'{HERE}/rest.npz'); at = np.cumsum(q['gap'].astype(np.int64)); M = rebuild(F, ok, unpack(open(f'{HERE}/along.xz', 'rb').read(), ok.shape), at, q['rest'].astype(np.int32)); del F
        for k, m in zip('xyz', M): save(f'{a.out}/{k}.tif', np.where(ok, m / np.float32(8), -1).astype(np.float32))
        w = tifffile.imread(f'{a.fit}/windings.tif' if a.fit else io.BytesIO(get('spiral-fit/windings.tif'))).astype(np.int16); save(f'{a.out}/windings.tif', w)
        for k in ('turn_shift', 'state', 'stability'): save(f'{a.out}/{k}.tif', tifffile.imread(f'{HERE}/{k}.tif'))
        box = [[float(m[ok].min() / 8) for m in M], [float(m[ok].max() / 8) for m in M]]; json.dump(dict(format='tifxyz', type='seg', uuid='restack-spiral-output-generation-19', scale=[.05, .05], bbox=box), open(f'{a.out}/meta.json', 'w'), indent=1); del M
    bad = 0
    for k in 'xyz': same = digest(eighths(tifffile.imread(f'{a.out}/{k}.tif')), state > 0) == want[k]; bad += not same; print(k, 'identical' if same else 'DIFFERENT', flush=True)
    sys.exit(f'{bad} of 3 files are not the mesh that was scored' if bad else print(f'{int((state > 0).sum())} repaired nodes identical to the mesh that was scored'))


if __name__ == '__main__': main()
