#!/usr/bin/env python3
"""Cut through the finished sheets at one height: every sheet in its own colour over the prediction (or the CT volume).

    python view.py OUT Z picture.png [--scale 0.25] [--box Y0:Y1 X0:X1] [--under ZARR] [--level 0]

Good for a quick check by eye: a line that keeps its colour is one sheet, and neighbours never share a colour by mistake.
"""
import argparse, colorsys, json, os, struct, zlib

import numpy as np

from volume import Store, Prediction, TILE


def read_tiff(f):
    """float32 TIFF in deflate strips, as written by sheets.py"""
    with open(f, 'rb') as i: b = i.read()
    u = lambda o, n=4: int.from_bytes(b[o:o + n], 'little'); o = u(4); t = {u(o + 2 + 12 * i, 2): (u(o + 6 + 12 * i), u(o + 10 + 12 * i)) for i in range(u(o, 2))}
    a = lambda k: [t[k][1]] if t[k][0] == 1 else [u(t[k][1] + 4 * i) for i in range(t[k][0])]
    return np.frombuffer(b''.join(zlib.decompress(b[p:p + n]) for p, n in zip(a(273), a(279))), '<f4').reshape(t[257][1], t[256][1])


def grid(d, k=1):
    """z, y, x of a sheet in voxels of the prediction. k: voxels of the file in one of the prediction (index.json, per_prediction_voxel)"""
    g = [read_tiff(f'{d}/{c}.tif') for c in 'zyx']; return g if k == 1 else [np.where(g[2] > 0, (v + .5) / k - .5, -1) for v in g]


def index(out):
    """index.json with the boxes in voxels of the prediction"""
    with open(f'{out}/index.json') as f: j = json.load(f)
    k = j.setdefault('per_prediction_voxel', 1)
    for s in j['sheets']: s['bbox_xyz'] = [[(v + .5) / k - .5 for v in p] for p in s['bbox_xyz']]
    return j


def cut(d, z, k=1):
    """points (y, x) about half a voxel apart where the sheet crosses the height z"""
    Z, Y, X = grid(d, k); ok = X > 0; a, b = Z[:-1], Z[1:]; m = ok[:-1] & ok[1:] & ((a <= z) != (b <= z)); r, c = np.nonzero(m); f = (z - a[r, c]) / (b[r, c] - a[r, c])
    P = np.stack([Y[r, c] + f * (Y[r + 1, c] - Y[r, c]), X[r, c] + f * (X[r + 1, c] - X[r, c])], 1); o = np.argsort(c, kind='stable'); P, r, c = P[o], r[o], c[o]; out = [P]
    for k in range(1, 4):                                            # joined to the crossings of the next column on nearly the same row
        i = np.arange(len(P) - k); n = (c[i + k] == c[i] + 1) & (abs(r[i + k] - r[i]) <= 3); i = i[n]; t = np.linspace(0, 1, 24)[:, None, None]; out.append((P[i] * (1 - t) + P[i + k] * t).reshape(-1, 2))
    return np.concatenate(out)


def plane(path, level, z, box, step):
    """one slice of the volume under the sheets, every `step`-th voxel"""
    s = Store(path); m = json.loads(s(f'{level}/.zarray')); C = m['chunks']; sep = m.get('dimension_separator', '.'); import numcodecs; cod = numcodecs.get_codec(m['compressor']) if m['compressor'] else None; (y0, y1), (x0, x1) = box; out = np.zeros((y1 - y0, x1 - x0), np.uint8)
    from concurrent.futures import ThreadPoolExecutor

    def one(i):
        b = s(f'{level}/' + sep.join(map(str, (z // C[0], *i))))
        if b: a = np.frombuffer(cod.decode(b) if cod else b, m['dtype']).reshape(C)[z % C[0]]; oy, ox = i[0] * C[1], i[1] * C[2]; u, v = max(y0, oy), min(y1, oy + C[1]); p, q = max(x0, ox), min(x1, ox + C[2]); out[u - y0:v - y0, p - x0:q - x0] = a[u - oy:v - oy, p - ox:q - ox]
    with ThreadPoolExecutor(16) as ex: list(ex.map(one, [(i, j) for i in range(y0 // C[1], (y1 - 1) // C[1] + 1) for j in range(x0 // C[2], (x1 - 1) // C[2] + 1)]))
    h, w = (n // step * step for n in out.shape); return out[:h, :w].reshape(h // step, step, w // step, step).mean((1, 3)) if step > 1 else out.astype(float)


def png(f, a):
    raw = b''.join(b'\0' + r.tobytes() for r in a); c = lambda t, d: struct.pack('>I', len(d)) + t + d + struct.pack('>I', zlib.crc32(t + d))
    with open(f, 'wb') as o: o.write(b'\x89PNG\r\n\x1a\n' + c(b'IHDR', struct.pack('>IIBBBBB', a.shape[1], a.shape[0], 8, 2, 0, 0, 0)) + c(b'IDAT', zlib.compress(raw, 9)) + c(b'IEND', b''))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); p.add_argument('out'); p.add_argument('z', type=int); p.add_argument('png'); p.add_argument('--scale', type=float, default=0.25, help='pixels per voxel'); p.add_argument('--box', nargs=2, metavar=('Y0:Y1', 'X0:X1'))
    p.add_argument('--under', help='zarr drawn under the sheets (default: the prediction itself)'); p.add_argument('--level', type=int, default=0); p.add_argument('--min-area', type=float, default=0); p.add_argument('--gain', type=float, default=1.0); a = p.parse_args()
    run = json.load(open(f'{a.out}/work/run.json')) if os.path.isfile(f'{a.out}/work/run.json') else None; j = index(a.out); idx = j['sheets']; idx = [s for s in idx if s['bbox_xyz'][0][2] <= a.z <= s['bbox_xyz'][1][2] and s['area_cm2'] >= a.min_area]
    lo = np.min([s['bbox_xyz'][0] for s in idx], 0); hi = np.max([s['bbox_xyz'][1] for s in idx], 0); box = [[int(v) for v in b.split(':')] for b in a.box] if a.box else [[max(0, int(lo[k]) - 40), int(hi[k]) + 40] for k in (1, 0)]
    step = max(1, round(1 / a.scale)); up = max(1, round(a.scale)); path = a.under or (run and run['input']['prediction']); f = 2 ** a.level; g = plane(path, a.level, a.z // f, [[v // f for v in b] for b in box], max(1, step // f)) if path else np.zeros([(b[1] - b[0]) // step for b in box])
    if not a.under: g = g * .28
    g = np.clip(g * a.gain, 0, 255); im = np.repeat(np.repeat(np.repeat(g[..., None], 3, 2), up, 0), up, 1).astype(np.uint8); k = up / step
    for s in idx:
        n = int(s['name'][1:]); c = np.array(colorsys.hsv_to_rgb(n * 0.61803 % 1, .55 + .4 * (n * 7 % 3) / 2, 1)) * 255; q = np.rint((cut(f"{a.out}/sheets/{s['name']}", a.z, j['per_prediction_voxel']) - [box[0][0], box[1][0]]) * k).astype(int)
        for dy, dx in ((0, 0), (0, 1), (1, 0)): e = q + [dy, dx]; e = e[(e >= 0).all(1) & (e < im.shape[:2]).all(1)]; im[e[:, 0], e[:, 1]] = c
    png(a.png, im); print(a.png, im.shape, len(idx), 'sheets')


if __name__ == '__main__': main()
