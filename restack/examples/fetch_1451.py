#!/usr/bin/env python3
"""PHerc1451, to be scored against fibres traced by hand: the fit moved into the voxels of the prediction, and the fibres.

    python examples/fetch_1451.py data/PHerc1451        -> fit_1122/  fit_2688/  fit_5952/  fibres/

The fit (GreenTomato5) lives in the 8.64 um scan, prediction and fibres in the 2.399 um scan.  The two scans were registered for this bench by matching 60 cubes of
tomography near each band; the residual is 5 um, half a voxel of the prediction (level 2, 9.6 um).  Each fit_Z is only meant for the slices Z to Z + 384."""
import json, os, sys, time, urllib.parse
import numpy as np, tifffile
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from restacklib import io
from fetch_fit import get
# um in the 2.399 um scan = M (um in the 8.64 um scan) + t, x y z
AFFINE = {1122: ([[-0.9959059328, 0.0264373468, 0.0086923849], [-0.0263550475, -0.9957428623, 0.0058961416], [0.0101313796, 0.0060640767, 0.9963146789]], [48826.139, 47803.684, -2613.657]),
          2688: ([[-0.9961300633, 0.0263497790, 0.0098636597], [-0.0265024611, -0.9958369679, 0.0070826378], [0.0090120971, 0.0062526421, 0.9980986668]], [48808.851, 47782.798, -2633.019]),
          5952: ([[-0.9960439200, 0.0263476302, 0.0098702704], [-0.0263159550, -0.9959113969, 0.0058229762], [0.0102533961, 0.0055196321, 0.9966554290]], [48801.586, 47835.095, -2593.205])}
HF = 'https://huggingface.co/'


def move(src, out, z):
    M, t = (np.array(v) for v in AFFINE[z])
    for w, d in io.fit_folders(src):
        P, _ = io.read_tifxyz(d); ok = (P > 0).all(-1); Q = np.where(ok[..., None], (P * 8.64 @ M.T + t) / 9.596, -1).astype(np.float32); ok &= (Q[..., 2] > z - 100) & (Q[..., 2] < z + 484); r = np.flatnonzero(ok.any(1))
        if ok.sum() < 50: continue
        Q, ok = Q[r[0]:r[-1] + 1], ok[r[0]:r[-1] + 1]; Q[~ok] = -1; e = np.linalg.norm(np.diff(Q, axis=1), axis=-1)[ok[:, 1:] & ok[:, :-1]]; io.write_tifxyz(f'{out}/w{w:03d}', Q, dict(winding=w, scale=[1 / float(np.median(e))] * 2))


if __name__ == '__main__':
    if len(sys.argv) not in (2, 3): raise SystemExit(__doc__)
    o = sys.argv[1]; src = sys.argv[2] if len(sys.argv) > 2 else f'{o}/fit'          # second argument: the fit, when it is already here
    if not os.path.isfile(f'{src}/complete') and len(sys.argv) < 3: import subprocess; subprocess.run([sys.executable, os.path.dirname(os.path.abspath(__file__)) + '/fetch_fit.py', 'PHerc1451', src], check=True)
    for z in AFFINE: move(src, f'{o}/fit_{z}', z)
    L = json.loads(get(HF + 'api/buckets/scrollprize/datasets/tree/spiral/PHerc1451/fibers')); L = [x['path'] for x in (L if isinstance(L, list) else L['entries']) if x['path'].endswith('.json')]; os.makedirs(f'{o}/fibres', exist_ok=True)
    for p in L:
        f = f'{o}/fibres/{p.split("/")[-1]}'
        if not os.path.isfile(f): b = get(HF + 'buckets/scrollprize/datasets/resolve/' + urllib.parse.quote(p)); open(f + '.part', 'wb').write(b); os.replace(f + '.part', f); time.sleep(.3)
    open(f'{o}/complete', 'w').close()
    print(f'{len(L)} fibres, fits for slices {", ".join(f"{z}..{z + 384}" for z in AFFINE)} in {o}')
