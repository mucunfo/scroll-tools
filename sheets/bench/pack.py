"""The sheets of a run in a small folder that can be put on a web page: how ../ready was made.

usage: pack.py RUN OUT [--min-area 1]      RUN is what sheets.py wrote

Keeps the sheets of --min-area cm2 or more, and the whole index.csv with one more column: confidence_p10, the confidence below which the weakest tenth of the grid points of a sheet lies. Coordinates are rounded to an eighth of a voxel of the prediction (1.2 um), confidence to 1/100.
"""
import argparse, csv, json, os
import numpy as np, tifffile

if __name__ == '__main__':
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); a.add_argument('run'); a.add_argument('out'); a.add_argument('--min-area', type=float, default=1.); a = a.parse_args(); kept = area = 0
    os.makedirs(a.out, exist_ok=True); R = list(csv.DictReader(open(f'{a.run}/index.csv')))
    for r in R: c, x = (tifffile.imread(f'{a.run}/sheets/{r["name"]}/{k}.tif') for k in ('confidence', 'x')); r['confidence_p10'] = f'{np.percentile(c[x > 0], 10):.4f}'
    names = list(R[0]); names.insert(names.index('confidence') + 1, names.pop()); w = csv.DictWriter(open(f'{a.out}/index.csv', 'w', newline=''), names, lineterminator='\n'); w.writeheader(); w.writerows(R)
    for r in R:
        if float(r['area_cm2']) < a.min_area: continue
        s, d = f'{a.run}/sheets/{r["name"]}', f'{a.out}/{r["name"]}'; os.makedirs(d, exist_ok=True); m = json.load(open(f'{s}/meta.json')); step = 2 ** m['volume_level'] / 8; kept += 1; area += float(r['area_cm2'])
        if isinstance(m.get('coordinates'), str): m['voxels_of'] = m.pop('coordinates').replace(', voxels of level', ', level')  # runs from before 25 December 2026: VC3D refuses a sheet with a text there
        json.dump(m, open(f'{d}/meta.json', 'w'))
        for c, q in (('x', step), ('y', step), ('z', step), ('confidence', .01)):
            v = tifffile.imread(f'{s}/{c}.tif'); tifffile.imwrite(f'{d}/{c}.tif', np.where(v < 0, v, np.round(v / q) * q).astype(np.float32), compression='zlib', predictor=3, compressionargs=dict(level=9))
    print(f'{a.out}: {kept} sheets, {area:.0f} cm2')
