#!/usr/bin/env python3
"""The published spiral fit of PHercParis4 (generation 19), its axis and the hand-verified patches in some slices.

    python examples/fetch_paris4.py data/PHercParis4 --z 16640 17024        -> fit/  umbilicus.json  patches/

About 0.9 GB for the fit (its folder on disk is smaller) and a few hundred patches.  All in voxels of 9.6 um: prediction level 2 of the 2.4 um scan.
--skip-z A B leaves out every node and patch point in those slices, for work with a held-out slab."""
import argparse, concurrent.futures as cf, io, json, os, re, time, urllib.parse, urllib.request
import numpy as np, tifffile
S3 = 'https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/'
FIT = 'PHercParis4/segments/20260926044226-spiral-output-generation-19/mesh/'; SET = 'PHercParis4/representations/spiral/20260411134726-spiral-dataset-20261019084150/'


def get(p, tries=6):
    for i in range(tries):
        try: return urllib.request.urlopen(urllib.request.Request(p if p.startswith('http') else S3 + urllib.parse.quote(p), headers={'User-Agent': 'restack-example'}), timeout=120).read()
        except Exception as e: err = e; time.sleep(2 * i + 1)
    raise err


def folders(prefix):
    out, token = [], ''
    while True:
        t = get(f'{S3}?list-type=2&delimiter=/&prefix={urllib.parse.quote(prefix)}{token}').decode(); out += re.findall('<Prefix>([^<]+/)</Prefix></CommonPrefixes>', t); n = re.search('<NextContinuationToken>([^<]+)<', t)
        if not n: return out
        token = '&continuation-token=' + urllib.parse.quote(n[1])


def save(folder, name, a): os.makedirs(folder, exist_ok=True); tifffile.imwrite(f'{folder}/{name}.part', a, compression='zlib', rowsperstrip=16); os.replace(f'{folder}/{name}.part', f'{folder}/{name}')


if __name__ == '__main__':
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); a.add_argument('out'); a.add_argument('--z', nargs=2, type=int, default=(16640, 17024)); a.add_argument('--skip-z', nargs=2, type=int, default=(0, 0), metavar=('A', 'B')); a = a.parse_args(); o, (s0, s1) = a.out, a.skip_z; os.makedirs(o, exist_ok=True)
    if not os.path.isfile(f'{o}/fit/meta.json'):                 # written last: its presence means the download is complete
        z = tifffile.imread(io.BytesIO(get(FIT + 'intermediate/tifxyz_normalized/z.tif'))); bad = ~(z > 0) | ((z >= s0) & (z < s1)); z[bad] = -1; save(f'{o}/fit', 'z.tif', z.astype(np.float32)); del z
        for k in 'xy': v = tifffile.imread(io.BytesIO(get(f'{FIT}intermediate/tifxyz_normalized/{k}.tif'))).astype(np.float32); v[bad] = -1; save(f'{o}/fit', k + '.tif', v); del v
        save(f'{o}/fit', 'windings.tif', tifffile.imread(io.BytesIO(get(FIT + 'spiral-fit/windings.tif'))).astype(np.int16)); json.dump(dict(format='tifxyz', type='seg', uuid='spiral-output-generation-19', scale=[.05, .05]), open(f'{o}/fit/meta.json', 'w'))
    open(f'{o}/umbilicus.json', 'wb').write(get(SET + 'umbilicus.json')); print('fit and axis in', o, flush=True)
    if not os.path.isfile(f'{o}/patches.json'):
        with cf.ThreadPoolExecutor(32) as ex: P = folders(SET + 'verified_patches/'); B = list(ex.map(lambda p: json.loads(get(p + 'meta.json')).get('bbox'), P))
        json.dump([[p, b] for p, b in zip(P, B) if b], open(f'{o}/patches.json', 'w'))
    def patch(p):
        d = f'{o}/patches/{p.rstrip("/").split("/")[-1].replace(".tifxyz", "")}'
        if os.path.isfile(d + '/meta.json'): return
        x, y, z = (tifffile.imread(io.BytesIO(get(f'{p}{k}.tif'))).astype(np.float32) for k in 'xyz'); bad = ~((x > 0) & (y > 0) & (z > 0)) | ((z >= s0) & (z < s1))
        for k, v in zip('xyz', (x, y, z)): v[bad] = -1; save(d, k + '.tif', v)
        m = json.loads(get(p + 'meta.json')); json.dump(dict(format='tifxyz', type='seg', winding=0, scale=m.get('scale', [.05, .05])), open(d + '/meta.json', 'w'))
    L = [p for p, b in json.load(open(f'{o}/patches.json')) if b[1][2] > a.z[0] and b[0][2] < a.z[1]]
    with cf.ThreadPoolExecutor(12) as ex: list(ex.map(patch, L))
    print(f'{len(L)} patches in slices {a.z[0]}..{a.z[1]}')
