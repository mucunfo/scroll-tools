#!/usr/bin/env python3
"""A finished spiral fit to try restack on: the full-winding meshes of GreenTomato5 (Hugging Face, herculaneum-winding-meshes).

    python examples/fetch_fit.py PHerc0814_b1 fit/PHerc0814        # also PHerc0841

Keeps every node about 12 voxels apart and writes one tifxyz folder per turn, numbered from the inside."""
import concurrent.futures as cf, csv, io, json, os, sys, time, urllib.request
import numpy as np, tifffile
URL = 'https://huggingface.co/datasets/GreenTomato5/herculaneum-winding-meshes/resolve/main/'


def get(u, tries=5):
    for i in range(tries):
        try: return urllib.request.urlopen(urllib.request.Request(u, headers={'User-Agent': 'restack-example'}), timeout=90).read()
        except Exception as e: err = e; time.sleep(2 + i)
    raise err


def turn(name, out, r):
    w = int(r['order_inner_to_outer']); d = f'{out}/w{w:03d}'
    if os.path.isfile(d + '/meta.json'): return
    P = [tifffile.imread(io.BytesIO(get(f'{URL}{name}/{r["folder"]}/{k}.tif'))).astype(np.float32) for k in 'xyz']; m = json.loads(get(f'{URL}{name}/{r["folder"]}/meta.json')); s = max(1, round(12 * m['scale'][0])); os.makedirs(d, exist_ok=True)
    for k, a in zip('xyz', P): tifffile.imwrite(f'{d}/{k}.part', a[::s, ::s], compression='zlib'); os.replace(f'{d}/{k}.part', f'{d}/{k}.tif')
    json.dump(dict(format='tifxyz', type='seg', uuid=f'{name}_w{w:03d}', winding=w, scale=[m['scale'][0] / s] * 2), open(d + '/meta.json', 'w'))


if __name__ == '__main__':
    if len(sys.argv) != 3: raise SystemExit(__doc__)
    name, out = sys.argv[1:]; rows = list(csv.DictReader(io.StringIO(get(f'{URL}{name}/windings.csv').decode())))
    with cf.ThreadPoolExecutor(4) as ex: list(ex.map(lambda r: turn(name, out, r), rows))
    n = sum(os.path.isfile(f'{out}/w{int(r["order_inner_to_outer"]):03d}/meta.json') for r in rows)
    if n < len(rows): raise SystemExit(f'only {n} of {len(rows)} turns arrived; run it again')
    open(f'{out}/complete', 'w').close(); print(f'{len(rows)} turns in {out}')
