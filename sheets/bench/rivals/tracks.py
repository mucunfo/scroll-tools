"""Official track chain of ScrollPrize/villa, on the processor: extract_surface_tracks -> build_track_crossings -> grow_track_graph.

usage: tracks.py BLOCK OUT --villa PATH/spiral-fitting [--python PY] [--seeds N] [--batch 50] [--top 10,30,60,100] [--erode 10] [--down 4] [--stride-v 64] [--stride-h 16] [--tracks OUT_WITH_TRACKS]

Growth goes in batches of random seeds, so coverage can be read against effort. A track already covered by a finished patch is not used as a seed again, which is
kinder to the tool than its own blind draw (--reach 0).
OUT/tifxyz holds the patches in block voxels, OUT/log/batchNNN.json the seeds and patches of each batch, OUT/cost.json one line per step. Stop and start again at any time.
"""
import argparse, glob, os, subprocess, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from common import *
import cost

a = argparse.ArgumentParser(); a.add_argument('block'); a.add_argument('out'); a.add_argument('--villa', required=True); a.add_argument('--python', default=sys.executable); a.add_argument('--seeds', type=int, default=400); a.add_argument('--batch', type=int, default=100)
a.add_argument('--top', default='10,30,60,100', help='seeds are the longest TOP %% of the tracks; with a list, the next share starts when the seeds of the one before are used up'); a.add_argument('--erode', type=float, default=10); a.add_argument('--down', type=int, default=4); a.add_argument('--stride-v', type=int, default=64); a.add_argument('--stride-h', type=int, default=16); a.add_argument('--tracks'); a.add_argument('--grow', default='', help='more options for grow_track_graph, separated by commas: --grow=--coarse-mask-mode,support')
a.add_argument('--workers', type=int, default=2); a.add_argument('--budget', type=float, default=1e9, help='stop starting batches after this many processor seconds'); a.add_argument('--wall', type=float, default=1e9, help='stop starting batches after this many seconds; run again to go on'); a.add_argument('--reach', type=float, default=6, help='0: seeds are drawn blindly, as --random-count does')
a = a.parse_args(); os.makedirs(a.out + '/log', exist_ok=True); log = a.out + '/cost.json'; pred = f'{WORK}/input/{a.block}/pred.zarr/0'; n = block(a.block)['n']; T = a.tracks or a.out; db = f'{T}/tracks.dbm'
env = {**os.environ, 'OMP_NUM_THREADS': '2', 'NUMBA_NUM_THREADS': '2'}

if not os.path.isdir(db + '.vctracks'):
    # --slab-workers needs `import sys`, missing in the published script: set it from outside. The strides are constants of the module.
    boot = f"import sys; sys.path.insert(0, {a.villa!r}); import numpy as np; np.random.seed(0); import extract_surface_tracks as m; m.sys = sys; m.yx_stride_v = {a.stride_v}; m.z_chunk_stride_h = {a.stride_h}; " \
           f"m.main(['--backend', 'cpu', '--slab-workers', '{a.workers}', '--kimimaro-parallel', '1', '--downsample-factor', '{a.down}', '--z-min', '0', '--z-max', '{n}', '--predictions', {pred!r}, '--out', {db!r}])"
    rc = cost.run(f'{T}/cost.json', 'extract', [a.python, '-c', boot], env=env, stdout=open(f'{T}/log/extract.log', 'w'), stderr=subprocess.STDOUT)
    rc = rc or cost.run(f'{T}/cost.json', 'crossings', [a.python, f'{a.villa}/build_track_crossings.py', db], env=env, stdout=open(f'{T}/log/crossings.log', 'w'), stderr=subprocess.STDOUT)
    if rc: sys.exit(f'track extraction failed, see {T}/log')
if T != a.out and not os.path.isfile(log): json.dump(json.load(open(f'{T}/cost.json'))[:2], open(log, 'w'))       # the tracks count for every configuration that uses them
os.makedirs(f'{a.out}/tifxyz', exist_ok=True); done = len(glob.glob(f'{a.out}/log/batch*.json')); sys.path.insert(0, a.villa)
import grow_track_graph as gtg, time
t0 = time.time(); why = 'budget reached'
from scipy.spatial import cKDTree
t = gtg.PackedTracks(db + '.vctracks'); order = np.zeros(0, np.int64)
for share in map(float, a.top.split(',')): order = np.concatenate([order, gtg.random_top_arclength_rows(t, random_seed=0, excluded=set(map(int, order)), top_fraction=share / 100)[0]])
off = np.asarray(t.offsets); mid = np.asarray(t.coordinates)[(off[order] + off[order + 1]) // 2].astype(np.float32); free = ((mid >= 40) & (mid < n - 40)).all(1); print(a.block, 'tracks', t.track_count, 'seed tracks', len(order), flush=True)


def reach(names):
    """a track whose middle lies within `--reach` voxels of a finished patch is not a seed any more: growing it again would mostly repeat that patch"""
    for d in names:
        if not os.path.isfile(f'{a.out}/tifxyz/{d}/x.tif'): continue
        P, ok = read_tifxyz(f'{a.out}/tifxyz/{d}'); x = sample(P, ok, 6.)[0]; k = np.flatnonzero(free)
        if len(x) and len(k): free[k[np.isfinite(cKDTree(x).query(mid[k], distance_upper_bound=a.reach)[0])]] = False


for d in range(done): J = json.load(open(f'{a.out}/log/batch{d:03d}.json')); free[np.isin(order, J['seeds'])] = False
if a.reach: reach(os.listdir(f'{a.out}/tifxyz'))
while done * a.batch < a.seeds and cost.total(log)['cpu_s'] < a.budget:
    if time.time() - t0 > a.wall: sys.exit(3)
    f = f'{a.out}/log/grow{done:03d}.log'; before = set(os.listdir(f'{a.out}/tifxyz')); k = np.flatnonzero(free)[:a.batch]; free[k] = False; rows = [int(r) for r in order[k]]
    if not rows: why = 'no seeds left'; break
    # an explicit list: with --random-count the tool goes on until that many patches pass, which could walk through every track
    cost.run(log, f'grow{done:03d}', [a.python, f'{a.villa}/grow_track_graph.py', db + '.vctracks', db + '.crossings.npz', f'{a.out}/tifxyz', '--seeds', *map(str, rows), '--min-valid-vertices', '1', '--min-size', '0.02', '--border-erode-vx', str(a.erode), '--workers', str(a.workers), *filter(None, a.grow.split(','))], env=env, stdout=open(f, 'w'), stderr=subprocess.STDOUT)
    new = sorted(set(os.listdir(f'{a.out}/tifxyz')) - before); json.dump(dict(seeds=rows, patches=new), open(f'{a.out}/log/batch{done:03d}.json', 'w')); done += 1
    if a.reach: reach(new)
    print(a.block, 'seeds', done * a.batch, 'patches', len(new), 'tracks still free %.3f' % free.mean(), {k: round(v, 1) for k, v in cost.total(log).items()}, flush=True)
open(a.out + '/done', 'w').write(why); print(a.block, 'finished:', why)
