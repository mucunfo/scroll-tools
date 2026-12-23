"""Official GrowPatch (vc_grow_seg_from_seed) on the m7 prediction of one block, with normal grids made by vc_gen_normalgrids from the same crop.

usage: growpatch.py BLOCK OUT --bin DIR_WITH_vc_BINARIES [--params extra.json] [--budget CPU_SECONDS] [--jobs 2] [--grids OUT_WITH_GRIDS]

The tool grows one patch per call. Seeds are random surface voxels that no patch grown so far has reached, which is kinder to it than its own random mode
(blind draws, 1000 tries). OUT/tifxyz holds the patches in block voxels, OUT/cost.json one line per round. Stop and start again at any time.
"""
import argparse, glob, os, subprocess, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from common import *
from crop import load
import cost

a = argparse.ArgumentParser(); a.add_argument('block'); a.add_argument('out'); a.add_argument('--bin', required=True); a.add_argument('--gen-normalgrids'); a.add_argument('--params', default='{}'); a.add_argument('--budget', type=float, default=1200); a.add_argument('--jobs', type=int, default=2); a.add_argument('--round', type=int, default=20); a.add_argument('--grids'); a.add_argument('--reach', type=float, default=6); a.add_argument('--wall', type=float, default=1e9, help='stop starting rounds after this many seconds; run again to go on')
a = a.parse_args(); os.makedirs(a.out + '/log', exist_ok=True); log = a.out + '/cost.json'; pred = f'{WORK}/input/{a.block}/pred.zarr'; n = block(a.block)['n']; G = (a.grids or a.out) + '/normal_grids'; Glog = (a.grids or a.out) + '/cost_grids.json'
P0 = json.loads(a.params); grids = P0.get('normal_grid_path', 1) is not None         # "normal_grid_path": null grows without them, and then their cost does not count
if grids and (not os.path.isfile(G + '/metadata.json') or not os.path.isfile(Glog)):
    env = {**os.environ, 'OMP_NUM_THREADS': '2'}
    if cost.run(Glog, 'normal grids', [a.gen_normalgrids or a.bin + '/vc_gen_normalgrids', '-i', pred, '-o', G, '--preview-every', '0'], env=env, stdout=open(a.out + '/log/grids.log', 'w'), stderr=subprocess.STDOUT): sys.exit('normal grids failed, see ' + a.out + '/log/grids.log')
if not os.path.isfile(log): json.dump(json.load(open(Glog))[-1:] if grids else [], open(log, 'w'))
par = {'mode': 'seed', 'generations': 30, 'step_size': 20, 'min_area_cm': 0.02, 'thread_limit': 1, 'cache_size': 600000000, 'normal_grid_path': os.path.abspath(G), 'voxelsize': SCROLLS[block(a.block)['scroll']]['um'], **P0}
if par.get('normal_grid_path') is None: del par['normal_grid_path']
json.dump(par, open(a.out + '/params.json', 'w'), indent=1); vox = np.argwhere(load(a.block, n)[::2, ::2, ::2]).astype(np.int16) * 2; g = np.random.default_rng(0); vox = vox[g.permutation(len(vox))[:400000]]; free = np.ones(len(vox), bool); m = ((vox >= 40) & (vox < n - 40)).all(1); vox, free = vox[m], free[m]
os.makedirs(a.out + '/tifxyz', exist_ok=True)


def reach(d):
    """mark surface voxels a finished patch already covers"""
    from scipy.spatial import cKDTree
    P, ok = read_tifxyz(d); x = sample(P, ok, 6.)[0]
    if len(x): k = np.flatnonzero(free); f = np.isfinite(cKDTree(x).query(vox[k], distance_upper_bound=a.reach)[0]); free[k[f]] = False


done = sorted(os.listdir(a.out + '/tifxyz')); [reach(f'{a.out}/tifxyz/{d}') for d in done]; tried = len(json.load(open(a.out + '/seeds.json'))) if os.path.isfile(a.out + '/seeds.json') else 0; S = json.load(open(a.out + '/seeds.json')) if tried else []
env = {**os.environ, 'OMP_NUM_THREADS': '1', 'OPENBLAS_NUM_THREADS': '1', 'VC_GRID_CACHE_BYTES': '700000000'}
t0 = time.time()
while cost.total(log)['cpu_s'] < a.budget and free.any():
    if time.time() - t0 > a.wall: sys.exit(3)
    k = np.flatnonzero(free); k = k[g.permutation(len(k))[:a.round]]; todo = []
    for i in k: z, y, x = map(int, vox[i]); todo.append((len(S), x, y, z)); S.append([x, y, z]); free[i] = False
    lines = '\n'.join(f'{i} {x} {y} {z}' for i, x, y, z in todo)
    # one process per seed, --jobs at a time; each writes its own folder
    sh = f'printf "%s\\n" "$SEEDS" | xargs -P {a.jobs} -L 1 sh -c \'"$BIN" -v "$PRED" -t "$OUT/tifxyz/s$0" --segment-name "s$0" -p "$OUT/params.json" --rng-seed "$0" --seed "$1" "$2" "$3" > "$OUT/log/s$0.log" 2>&1 || echo "$0 failed"\''
    cost.run(log, f'round{len(S)}', ['bash', '-c', sh], env={**env, 'SEEDS': lines, 'BIN': a.bin + '/vc_grow_seg_from_seed', 'PRED': pred, 'OUT': os.path.abspath(a.out)}, stdout=open(a.out + '/log/rounds.log', 'a'), stderr=subprocess.STDOUT)
    got = [f'{a.out}/tifxyz/s{i}' for i, *_ in todo if os.path.isfile(f'{a.out}/tifxyz/s{i}/x.tif')]; [reach(d) for d in got]; json.dump(S, open(a.out + '/seeds.json', 'w'))
    print(a.block, 'seeds', len(S), 'patches this round', len(got), 'surface still free %.3f' % free.mean(), {q: round(v, 1) for q, v in cost.total(log).items()}, flush=True)
why = 'budget reached' if free.any() else 'no seeds left'; open(a.out + '/done', 'w').write(why); print(a.block, 'finished:', why)
