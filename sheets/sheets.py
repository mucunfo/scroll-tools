#!/usr/bin/env python3
"""Turn the published surface prediction of a whole scroll into clean, separate sheets (tifxyz), on a CPU.

    python sheets.py PREDICTION OUT [--z 3456:4608] [--threads 4]

PREDICTION  OME-Zarr v2 with a binary surface prediction (surface-m7), an https:// address or a local folder
OUT         sheets/NAME/{x,y,z,confidence}.tif + meta.json, index.csv, index.json

Stop it at any time and run the same command again: it goes on from the last finished block.
"""
import argparse, csv, ctypes, json, os, re, resource, shutil, subprocess, sys, threading, time, urllib.request
from concurrent.futures import ThreadPoolExecutor

import numpy as np

from volume import TILE, Papyrus, Prediction

HERE = os.path.dirname(os.path.abspath(__file__))
# Values set on the tuning blocks of bench/PROTOCOL.md. See README.md, "How it works".
BLOCK = dict(radius=10, cap=100, small=12, support=2, thick=1.7, parallel=0.75, offset=3.0, reach=44.0)
SOLVE = dict(spin=0, same=1.0, stack=0.25, mu=1.0, rho=0.6, rounds=200, soft=1.3, power=4.0, conf=0.6, touch=4.0, threads=1, runs=6, sigma=0.5, wave=256, next=0.1, face=1.0, tol=0.01, noise=0.04, doubt=2)
FLAT = dict(step=10.0, fill=14.0, spread=2.5, cg=400, rounds=4)
WEAK = 0.001          # below this share of the evidence the handedness is a guess: 0.0011 in the tuning slab of PHerc0139, 0.0001 to 0.0005 in the slab of PHerc0306B
STACK = np.dtype([('a', '<u4'), ('b', '<u4'), ('up', '<f4'), ('down', '<f4')])


def library():
    so = os.path.join(HERE, 'libsheets.so'); src = [os.path.join(HERE, 'src', f) for f in os.listdir(os.path.join(HERE, 'src'))]
    if not os.path.isfile(so) or os.path.getmtime(so) < max(map(os.path.getmtime, src)):
        print('building libsheets.so', flush=True); subprocess.run(['make', '-s', '-C', HERE], check=True)
    lib = ctypes.CDLL(so); lib.sheets_open.restype = ctypes.c_void_p
    return lib


LIB = None


def call(f, *a):
    err = ctypes.create_string_buffer(400)
    if f(*a, err, 400): raise RuntimeError(err.value.decode())


def load(f):
    with open(f) as i: return json.load(i)


def save(f, v, indent=None):
    """all or nothing: a killed run never leaves half a file"""
    with open(f + '.tmp', 'w') as o: json.dump(v, o, indent=indent)
    os.replace(f + '.tmp', f)


def doubles(v): return (ctypes.c_double * len(v))(*map(float, v))


def say(*a): print(time.strftime('%H:%M:%S'), *a, flush=True)


def peak(): return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1 << 20 if sys.platform != 'darwin' else 1 << 30)


def source(path, level):
    """the volume that the prediction was made on, from the names in the open data bucket: (volume, level with the same grid, voxel of the prediction in um). None = not known"""
    m = re.search(r'(\d{14})-surface-.*-L(\d)-', path.split('/')[-1] + '-'); k = int(m[2]) + level if m else None; u = re.match(r'(https?://[^/]+/)(.+?/)representations/predictions/surfaces/', path)
    if not m or not u: return m and m[1], k, None
    try:
        with urllib.request.urlopen(f'{u[1]}?list-type=2&delimiter=/&prefix={u[2]}volumes/{m[1]}-', timeout=60) as r: v = re.findall(r'<Prefix>[^<]*/([^<]*-([\d.]+)um-[^<]*?)(?:\.zarr)?/</Prefix>', r.read().decode())
        v.sort(key=lambda e: len(e[0])); return (v[0][0], k, float(v[0][1]) * 2 ** k) if v else (m[1], k, None)          # the shortest name: the others are copies in other formats
    except OSError: return m[1], k, None


class Cost(threading.Thread):
    """what the run has used so far, written every few seconds, so that the pieces of a run that was killed add up"""

    def __init__(self, work, vol, threads):
        super().__init__(daemon=True); os.makedirs(f'{work}/cost', exist_ok=True); self.dir = f'{work}/cost'; self.file = f'{self.dir}/{time.time_ns()}.json'; self.vol = vol; self.threads = threads; self.t0 = time.time(); self.c0 = time.process_time(); self.end = threading.Event(); self.start()

    def note(self): save(self.file, dict(seconds=time.time() - self.t0, processor_seconds=time.process_time() - self.c0, peak_gb=peak(), bytes_read=self.vol.stats['bytes'] + (self.vol.papyrus.bytes if self.vol.papyrus else 0), threads=self.threads))

    def run(self):
        self.note()
        while not self.end.wait(5): self.note()

    def total(self):
        self.end.set(); self.join(); self.note(); p = [load(f'{self.dir}/{f}') for f in sorted(os.listdir(self.dir)) if f.endswith('.json')]
        return {**{k: sum(q[k] for q in p) for k in ('seconds', 'processor_seconds', 'bytes_read')}, 'peak_gb': max(q['peak_gb'] for q in p), 'threads': self.threads, 'starts': len(p)}


def read_axis(f, scale):
    """umbilicus.json of the open data ({control_points: [{x, y, z}]}) or a text file with z y x per line"""
    if f.endswith('.json'): q = np.array([[p['z'], p['y'], p['x']] for p in load(f)['control_points']], float)
    else: q = np.loadtxt(f, ndmin=2)
    return q[np.argsort(q[:, 0])] * scale


def sense(v):
    """handedness given by hand (1 or -1), or voted by the index.json of other parts of the same scroll, each with the margin that it was sure by"""
    if v[0] in ('1', '+1', '-1'): return int(v[0])
    t = 0
    for f in v: i = load(f); t += (i.get('handedness') or 0) * (i.get('handedness_margin') or 0)
    if not t: raise SystemExit('--handedness: these runs do not say which way the scroll is wound')
    return 1 if t > 0 else -1


def stage_blocks(vol, work, box, nt, threads):
    """1. blocks -> surfels and atoms"""
    size = nt * TILE; os.makedirs(f'{work}/blocks', exist_ok=True)
    grid = [(z, y, x) for z in range(box[0][0] // size * size, box[0][1], size) for y in range(box[1][0] // size * size, box[1][1], size) for x in range(box[2][0] // size * size, box[2][1], size)]
    name = lambda o: f'{work}/blocks/{o[0]:06d}_{o[1]:06d}_{o[2]:06d}.blk'
    todo = [o for o in grid if not (os.path.isfile(name(o)) or os.path.isfile(name(o) + '.empty'))]; par = doubles(BLOCK.values()); t0 = time.time(); done = [0]; gate = threading.Semaphore(threads); lock = threading.Lock()

    def one(o):
        b = vol.block([k - TILE for k in o], [nt + 2] * 3, box)
        if b is None or not b[TILE:-TILE, TILE:-TILE, 8:-8].any(): save(name(o) + '.empty', 0)
        else:
            with gate: call(LIB.sheets_block, b.ctypes.data_as(ctypes.c_void_p), (ctypes.c_int32 * 3)(*[nt + 2] * 3), (ctypes.c_int32 * 3)(*o), par, name(o).encode())
        with lock:
            done[0] += 1
            if done[0] % max(1, len(todo) // 40) == 0 or done[0] == len(todo): say(f'blocks {len(grid) - len(todo) + done[0]}/{len(grid)}  {time.time() - t0:.0f} s, {vol.stats["bytes"] / 1e6:.0f} MB read, peak memory {peak():.2f} GB')
    with ThreadPoolExecutor(threads + 1) as ex: list(ex.map(one, todo))          # one more than the cores: somebody is always reading
    return [name(o) for o in grid if os.path.isfile(name(o))]


def stage_links(work, blocks, threads):
    """2. evidence that crosses block faces"""
    link = [b[:-3] + 'lnk' for b in blocks]; txt = '\n'.join(blocks).encode()
    with ThreadPoolExecutor(threads) as ex: list(ex.map(lambda i: os.path.isfile(link[i]) or call(LIB.sheets_link, txt, ctypes.c_uint(i), link[i].encode()), range(len(blocks))))
    return link


def solution(f):
    """header of the solution file: numbers needed for the index"""
    b = np.memmap(f, np.uint8, 'r'); o = 0

    def rd(t, n):
        nonlocal o; t = np.dtype(t); a = np.frombuffer(b[o:o + t.itemsize * n], t); o += a.nbytes; return a
    ns, na, nx, spin, nk = map(int, rd('<i4', 5)); ax = rd('<f8', 3 * nx).reshape(3, nx).T; start = rd('<u4', ns + 1); rd('<u4', na); wind = rd('<i4', na); conf = rd('u1', na); rd('i1', na)
    return ns, spin, ax, start, wind, conf, rd(STACK, nk)


def stage_export(work, out, blocks, box, um, min_cm2, threads, up=1, where=None, axis_from='found', margin=None):
    """4. every sheet laid flat and written as tifxyz"""
    f = f'{work}/solve/solution.bin'; ns, spin, ax, start, wind, conf, stack = solution(f); k2 = (um * 1e-4) ** 2; err = ctypes.create_string_buffer(400); h = LIB.sheets_open('\n'.join(blocks).encode(), f.encode(), err, 400)
    if not h: raise RuntimeError(err.value.decode())
    os.makedirs(f'{out}/sheets', exist_ok=True); par = doubles([*FLAT.values(), min_cm2 / k2, *(b[0] for b in box), *(b[1] for b in box), um, up]); rows = {}; stop = threading.Event()

    def one(i):
        if stop.is_set(): return                                     # sheets come in order of size: past the first small ones nothing is left
        d = f'{out}/sheets/s{i:05d}'; j = f'{work}/export/s{i:05d}.json'
        if os.path.isfile(j): rows[i] = load(j); return
        info = (ctypes.c_double * 14)(); call(LIB.sheets_export, ctypes.c_void_p(h), i, par, d.encode(), f's{i:05d}'.encode(), info)
        if where and info[0] * k2 >= min_cm2: save(f'{d}/meta.json', {**load(f'{d}/meta.json'), **where})
        r = dict(zip(('area', 'rows', 'cols', 'stretch', 'stretch95', 'z0', 'y0', 'x0', 'z1', 'y1', 'x1', 'confidence', 'surfels', 'atoms'), info)); save(j, r); rows[i] = r
    os.makedirs(f'{work}/export', exist_ok=True); size = sheet_area(work, blocks, start) * k2; n = int((size >= 0.7 * min_cm2).sum())
    with ThreadPoolExecutor(threads) as ex: list(ex.map(one, range(n)))
    LIB.sheets_close(ctypes.c_void_p(h)); keep = [i for i in sorted(rows) if rows[i]['area'] * k2 >= min_cm2]; name = {i: f's{i:05d}' for i in keep}
    on = {i: [] for i in keep}; under = {i: [] for i in keep}; per = 58 * k2 / 2        # one vote is one surfel looking at the other sheet; both sides vote
    for a, b, over, below in stack.tolist():
        if a in on and b in on and over + below >= 20:
            lo, hi, w = (a, b, over) if over >= below else (b, a, below); r = dict(overlap_cm2=round((over + below) * per, 4), agreement=round(w / (over + below), 3)); on[lo].append(dict(sheet=name[hi], **r)); under[hi].append(dict(sheet=name[lo], **r))
    idx = []; finer = lambda v: (v + .5) * up - .5 if up != 1 else v
    for i in keep:
        r = rows[i]; w = wind[start[i]:start[i + 1]]; v = np.bincount(w - w.min()); big = lambda q: sorted(q, key=lambda e: -e['overlap_cm2'])
        idx.append(dict(name=name[i], area_cm2=round(r['area'] * k2, 4), confidence=round(r['confidence'], 4), winding=int(v.argmax() + w.min()), rows=int(r['rows']), cols=int(r['cols']), stretch_median=round(r['stretch'], 4), stretch_p95=round(r['stretch95'], 4),
                        bbox_xyz=[[round(finer(r[k]), 1) for k in ('x0', 'y0', 'z0')], [round(finer(r[k]), 1) for k in ('x1', 'y1', 'z1')]], outside=big(on[i]), inside=big(under[i])))
    for d in os.listdir(f'{out}/sheets'):                            # left by an earlier run with other settings
        if re.fullmatch(r's\d{5}', d) and d not in name.values(): shutil.rmtree(f'{out}/sheets/{d}')
    save(f'{out}/index.json', dict(voxel_um=um, per_prediction_voxel=up, **(where or {}), axis_zyx=np.round(ax, 1).tolist(), axis_from=axis_from, handedness=None if axis_from == 'outside the box' else spin, handedness_margin=margin if axis_from != 'outside the box' else None, sheets=idx), 1)
    with open(f'{out}/index.csv', 'w', newline='') as c:
        w = csv.writer(c); w.writerow(['name', 'area_cm2', 'confidence', 'winding', 'rows', 'cols', 'stretch_median', 'z_min', 'z_max', 'next_sheet_outside', 'next_sheet_inside'])
        for r in idx: w.writerow([r['name'], r['area_cm2'], r['confidence'], r['winding'], r['rows'], r['cols'], r['stretch_median'], r['bbox_xyz'][0][2], r['bbox_xyz'][1][2], *(' '.join(e['sheet'] for e in r[k][:3]) for k in ('outside', 'inside'))])
    return idx


def sheet_area(work, blocks, start):
    """voxels^2 of every sheet, by its atoms"""
    f = f'{work}/solve/solution.bin'; b = np.memmap(f, np.uint8, 'r'); ns, na, nx, _, _ = np.frombuffer(b[:20], '<i4'); o = 20 + 24 * int(nx) + 4 * (int(ns) + 1); atom = np.frombuffer(b[o:o + 4 * int(na)], '<u4')
    head = np.dtype([('m', 'S4'), ('o', '<i4', 3), ('t', '<i4', 3), ('surfels', '<u4'), ('atoms', '<u4'), ('edges', '<u4'), ('cross', '<u4'), ('pitch', '<f4'), ('vox', '<u4')]); rec = np.dtype([('c', '<f4', 3), ('n', '<f4', 3), ('area', '<f4'), ('first', '<u4'), ('count', '<u4')])
    area = np.concatenate([np.fromfile(p, rec, int(np.fromfile(p, head, 1)['atoms'][0]), offset=head.itemsize)['area'] for p in blocks]); return np.add.reduceat(area[atom], start[:-1]) if na else np.zeros(0)


def main(argv=None):
    global LIB
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); p.add_argument('prediction'); p.add_argument('out')
    for k in 'zyx': p.add_argument(f'--{k}', metavar='FROM:TO', help='part of the volume, in voxels of the prediction (default: all)')
    p.add_argument('--threads', type=int, default=os.cpu_count()); p.add_argument('--um', type=float, help='voxel size of the prediction in micrometres (found by itself for the open data bucket)'); p.add_argument('--level', type=int, default=0, help='zarr level (default 0)')
    p.add_argument('--umbilicus', help='scroll axis: umbilicus.json, or text with z y x per line (default: found from the sheets)'); p.add_argument('--umbilicus-scale', type=float, default=1.0, help='axis coordinates times this = prediction voxels')
    p.add_argument('--handedness', nargs='+', metavar='SENSE', help='which way the scroll is wound: 1, -1, or the index.json of runs on other parts of the same scroll, which vote (default: found in every run by itself)')
    p.add_argument('--coords', choices=('volume', 'prediction'), default='volume', help='write the sheets in voxels of the CT volume at level 0, as the published segments are (default), or in voxels of the prediction. The same where the prediction was made on level 0')
    p.add_argument('--min-area', type=float, default=0.1, metavar='CM2'); p.add_argument('--step', type=float, default=FLAT['step'], help='grid step of the tifxyz in voxels (default 10)'); p.add_argument('--threshold', type=float, default=0, help='sheet = prediction above this (default 0: the published ones are 0 / 255)')
    p.add_argument('--ct', metavar='ZARR', help='masked CT volume that the prediction was made on. What the prediction shows where the CT is 0, outside the scroll, is dropped (default: found by itself for the open data bucket; "none": keep everything)')
    p.add_argument('--cache', help='keep the downloaded chunks in this folder'); p.add_argument('--clean', action='store_true', help='delete the work folder when done'); p.add_argument('--set', action='append', default=[], metavar='NAME=VALUE', help='change an internal parameter')
    a = p.parse_args(argv); a.prediction = a.prediction.rstrip('/'); FLAT['step'] = a.step
    for s in a.set:
        k, v = s.split('='); g = next((g for g in (BLOCK, SOLVE, FLAT) if k in g), None)
        if g is None: p.error(f'no parameter {k}')
        g[k] = float(v)
    if a.handedness: SOLVE['spin'] = float(sense(a.handedness))
    LIB = library(); name, lv, um = source(a.prediction, a.level); ct = None if a.ct == 'none' else a.ct or (f'{a.prediction.split("/representations/")[0]}/volumes/{name}.zarr' if um else None)
    vol = Prediction(a.prediction, a.level, a.threshold, a.cache, papyrus=Papyrus(ct, lv or 0, a.cache and f'{a.cache}/ct') if ct else None); box = [[0, n] for n in vol.shape]
    for k, s in enumerate((a.z, a.y, a.x)):
        if s: u, v = s.split(':'); box[k] = [max(0, int(u or 0)), min(vol.shape[k], int(v or vol.shape[k]))]
    um = a.um or um; up = 2 ** (lv or 0) if a.coords == 'volume' else 1
    if not um: p.error('voxel size unknown: give --um')
    where = dict(volume=name, volume_level=lv, prediction=a.prediction, prediction_voxel_um=round(um, 6), voxels_of='the prediction, volume unknown' if lv is None else f'{name}, level {0 if up != 1 or not lv else lv}')      # not "coordinates": VC3D has a field of that name, an object, and refuses the sheet when it finds a text there
    work = f'{a.out}/work'; os.makedirs(work, exist_ok=True); axis = read_axis(a.umbilicus, a.umbilicus_scale) if a.umbilicus else np.zeros((0, 3)); nt = 9; b1 = dict(prediction=a.prediction, level=a.level, threshold=a.threshold, ct=ct, box=box, block=BLOCK); join = ('conf', 'touch', 'face', 'doubt'); b2 = dict(solve={k: v for k, v in SOLVE.items() if k != 'threads' and k not in join}, axis=axis.tolist()); bj = {k: SOLVE[k] for k in join}; b3 = dict(flat=FLAT, min_area=a.min_area, um=um, up=up, meta=2); f = f'{work}/run.json'
    old = load(f) if os.path.isfile(f) else None
    if old and old['input'] != json.loads(json.dumps(b1)): p.error(f'{work} belongs to a run with other input or block parameters; use another OUT or delete it')
    if old and old['solve'] != json.loads(json.dumps(b2)): subprocess.run(['rm', '-rf', f'{work}/solve', f'{work}/export'], check=True)
    elif old and old.get('join') != bj: subprocess.run(['rm', '-rf', f'{work}/solve/solution.bin', f'{work}/export'], check=True)   # the winding numbers stay
    elif old and old['export'] != json.loads(json.dumps(b3)): subprocess.run(['rm', '-rf', f'{work}/export'], check=True)
    save(f, dict(input=b1, solve=b2, join=bj, export=b3)); t0 = time.time(); cost = Cost(work, vol, a.threads); say(f'{a.prediction.split("/")[-1]}  box zyx {box}  {um:g} um  {a.threads} threads')
    blocks = stage_blocks(vol, work, box, nt, a.threads)
    if not blocks: raise SystemExit('nothing in this box')
    link = stage_links(work, blocks, a.threads); say(f'links done, {time.time() - t0:.0f} s'); sol = f'{work}/solve/solution.bin'
    if not os.path.isfile(sol):
        os.makedirs(f'{work}/solve', exist_ok=True)
        SOLVE['threads'] = a.threads; info = (ctypes.c_double * 8)(); q = np.ascontiguousarray(axis, np.float64); call(LIB.sheets_solve, '\n'.join(blocks).encode(), '\n'.join(link).encode(), doubles(SOLVE.values()), len(q), q.ctypes.data_as(ctypes.c_void_p), (sol + '.tmp').encode(), None, info); save(f'{work}/solve/axis.json', 'given' if len(axis) else 'outside the box' if info[4] else 'found'); save(f'{work}/solve/margin.json', None if info[5] < 0 else round(info[5], 6)); os.replace(sol + '.tmp', sol)
        say(f'{int(info[0])} atoms, handedness {int(info[1]):+d}, {100 * info[2]:.1f} % of the evidence kept, sheet spacing {info[3] * um:.0f} um, {time.time() - t0:.0f} s, peak memory {peak():.2f} GB')
    axis_from = load(f'{work}/solve/axis.json') if os.path.isfile(f'{work}/solve/axis.json') else 'found'
    margin = load(f'{work}/solve/margin.json') if os.path.isfile(f'{work}/solve/margin.json') else None
    if axis_from != 'outside the box' and margin is not None and margin < WEAK: say(f'NOTE: which way the scroll is wound is not settled here: one sense explains only {100 * margin:.3f} % more of the evidence than the other. Decide it once for the whole scroll and give it with --handedness')
    if axis_from == 'outside the box': say('NOTE: the core of the scroll does not seem to be in this box. The sheets are cut as usual, but which way the winding numbers run cannot be seen from here; if you know the axis, give it with --umbilicus')
    idx = stage_export(work, a.out, blocks, box, um, a.min_area, a.threads, up, where, axis_from, margin); used = cost.total(); A = [r['area_cm2'] for r in idx]; say(f'{len(idx)} sheets, {sum(A):.1f} cm2, largest {max(A, default=0):.1f} cm2, {sum(x >= 4 for x in A)} of 4 cm2 or more | {used["seconds"]:.0f} s, {used["processor_seconds"]:.0f} processor s in {used["starts"]} start{"s" * (used["starts"] > 1)}, peak memory {used["peak_gb"]:.2f} GB')
    save(f'{a.out}/cost.json', used)
    if a.clean: subprocess.run(['rm', '-rf', work], check=True)


if __name__ == '__main__': main()
