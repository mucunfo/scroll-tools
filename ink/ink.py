#!/usr/bin/env python3
"""Read ink on CPU from a sheet of papyrus.

  ink.py read  SHEET VOLUME -o OUT      one tifxyz sheet -> flattened layers, ink map, picture with a 1 cm bar
  ink.py batch FOLDER VOLUME -o OUT     every tifxyz under FOLDER; can be stopped and started again; sorts by how much looks like writing

SHEET, FOLDER and VOLUME (OME-Zarr) may be local or, for SHEET and VOLUME, http(s):// or s3://. Only the chunks a sheet crosses are read.
"""
import argparse, hashlib, html, json, os, re, sys, threading, time, traceback
os.environ.setdefault('OMP_NUM_THREADS', '1')
import numpy as np
import controls, figure as fg, score, sheet as sh
from read import MODELS, infer, model_file
from vol import Store, Volume, write_zarr

FRONT_OUTWARD = False                                             # grid normals of the published meshes point to the scroll axis; the written face is on that side


def voxel_um(path, level):
    m = re.search(r'(\d+(?:\.\d+)?)um', str(path)); return float(m.group(1)) * 2 ** level if m else None


def axis_line(path, level):
    """umbilicus.json {control_points: [{x, y, z}]} -> function z -> (x, y), in voxels of this level."""
    j = json.loads(Store(os.path.dirname(path) or '.')(os.path.basename(path))); q = j.get('control_points') or j; q = sorted((c['z'], c['x'], c['y']) for c in q); z, x, y = (np.array(k, float) / 2 ** level for k in zip(*q))
    return lambda t: np.stack([np.interp(t, z, x), np.interp(t, z, y)], -1)


def guess_axis(paths, f, slab=1500., n=40):
    """Scroll axis from the sheets themselves: the line their normals point to. None unless the sheets go around it."""
    g = np.random.default_rng(0); X = []; N = []
    for p in paths:
        try: P, ok, _ = sh.load(p)
        except Exception: continue
        k = sh.normals(P, ok); i = np.argwhere(ok & (np.hypot(k[..., 0], k[..., 1]) > .5))
        if len(i): i = tuple(i[g.choice(len(i), min(n, len(i)), False)].T); X.append(P[i] * f); N.append(k[i][:, :2])
    if not X: return None
    X, N = np.concatenate(X).astype(float), np.concatenate(N).astype(float); N /= np.linalg.norm(N, axis=1, keepdims=True); T = np.c_[-N[:, 1], N[:, 0]]; z0, z1 = X[:, 2].min(), X[:, 2].max(); C = []
    for z in np.linspace(z0, z1, max(2, int((z1 - z0) / slab) + 1)):
        m = np.abs(X[:, 2] - z) < slab; t, b = T[m], (T[m] * X[m, :2]).sum(1); w = np.ones(m.sum())
        if m.sum() < 60: continue
        for _ in range(30):
            c = np.linalg.lstsq(t * w[:, None], b * w, rcond=None)[0]; w = 1 / np.sqrt(np.maximum(np.abs(t @ c - b), 20))
        a = np.arctan2(*(X[m, :2] - c).T); cover = (np.histogram(a, 24, (-np.pi, np.pi))[0] > .004 * m.sum()).mean(); C.append((z, *c, cover))
    C = np.array(C)
    if not len(C) or np.median(C[:, 3]) < .6: return None
    C = C[C[:, 3] >= .5]; return lambda t: np.stack([np.interp(t, C[:, 0], C[:, 1]), np.interp(t, C[:, 0], C[:, 2])], -1)


def facing(P, ok, axis):
    """Share of the sheet whose normal points away from the scroll axis."""
    n = sh.normals(P, ok)[ok]; q = P[ok]; d = q[:, :2] - axis(q[:, 2]); return float(((n[:, :2] * d).sum(1) > 0).mean())


def prepare(path, a, axis):
    """Load, scale to the level that is read, keep the free part, flatten when needed, turn the written face to the front."""
    P, ok, st = sh.load(path); f = 2 ** a.level; P = P / f; st = st / f
    if a.mesh_level: P = P * 2 ** a.mesh_level; st = st * 2 ** a.mesh_level
    if a.cells: P, ok = (k[tuple(slice(*map(int, c.split(':'))) for c in a.cells)] for k in (P, ok))
    for z0, z1 in a.hold: ok &= ~((P[..., 2] >= z0 - 40) & (P[..., 2] < z1 + 40))
    if not sh.quads(ok).any(): raise ValueError('nothing left of the sheet')
    s, t = sh.stretch(P, ok, st); bend = float(np.percentile(t / np.maximum(s, 1e-3), 90)); info = dict(stretch_p90=round(bend, 3)); g = P[..., 2].astype(float); q = sh.quads(ok)
    zu, zv = np.median((g[:-1, 1:] - g[:-1, :-1])[q]), np.median((g[1:, :-1] - g[:-1, :-1])[q]); tilt = np.degrees(np.arctan2(abs(zu), abs(zv)))
    if a.flatten == 'always' or a.flatten == 'auto' and (bend > 1.12 or tilt > 8 or not .9 < np.median(np.sqrt(s * t)) < 1.1):
        P, ok, st = sh.flatten(P, ok, st); s, t = sh.stretch(P, ok, st); info.update(flattened=True, stretch_p90_after=round(float(np.percentile(t / np.maximum(s, 1e-3), 90)), 3))
    faces = {'front': [False], 'back': [True], 'both': [False, True]}[a.face if a.face != 'auto' else 'both']
    if axis is not None and a.face == 'auto':
        o = facing(P, ok, axis); info['outward'] = round(o, 3)
        if max(o, 1 - o) > .75: faces = [False]; P, ok = (P[:, ::-1].copy(), ok[:, ::-1].copy()) if (o < .5) == FRONT_OUTWARD else (P, ok)
    return P, ok, st, faces, info


def blocks(H, W, core):
    for y in range(0, H, core):
        for x in range(0, W, core): yield y, min(y + core, H), x, min(x + core, W)


def read(path, vol, nets, a, axis, out, name):
    """One sheet, end to end. Big sheets go through in blocks, so memory stays flat."""
    t0, c0, b0 = time.time(), time.process_time(), vol.s.bytes; P, ok, st, faces, info = prepare(path, a, axis); um = a.um; H, W = (int(round(k * st)) for k in ok.shape); os.makedirs(out, exist_ok=True)
    HALF = 16 if a.layers else 8                                    # layers on each side of the surface: the models look at 8
    G = max(n.tile for n in nets) // 2; ink = np.zeros((len(faces), H, W), np.float32); mask = np.zeros((H, W), bool); comp = np.zeros((len(faces), H, W), np.float32); tr = 0; prof = np.zeros(2 * HALF + 1); Z = None if not a.layers else np.memmap(f'{out}/layers.part', np.uint8, 'w+', shape=(2 * HALF + 1, H, W))
    for y0, y1, x0, x1 in blocks(H, W, a.block):
        r = (max(0, y0 - G), min(H, y1 + G), max(0, x0 - G), min(W, x1 + G)); t = time.process_time(); A, m = sh.render(P, ok, st, vol, HALF, a.depth or None, roi=r); tr += time.process_time() - t
        if not m.any(): continue
        s = (slice(y0 - r[0], y1 - r[0]), slice(x0 - r[2], x1 - r[2])); d = (slice(y0, y1), slice(x0, x1)); mask[d] = m[s]; prof += A[:, s[0], s[1]][:, m[s]].sum(1)
        for i, rev in enumerate(faces): ink[(i,) + d] = infer(nets, A, m, HALF, a.overlap, rev)[s]; comp[(i,) + d] = fg.composite(A, HALF, rev)[s]
        if Z is not None: Z[(slice(None),) + d] = A[:, s[0], s[1]]
    cm2 = float(mask.sum()) * (um * 1e-4) ** 2; cpu = time.process_time() - c0
    R = [score.writing(p, mask, um, comp[i:i + 1], ink[1 - i] if len(faces) == 2 else None) for i, p in enumerate(ink)]; i = int(np.argmax([r['score'] for r in R])); p, comp = ink[i], comp[i]; back = faces[i]
    r = dict(sheet=name, source=str(path), volume=vol.path, level=vol.level, um=um, models=a.model, face='back' if back else 'front', **{k: v for k, v in R[i].items()}, **info, px=[H, W], cpu_s=round(cpu, 1), cpu_s_cm2=round(cpu / max(cm2, 1e-6), 1), render_cpu_s=round(tr, 1), wall_s=round(time.time() - t0, 1), read_mb=round((vol.s.bytes - b0) / 1e6, 1), layer_mean=[round(float(v / max(mask.sum(), 1)), 1) for v in prof])
    if a.controls:
        try:
            C, roi, d = controls.run(P, ok, st, vol, nets, p, mask, um, HALF, a.overlap, a.depth) if not back else controls.run(P[:, ::-1], ok[:, ::-1], st, vol, nets, p[:, ::-1], mask[:, ::-1], um, HALF, a.overlap, -a.depth); r['controls'] = controls.table(C, um); r['winding_um'] = round(d); lo, hi = fg.ink_window(p, mask)
            fg.panel([(n, fg.grey(q, k, lo, hi)) for n, q, k in C], um, 4, 460, f'{name}   controls: same model, same display window, where the letters of this page cannot be').save(f'{out}/{name}_controls.png')
        except (ValueError, IndexError) as e: r['controls'] = None; print(f'controls failed ({e}); the page itself is kept', file=sys.stderr)
    if back:                                                        # seen from the other face the page is mirrored: turn everything
        P, ok, p, mask, comp = P[:, ::-1], ok[:, ::-1], p[:, ::-1], mask[:, ::-1], comp[:, ::-1]
        if Z is not None: Z = Z[::-1, :, ::-1]                       # layers then go up out of the written face, as in the front case
    if a.turn: P, ok, p, mask, comp = (k[::-1, ::-1] for k in (P, ok, p, mask, comp)); Z = None if Z is None else Z[:, ::-1, ::-1]
    if Z is not None: write_zarr(f'{out}/layers.zarr', Z, dict(source=str(path), volume=vol.path, um=um, surface_layer=HALF)); del Z; os.remove(f'{out}/layers.part')
    f = 2 ** a.level; sh.save(f'{out}/{name}.tifxyz', P * f, ok, st * f, name, um / f)
    import tifffile
    tifffile.imwrite(f'{out}/{name}_ink.tif', np.where(mask, np.maximum(1, np.round(p * 255)), 0).astype(np.uint8), compression='zlib', resolution=(1e4 / um, 1e4 / um), resolutionunit='CENTIMETER')
    lo, hi = fg.ink_window(p, mask); cap = f'{name}   {r["area_cm2"]:.1f} cm2   {um:g} um per pixel   {"+".join(a.model)}'
    fg.bar(fg.grey(p, mask, lo, hi), um, cap).save(f'{out}/{name}.png'); fg.bar(fg.overlay(comp, p, mask), um, cap + '   ink over the papyrus fibres').save(f'{out}/{name}_fibres.jpg', quality=90)
    fg.fit(fg.panel([('papyrus', fg.grey(comp, mask)), ('ink', fg.grey(p, mask, lo, hi))], um, 2, 420), 900).save(f'{out}/thumb.jpg', quality=85)
    json.dump(r, open(f'{out}/report.json.part', 'w'), indent=1); os.replace(f'{out}/report.json.part', f'{out}/report.json'); return r


def index(out, rows):
    """ranking.csv and a page of thumbnails, best first."""
    rows = sorted(rows, key=lambda r: -r['score']); K = ['sheet', 'score', 'area_cm2', 'contrast', 'letters_cm2', 'row_z', 'row_angle', 'fibre_angle', 'fibre_horizontal', 'face', 'cpu_s_cm2']
    with open(f'{out}/ranking.csv.part', 'w') as f: f.write(','.join(K) + '\n' + ''.join(','.join(str(r.get(k, '')) for k in K) + '\n' for r in rows))
    os.replace(f'{out}/ranking.csv.part', f'{out}/ranking.csv')
    with open(f'{out}/ranking.html.part', 'w') as f:
        f.write('<!doctype html><meta charset=utf-8><title>Sheets by likeness to writing</title><style>body{background:#121212;color:#ddd;font:14px sans-serif}div{display:inline-block;margin:8px;vertical-align:top;max-width:460px}img{width:100%}a{color:#9cf}</style>')
        for i, r in enumerate(rows[:400], 1): n = html.escape(r['sheet']); f.write(f'<div><a href="{n}/{n}.png"><img loading=lazy src="{n}/thumb.jpg"></a><br>{i}. {n}<br>score {r["score"]:.3f}, {r["area_cm2"]:.2f} cm2, rows z {r.get("row_z", 0):.1f}, letters/cm2 {r.get("letters_cm2", 0):.2f}</div>')
    os.replace(f'{out}/ranking.html.part', f'{out}/ranking.html')


def find(folder): return sorted(d for d, _, f in os.walk(folder) if {'x.tif', 'y.tif', 'z.tif'} <= set(f))


def order(paths):
    """Neighbours in space one after another, so the volume chunks in memory are used again."""
    import tifffile
    def key(p):
        try: b = np.array(json.load(open(f'{p}/meta.json'))['bbox']); c = b.mean(0)
        except Exception:
            try: c = np.array([(lambda t: np.median(t[t > 0]) if (t > 0).any() else 0)(tifffile.imread(f'{p}/{k}.tif')[::4, ::4]) for k in 'xyz'])
            except Exception: c = np.zeros(3)                       # unreadable: reported when its turn comes
        q = (c // 128).astype(int); return int(q[2] // 4), sum(((int(q[0]) >> i & 1) << 2 * i) | ((int(q[1]) >> i & 1) << 2 * i + 1) for i in range(12)), int(q[2])
    return sorted(paths, key=key)


def batch(a, vol, nets, axis):
    ps = order(find(a.sheet)); names = {}; done = []; todo = []; key = hashlib.sha1(json.dumps([a.model, a.level, a.overlap, a.depth, a.flatten, a.face, a.tile, vol.path, a.turn, a.hold_out, axis is not None]).encode()).hexdigest()[:10]
    for p in ps:
        n = re.sub(r'[^\w.-]+', '_', os.path.relpath(p, a.sheet)).replace('.tifxyz', '') or 'sheet'; names[p] = n; f = f'{a.out}/{n}/report.json'
        try: r = json.load(open(f)); assert r.get('run') == key; done.append(r)
        except Exception: todo.append(p)
    print(f'{len(ps)} sheets, {len(done)} already read, {len(todo)} to go', flush=True); t0 = time.time(); area = 0; bad = 0
    for i, p in enumerate(todo, 1):
        if a.hours and time.time() - t0 > a.hours * 3600: print('time is up; run the same command again to go on'); break
        n = names[p]
        try:
            P, ok, st = sh.load(p); v = 2.0 ** a.level; q = sh.area(P, ok) * (a.um / v * 2 ** a.mesh_level * 1e-4) ** 2
            if q < a.min_cm2: r = dict(sheet=n, area_cm2=round(q, 3), score=-1.0, skipped='small'); os.makedirs(f'{a.out}/{n}', exist_ok=True)
            else: r = read(p, vol, nets, a, axis, f'{a.out}/{n}', n)
            r['run'] = key; json.dump(r, open(f'{a.out}/{n}/report.json.part', 'w'), indent=1); os.replace(f'{a.out}/{n}/report.json.part', f'{a.out}/{n}/report.json'); done.append(r); area += r['area_cm2'] if r['score'] >= 0 else 0
        except KeyboardInterrupt: raise
        except Exception as e:
            bad += 1; os.makedirs(f'{a.out}/{n}', exist_ok=True); open(f'{a.out}/{n}/error.txt', 'w').write(traceback.format_exc()); print(f'{n}: {type(e).__name__}: {e}', flush=True); continue
        if r['score'] >= 0: s = time.time() - t0; print(f'[{i}/{len(todo)}] {n}  {r["area_cm2"]:.2f} cm2  score {r["score"]:.3f}  rows z {r.get("row_z", 0):.1f}  | {area / s * 3600:.0f} cm2/h, about {s / i * (len(todo) - i) / 3600:.1f} h left', flush=True)
        if i % 10 == 0: index(a.out, [r for r in done if r['score'] >= 0])
    index(a.out, [r for r in done if r['score'] >= 0]); print(f'{a.out}/ranking.html   {len(done)} read, {bad} failed (error.txt in their folders; the same command tries them again)')


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); p.add_argument('command', choices=['read', 'batch']); p.add_argument('sheet'); p.add_argument('volume'); p.add_argument('-o', '--out', required=True)
    p.add_argument('--level', type=int, default=0, help='pyramid level to read; the result should be 7.9 to 9.6 um per voxel (2 for a 2.4 um scan)'); p.add_argument('--mesh-level', type=int, default=0, help='level the sheet coordinates are written in, when it is not 0'); p.add_argument('--um', type=float, help='voxel size of that level in micrometres (default: from the volume name)')
    p.add_argument('--model', nargs='+', default=['argus-v3'], help=f'one or more, averaged: {", ".join(MODELS)} or a .pth file'); p.add_argument('--weights', default=os.path.expanduser('~/.cache/scroll-ink')); p.add_argument('--tile', type=int, default=256); p.add_argument('--overlap', type=float, default=.25); p.add_argument('--threads', type=int, default=os.cpu_count()); p.add_argument('--precision', choices=['f32', 'bf16'])
    p.add_argument('--umbilicus', help='umbilicus.json of the scroll: tells the written face, so only one is read'); p.add_argument('--face', choices=['auto', 'front', 'back', 'both'], default='auto'); p.add_argument('--turn', action='store_true', help='turn the page by 180 degrees'); p.add_argument('--flatten', choices=['auto', 'always', 'never'], default='auto'); p.add_argument('--depth', type=float, default=0., help='voxels to move the surface along its normal')
    p.add_argument('--cells', nargs=2, metavar=('R0:R1', 'C0:C1'), help='read: only these rows and columns of the tifxyz grid'); p.add_argument('--hold-out', nargs='*', default=[], metavar='Z0:Z1', help='z ranges (voxels of level 0) that are blanked as they are read, before anything is computed'); p.add_argument('--layers', action=argparse.BooleanOptionalAction, help='keep the flattened layer stack as OME-Zarr (default: yes for read, no for batch)'); p.add_argument('--controls', action='store_true', help='read: also run the model where these letters cannot be (wrong face, wrong depth, shuffled papyrus, next winding)'); p.add_argument('--block', type=int, default=2048); p.add_argument('--cache-mb', type=int, default=800); p.add_argument('--min-cm2', type=float, default=.3); p.add_argument('--hours', type=float, help='stop after this long (batch)')
    a = p.parse_args(); a.layers = a.command == 'read' if a.layers is None else a.layers; a.um = a.um or voxel_um(a.volume, a.level)
    if not a.um: p.error('--um is needed: the voxel size is not in the volume name')
    if not 7 <= a.um <= 10.5: print(f'warning: {a.um:g} um per voxel; the models were trained on 7.9 to 9.6 um. Try another --level', file=sys.stderr)
    from net import Net
    a.hold = [tuple(float(k) / 2 ** a.level for k in h.split(':')) for h in a.hold_out]; vol = Volume(a.volume, a.level, cache_mb=a.cache_mb, hold=a.hold); nets = [Net(model_file(m, a.weights), a.tile, a.threads, a.precision) for m in a.model]
    axis = axis_line(a.umbilicus, a.level) if a.umbilicus else None
    if axis is None and a.command == 'batch' and a.face == 'auto':
        axis = guess_axis(find(a.sheet)[::max(1, len(find(a.sheet)) // 1500)], 2.0 ** (a.mesh_level - a.level)); print('scroll axis: ' + ('found from the sheets, one face each' if axis else 'not known, both faces are read (--umbilicus halves the work)'), flush=True)
    if a.command == 'batch': return batch(a, vol, nets, axis)
    n = os.path.basename(a.sheet.rstrip('/')).replace('.tifxyz', ''); r = read(a.sheet, vol, nets, a, axis, a.out, n); print(json.dumps(r, indent=1)); print(f'{a.out}/{n}.png')


if __name__ == '__main__': main()
