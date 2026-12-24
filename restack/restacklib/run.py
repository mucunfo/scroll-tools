"""the whole scroll as a chain of overlapping bands, each solved over the full cross-section"""
import csv, json, os, shutil, time
import numpy as np, tifffile
from scipy import ndimage as ni
from . import core as C, fit as F, io


def bands(z0, z1, h, ov, skip):
    """slices to solve, never touching a skipped slab"""
    free, a = [], z0
    for s, e in sorted(skip): free.append((a, min(s, z1))); a = max(a, e)
    free.append((a, z1)); out = []
    for a, b in free:
        while b - a >= 96:
            e = min(a + h, b); e = b if b - e < h // 3 else e; out.append((a, e, a == z0 or not out or out[-1][1] <= a)); a = e - ov if e < b else b
    return out


def solve_band(read, fit, z0, z1, o, prev=None, cache=None, mode='number'):
    S = C.pieces(read, fit, z0, z1, o, cache=cache); votes = C.carry(S, fit, prev) if prev else None; R = C.number(S, o, votes=votes)
    R['stable'] = C.stability(S, R, o, votes=votes); return S, C.local(S, R) if mode == 'local' else R


def main(a):
    t0 = time.time(); o = dict(C.DEFAULT); axis = F.Axis.load(a.umbilicus) if a.umbilicus else None; src = io.fit_folders(a.fit); zz = []
    if axis is not None and a.scale != 1: axis = F.Axis(axis.z * a.scale, axis.xy * a.scale)
    if a.z: z0, z1 = a.z
    else:
        for _, d in src: z = io.read_z(d) * a.scale; z = z[z > 0]; zz += [z.min(), z.max()] if len(z) else []
        z0, z1 = int(min(zz)), int(max(zz)) + 1
    vol = io.Zarr(a.pred); read = vol.read; B = bands(z0, z1, a.band, a.overlap, a.skip_z); C.log(f'{len(src)} grid(s), slices {z0}..{z1}, {len(B)} band(s): {[(p, q) for p, q, _ in B]}'); os.makedirs(a.out, exist_ok=True); done, prev = {}, None; stats = []; tmp = f'{a.out}/.parts'; shutil.rmtree(tmp, ignore_errors=True); os.makedirs(tmp)      # left behind by a run that was stopped
    for i, (p, q, fresh) in enumerate(B):
        t = time.time(); fit = F.load(a.fit, p, q, axis, scale=a.scale); C.log(f'band {i + 1}/{len(B)}, z {p}..{q}: {len(fit["pos"])} mesh nodes'); S, R = solve_band(read, fit, p, q, o, None if fresh else prev, a.work, a.mode); G = C.seat(S, R, fit, refine=a.refine, offset=a.offset); C.confidence(G, S, R, fit)
        top = B[i + 1][0] if i + 1 < len(B) and not B[i + 1][2] else q; lo = p if fresh else p + a.overlap / 2; hi = q if top == q else q - a.overlap / 2           # rows written by this band
        for j, (g, h) in enumerate(zip(fit['grids'], G)):                    # kept on disk: a whole scroll does not fit in memory
            f = f'{tmp}/{i}_{j}.npz'; np.savez(f, z0=h['P0'][..., 2], **{k: h[k] for k in ('P', 'ok', 'conf', 'shift', 'state')}); done.setdefault(g['folder'], []).append(dict(w=g['w'], meta=g['meta'], shape=g['shape'], r0=g['r0'], c0=g['c0'], lo=lo, hi=hi, step=g['step'], f=h['f'], core=g.get('core'), file=f))
        del G; k = S['c'][:, 0] > q - a.overlap; prev = dict(c=S['c'][k], n=S['n'][k], K=R['K'][k], w=R['stable'][S['node'][k]] * (1 - R['strain'][S['node'][k]])) if q > top else None; stats.append(dict(z=[p, q], pieces=len(S['tile']), energy=R['energy'].tolist(), seconds=round(time.time() - t, 1)))
    rows = []
    for folder, parts in done.items(): rows += write(folder, parts, a)
    shutil.rmtree(tmp); rows.sort(key=lambda r: -r['area_cm2'])
    with open(f'{a.out}/changes.csv', 'w', newline='') as f: w = csv.DictWriter(f, ['folder', 'turn', 'moved_by', 'area_cm2', 'confidence', 'row0', 'row1', 'col0', 'col1', 'x', 'y', 'z']); w.writeheader(); w.writerows(rows)
    json.dump(dict(bands=stats, seconds=round(time.time() - t0, 1), regions_renumbered=len(rows), area_renumbered_cm2=round(sum(r['area_cm2'] for r in rows), 2), options=o), open(f'{a.out}/report.json', 'w'), indent=1); C.log(f'done in {time.time() - t0:.0f} s -> {a.out}')


def write(folder, parts, a):
    """stitch the bands of one grid back into its own layout, save it, list what changed number"""
    q = parts[0]; f = q['f']; H, L = q['shape']; h, l = (H - 1) * f + 1, (L - 1) * f + 1; conf, shift, state = np.zeros((h, l), np.uint8), np.zeros((h, l), np.int16), np.zeros((h, l), np.uint8); where = []
    for q in parts:
        d = np.load(q['file']); k = d['ok'] & (d['z0'] >= q['lo']) & (d['z0'] < q['hi']); n, m = k.shape
        if q['core']: k &= (np.arange(m) >= q['core'][0] * f) & (np.arange(m) < q['core'][1] * f)
        s = (slice(q['r0'] * f, q['r0'] * f + n), slice(q['c0'] * f, q['c0'] * f + m)); where.append((s, k))
        for A, v in ((conf, 'conf'), (shift, 'shift'), (state, 'state')): A[s][k] = d[v][k]
    meta = dict(parts[0]['meta']); meta['scale'] = [x * f for x in meta.get('scale') or [1 / parts[0]['step']] * 2]; cell = (1 / meta['scale'][0] * a.scale * a.um * 1e-4) ** 2; name = os.path.basename(folder.rstrip('/')) if os.path.abspath(folder) != os.path.abspath(a.fit) else ''; labels = io.read_labels(folder) if parts[0]['w'] is None else None; rows = []
    for v in np.unique(shift[shift != 0]):
        lab, _ = ni.label(shift == v); size = np.bincount(lab.ravel())
        for i, s in enumerate(ni.find_objects(lab), 1):
            if size[i] * cell < .02: continue
            g = lab[s] == i; t = parts[0]['w'] if labels is None else int(np.median(labels[(s[0].start + np.flatnonzero(g.any(1))) // f, :][:, (s[1].start + np.flatnonzero(g.any(0))) // f])); rows.append((s, g, dict(folder=name or '.', turn='' if t is None else t, moved_by=int(v), area_cm2=round(float(size[i] * cell), 3), confidence=round(float(conf[s][g].mean()) / 255, 2), row0=s[0].start, row1=s[0].stop, col0=s[1].start, col1=s[1].stop)))
    ok = np.ones((H, L), bool); out = os.path.join(a.out, name) if name else a.out; os.makedirs(out, exist_ok=True); box = []
    for c in 'xyz': ok &= tifffile.imread(f'{folder}/{c}.tif') > 0
    inside = _up(ok.astype(np.float32), f) > .999 if f > 1 else ok
    for i, c in enumerate('xyz'):                               # one coordinate at a time: a one-grid fit of a whole scroll has 2e8 cells
        A = np.where(ok, tifffile.imread(f'{folder}/{c}.tif'), 0).astype(np.float32); A = _up(A, f) if f > 1 else A; A[~inside] = -1
        for q, (s, k) in zip(parts, where): A[s][k] = np.load(q['file'])['P'][..., i][k] / a.scale
        for s, g, r in rows: r[c] = round(float(A[s][g].mean()), 1)
        v = A[A > 0]; box.append([float(v.min()), float(v.max())] if len(v) else [0, 0]); tifffile.imwrite(f'{out}/{c}.tif', A, compression='zlib'); del A
    for k, v in (('confidence', conf), ('turn_shift', shift), ('state', state)): tifffile.imwrite(f'{out}/{k}.tif', v, compression='zlib')
    io.write_meta(out, meta, box); return [r for _, _, r in rows]


def _up(A, f):
    """bilinear refinement, a few rows at a time"""
    H, L = A.shape; u, v = np.arange((H - 1) * f + 1) / f, np.arange((L - 1) * f + 1) / f; r, c = np.minimum(u.astype(int), H - 2), np.minimum(v.astype(int), L - 2); fr, fc = (u - r).astype(np.float32), (v - c).astype(np.float32); out = np.empty((len(u), len(v)), np.float32)
    for i in range(0, len(u), 256): k = slice(i, i + 256); t = A[r[k]] * (1 - fr[k, None]) + A[r[k] + 1] * fr[k, None]; out[k] = t[:, c] * (1 - fc) + t[:, c + 1] * fc
    return out
