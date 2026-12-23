"""the whole scroll as a chain of overlapping bands, each solved over the full cross-section"""
import csv, json, os, time
import numpy as np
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
    if mode == 'local':                                # numbers may move by one turn at most, and only where the fit is not already right
        f = np.rint(S['phase']).astype(int); keep = (np.abs(R['K'] - S['phase']) > 1.5) | ((R['trust'] > .5) & (R['K'] != f)); R['K'] = np.where(keep, f, R['K'])
    R['stable'] = C.stability(S, R, o, votes=votes); return S, R


def main(a):
    t0 = time.time(); o = dict(C.DEFAULT); axis = F.Axis.load(a.umbilicus) if a.umbilicus else None; src = io.fit_folders(a.fit); zz = []
    if axis is not None and a.scale != 1: axis = F.Axis(axis.z * a.scale, axis.xy * a.scale)
    if a.z: z0, z1 = a.z
    else:
        for _, d in src: z = io.read_z(d) * a.scale; z = z[z > 0]; zz += [z.min(), z.max()] if len(z) else []
        z0, z1 = int(min(zz)), int(max(zz)) + 1
    vol = io.Zarr(a.pred); read = vol.read; B = bands(z0, z1, a.band, a.overlap, a.skip_z); C.log(f'{len(src)} grid(s), slices {z0}..{z1}, {len(B)} band(s): {[(p, q) for p, q, _ in B]}'); os.makedirs(a.out, exist_ok=True); done, prev = {}, None; stats = []
    for i, (p, q, fresh) in enumerate(B):
        t = time.time(); fit = F.load(a.fit, p, q, axis, scale=a.scale); C.log(f'band {i + 1}/{len(B)}, z {p}..{q}: {len(fit["pos"])} mesh nodes'); S, R = solve_band(read, fit, p, q, o, None if fresh else prev, a.work, a.mode); G = C.seat(S, R, fit, refine=a.refine, offset=a.offset); C.confidence(G, S, R, fit)
        top = B[i + 1][0] if i + 1 < len(B) and not B[i + 1][2] else q; lo = p if fresh else p + a.overlap / 2; hi = q if top == q else q - a.overlap / 2           # rows written by this band
        for g, h in zip(fit['grids'], G): done.setdefault(g['folder'], []).append((g['w'], g['meta'], g['shape'], g['r0'], g['c0'], lo, hi, dict({k: h[k] for k in ('P', 'P0', 'ok', 'conf', 'shift', 'state', 'f')}, core=g.get('core'))))
        k = S['c'][:, 0] > q - a.overlap; prev = dict(c=S['c'][k], n=S['n'][k], K=R['K'][k], w=R['stable'][S['node'][k]] * (1 - R['strain'][S['node'][k]])) if q > top else None; stats.append(dict(z=[p, q], pieces=len(S['tile']), energy=R['energy'].tolist(), seconds=round(time.time() - t, 1)))
    rows = []
    for folder, parts in done.items(): rows += write(folder, parts, a)
    rows.sort(key=lambda r: -r['area_cm2'])
    with open(f'{a.out}/changes.csv', 'w', newline='') as f: w = csv.DictWriter(f, ['folder', 'turn', 'moved_by', 'area_cm2', 'confidence', 'row0', 'row1', 'col0', 'col1', 'x', 'y', 'z']); w.writeheader(); w.writerows(rows)
    json.dump(dict(bands=stats, seconds=round(time.time() - t0, 1), regions_renumbered=len(rows), area_renumbered_cm2=round(sum(r['area_cm2'] for r in rows), 2), options=o), open(f'{a.out}/report.json', 'w'), indent=1); C.log(f'done in {time.time() - t0:.0f} s -> {a.out}')


def write(folder, parts, a):
    """stitch the bands of one grid back into its own layout, save it, list what changed number"""
    H, L = parts[0][2]; f = parts[0][7]['f']; h, l = (H - 1) * f + 1, (L - 1) * f + 1; P = io.read_tifxyz(folder)[0]; labels = io.read_labels(folder); meta = parts[0][1]
    if f > 1: ok = (P > 0).all(-1); P = np.stack([_up(np.where(ok, P[..., k], 0), f) for k in range(3)], -1); P[_up(ok.astype(np.float32), f) < .999] = -1
    conf, shift, state = np.zeros((h, l), np.uint8), np.zeros((h, l), np.int16), np.zeros((h, l), np.uint8)
    for w, _, _, r0, c0, lo, hi, g in parts:
        n, m = g['ok'].shape; s = (slice(r0 * f, r0 * f + n), slice(c0 * f, c0 * f + m)); z = g['P0'][..., 2]; k = g['ok'] & (z >= lo) & (z < hi); k &= (np.arange(m) >= g['core'][0] * f) & (np.arange(m) < g['core'][1] * f) if g['core'] else True; P[s][k] = g['P'][k] / a.scale; conf[s][k] = g['conf'][k]; shift[s][k] = g['shift'][k]; state[s][k] = g['state'][k]
    name = os.path.basename(folder.rstrip('/')) if folder != a.fit.rstrip('/') and folder != a.fit else ''; m = dict(meta); m['scale'] = [x * f for x in meta.get('scale', [1 / parts[0][7]['P'].shape[0]] * 2)]; io.write_tifxyz(os.path.join(a.out, name) if name else a.out, P, m, dict(confidence=conf, turn_shift=shift, state=state)); rows = []; cell = (1 / m['scale'][0] * a.scale * a.um * 1e-4) ** 2
    for v in np.unique(shift[shift != 0]):
        lab, n = ni.label(shift == v)
        for i, s in enumerate(ni.find_objects(lab), 1):
            q = lab[s] == i; c = q.sum() * cell
            if c < .02: continue
            r, cc = np.argwhere(q).mean(0); t = parts[0][0] if parts[0][0] is not None else (int(np.median(labels[(s[0].start + np.argwhere(q)[:, 0]) // f, (s[1].start + np.argwhere(q)[:, 1]) // f])) if labels is not None else ''); x = P[s][q].mean(0); rows.append(dict(folder=name or '.', turn=t, moved_by=int(v), area_cm2=round(float(c), 3), confidence=round(float(conf[s][q].mean()) / 255, 2), row0=s[0].start, row1=s[0].stop, col0=s[1].start, col1=s[1].stop, x=round(float(x[0]), 1), y=round(float(x[1]), 1), z=round(float(x[2]), 1)))
    return rows


def _up(A, f): r, c = np.meshgrid(np.arange((A.shape[0] - 1) * f + 1) / f, np.arange((A.shape[1] - 1) * f + 1) / f, indexing='ij'); return ni.map_coordinates(A, [r, c], order=1, mode='nearest')
