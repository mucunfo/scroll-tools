"""the whole scroll as a chain of overlapping bands, each solved over the full cross-section"""
import csv, hashlib, json, os, resource, shutil, time
import numpy as np
from scipy import ndimage as ni
from . import core as C, fit as F, io

TEAR = 6.          # voxels: further apart than this, two bands put a node on different sheets
EDGE = 16          # slices at the end of a band that are not used where the next band knows better
SWEEPS = 3., 3., 30.          # after every band was solved alone: how hard neighbouring bands pull at each other's numbers, going up, down, up.  Handing numbers upwards only, and firmly, carries every mistake to the top


def bands(z0, z1, h, ov, skip):
    """slices to solve, never touching a skipped slab -> [(first, last, starts a new chain)]"""
    free, a = [], z0
    for s, e in sorted(skip): free.append((a, min(s, z1))); a = max(a, e)
    free.append((a, z1)); out = []
    for a, b in free:
        while b - a >= 96:
            e = min(a + h, b); e = b if b - e < h // 3 else e; out.append((a, e, a == z0 or not out or out[-1][1] <= a)); a = e - ov if e < b else b
    return out


def place(frame, d):
    """folder of a repaired grid inside --out"""
    return '.' if frame.wide else os.path.basename(d)


def plan(frame, vol, z0, z1, a):
    """the bands of a run, checked before anything is computed"""
    files = lambda D: {(s.st_dev, s.st_ino) for d in D for n in ('x.tif', 'y.tif', 'z.tif', 'meta.json') if os.path.isfile(f'{d}/{n}') for s in [os.stat(f'{d}/{n}')]}; home = {place(frame, d) for d in frame.grids}          # the files themselves, whatever link leads to them
    if os.path.realpath(a.out) == os.path.realpath(a.fit) or files(d for _, d in io.fit_folders(a.fit)) & files(f'{a.out}/{n}' for n in home): raise SystemExit('restack: --out holds the files of the fit, directly or by a link; the input would be overwritten')
    other = [] if frame.wide or not os.path.isdir(a.out) else sorted({n for n in ['.', *os.listdir(a.out)] if os.path.isfile(f'{a.out}/{n}/x.tif')} - home)
    if other: raise SystemExit(f'restack: --out already holds {len(other)} mesh(es) that this fit does not have ({", ".join(other[:4])}); they would be taken for a part of it.  Use an empty --out folder.')
    if a.overlap < 64 or a.band < a.overlap + 96: raise SystemExit('restack: --overlap must be at least 64 and --band at least --overlap + 96')
    n = np.array(vol.shape)[::-1]; e = frame.extent
    if (e[:, 1] > 1.05 * n).any() or (e[:, 1] < .1 * n).all(): raise SystemExit(f'restack: the fit reaches x y z {e[:, 1].round().astype(int).tolist()}, the prediction has {n.tolist()} voxels: not the same grid.  --scale is prediction voxels per fit voxel (now {a.scale:g}).')
    B = bands(z0, z1, a.band, a.overlap, a.skip_z)
    if not B: raise SystemExit(f'restack: nothing to solve in slices {z0}..{z1}: a band needs at least 96 slices')
    nodes = lambda p, q: frame.count[p // 32:-(-q // 32)].sum(); empty = [(p, q) for p, q, _ in B if nodes(p, q) < 9]
    if len(empty) == len(B): raise SystemExit(f'restack: the fit has no node in slices {z0}..{z1}; it lies in {frame.z[0]:.0f}..{frame.z[1]:.0f}')
    out = []
    for p, q, fresh in B:
        if (p, q) not in empty: out.append((p, q, fresh or not out or out[-1][1] <= p))
    left = [(p, q) for p, q in zip([z0] + [q for _, q, _ in out], [p for p, _, _ in out] + [z1]) if q > p]
    if left: C.log(f'left as they are: slices {left}')
    return out


def solve_band(read, fit, z0, z1, o, votes=None, cache=None, mode='number', file=None):
    """-> pieces, numbers.  file: where the numbers are kept, so that another --mode or --refine does not solve again"""
    S = C.pieces(read, fit, z0, z1, o, cache=cache)
    if S is None: return None, None
    if file and os.path.isfile(file): d = np.load(file); R = {k: d[k] if d[k].ndim else d[k].item() for k in d.files}; C.log('  numbers solved before')
    else:
        v = votes(S) if votes else None; R = C.number(S, o, votes=v); R['stable'] = C.stability(S, R, o, votes=v and (*v[:2], v[2] / SWEEPS[-1])); R = dict(K=R['K'].astype(np.int16), held=R['step'] > .5, **{k: R[k] for k in ('off', 'strain', 'stable', 'energy', 'steady', 'riding', 'moved')}, kept=-1. if R['kept'] is None else R['kept'])
        if file: np.savez(file + '.tmp.npz', **R); os.replace(file + '.tmp.npz', file)
    return S, dict(C.local(S, R) if mode == 'local' else R, number=R['K'])


def ends(S, K, p, q, overlap):
    """numbered papyrus that a band shares with the band below (a) and above (b)"""
    if S is None: return {}
    z = S['c'][:, 0]; return {f'{s}_{k}': v[m] for s, m in (('a', z < p + overlap), ('b', z > q - overlap)) for k, v in (('c', S['c']), ('n', S['n']), ('K', K.astype(np.int16)))}


def votes_of(fit, below, above, weight):
    """-> function(S): what the bands below and above say about the papyrus they share with this one"""
    def f(S):
        v = []
        for file, s in ((below, 'b'), (above, 'a')):
            d = np.load(file) if file else {}
            if s + '_c' in d and len(d[s + '_c']): v.append(C.carry(S, fit, {k: d[f'{s}_{k}'] for k in 'cnK'}, weight))
        return tuple(np.concatenate(x) for x in zip(*v)) if v else None
    return f


def agree(frame, vol, chain, a, o, blocks):
    """numbers of a chain of bands: each band alone, then up and down the scroll with a growing pull between neighbours -> files with the shared papyrus of every band"""
    name = lambda i, s: f'{blocks}/ends_{chain[i][0]}_{chain[i][1]}_{key(o, chain, a.overlap, SWEEPS[:s])}.npz'; n = len(chain); last = len(SWEEPS) - 1
    done = max((s for s in range(last + 1) if all(os.path.isfile(name(i, s)) for i in range(n))), default=-1)
    for s in range(done + 1, last + 1):
        C.log(f'pass {s + 1} of {last + 1} over {n} bands: ' + (f'neighbours pull with {SWEEPS[s - 1]:g}' if s else 'every band alone'))
        for i in range(n) if s % 2 else range(n)[::-1]:
            f = name(i, s)
            if os.path.isfile(f): continue
            now = lambda j: None if not s or not 0 <= j < n else next(x for x in (name(j, s), name(j, s - 1)) if os.path.isfile(x)); p, q = chain[i]; fit = F.load(frame, p, q); S = C.pieces(vol.read, fit, p, q, o, cache=blocks); K = None
            if S is not None: C.log(f'  z {p}..{q}'); K = C.number(S, o, votes=votes_of(fit, now(i - 1), now(i + 1), SWEEPS[s - 1])(S) if s else None)['K']
            np.savez(f + '.tmp.npz', **ends(S, K, p, q, a.overlap)); os.replace(f + '.tmp.npz', f)
        if s:
            for i in range(n):
                if os.path.isfile(name(i, s - 1)): os.remove(name(i, s - 1))
    return [name(i, last) for i in range(n)]


def key(*v): return hashlib.sha1(json.dumps(v, sort_keys=True, default=str).encode()).hexdigest()[:12]


def folder(work, frame, vol, o=C.DEFAULT):
    """finished blocks live in a folder named after everything they depend on, so another fit, axis or prediction never finds them.  A remote prediction is its address, a local one its files: it may still have been incomplete the last time"""
    fit = frame.digest(); name = lambda pred: f'{work}/{key(C.VERSION, fit, pred, vol.shape, {k: o[k] for k in C.BLOCK})}'; f, old = name(vol.files() or vol.path), name(vol.path)
    if not os.path.isdir(f):
        if os.path.isdir(old): raise SystemExit(f'restack: {old} was made by an earlier version, which did not notice when the files of a local prediction changed.\nIf {vol.path} was complete then and is still the same, keep the finished bands:  mv {old} {f}\nIf not, or if in doubt:  rm -r {old}')
        if os.path.isdir(work) and os.listdir(work): C.log(f'nothing in {work} was solved with this fit, axis, hand, scale and prediction: starting from the beginning')
    os.makedirs(f, exist_ok=True); return f


def one_band(frame, vol, p, q, near, a, o, blocks, numbers, file):
    """solve one band and leave it on disk: valid nodes only"""
    t = time.time(); fit = F.load(frame, p, q); S, R = solve_band(vol.read, fit, p, q, o, votes_of(fit, *near, SWEEPS[-1]) if near else None, blocks, a.mode, numbers); D, parts = {}, []; info = dict(z=[p, q], nodes=len(fit['pos']))
    if S is not None:
        pieces = len(S['tile']); S = {k: S[k] for k in ('c', 'n', 'area', 'node')}; G = C.seat(S, R, fit, refine=a.refine, offset=a.offset); C.confidence(G, S, R, fit)
        for g, h in zip(fit['grids'], G):
            ok = h['ok']; i = len(parts); parts.append(dict(w=g['w'], folder=g['folder'], r0=int(g['r0']), c0=int(g['c0']), core=[int(x) for x in g['core']] if 'core' in g else None, f=int(h['f']), shape=ok.shape)); D.update({f'{i}_ok': np.packbits(ok), f'{i}_z0': h['P0'][ok][:, 2], **{f'{i}_{k}': h[k][ok] for k in ('P', 'conf', 'shift', 'state')}})
        D.update(ends(S, R['number'], p, q, a.overlap)); info.update(pieces=pieces, energy=R['energy'].tolist(), fit_keeps_one_number=R['steady'], fit_rides_on=R['riding'], moved=R['moved'], agrees_with_neighbours=None if R['kept'] < 0 else R['kept'])
    info['seconds'] = round(time.time() - t, 1); np.savez(file + '.tmp.npz', info=json.dumps(dict(info=info, parts=parts)), **D); os.replace(file + '.tmp.npz', file)


def main(a):
    t0 = time.time(); o = dict(C.DEFAULT); axis = F.Axis.load(a.umbilicus, a.scale) if a.umbilicus else None; frame = F.Frame(a.fit, axis, a.hand, a.scale); vol = io.Zarr(a.pred)
    z0, z1 = a.z or (int(frame.z[0]), int(frame.z[1]) + 1); B = plan(frame, vol, z0, z1, a); C.log(f'{len(frame.grids)} grid(s), slices {z0}..{z1}, {len(B)} band(s); hand {frame.hand:+.0f}, {"given" if a.hand else "from the fit"} ({frame.note})')
    os.makedirs(a.out, exist_ok=True); tmp = None if a.work else f'{a.out}/.parts'
    if tmp: shutil.rmtree(tmp, ignore_errors=True)          # left behind by a run that was stopped
    blocks = folder(a.work or tmp, frame, vol, o); files, infos, chains = [], [], []
    for p, q, fresh in B: chains += [[]] if fresh else []; chains[-1].append((p, q))
    for chain in chains:
        kept = lambda p, q: f'{blocks}/band_{p}_{q}_{key(o, chain, SWEEPS, a.mode, a.refine, a.offset, a.overlap)}.npz'; near = agree(frame, vol, chain, a, o, blocks) if len(chain) > 1 and not all(os.path.isfile(kept(*c)) for c in chain) else None
        for i, (p, q) in enumerate(chain):
            f = kept(p, q); before = os.path.isfile(f); C.log(f'band {len(files) + 1}/{len(B)}, z {p}..{q}' + (': finished before' if before else ''))
            if not before: one_band(frame, vol, p, q, near and (files[-1] if i else None, near[i + 1] if i + 1 < len(chain) else None), a, o, blocks, f'{blocks}/numbers_{p}_{q}_{key(o, chain, SWEEPS, a.overlap)}.npz', f)
            files.append(f); infos.append(json.loads(str(np.load(f)['info']))['info'])
            if before and 'pieces' not in infos[-1]: C.log(f'  no papyrus near the mesh in slices {p}..{q}')
    none = not any('pieces' in i for i in infos); rep = None if none else write_all(frame, B, files, a)
    if tmp: shutil.rmtree(tmp)
    if none: raise SystemExit('restack: no papyrus near the mesh in any band; nothing was written.  Is the prediction complete, and of this scroll?  (If the files behind an https:// or s3:// address have changed since the first run, use an empty --work folder.)')
    rep = dict(slices=[z0, z1], hand=frame.hand, hand_from='--hand' if a.hand else frame.note, bands=infos, **rep, seconds=round(time.time() - t0, 1), processor_seconds=round(time.process_time(), 1), peak_memory_gb=round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6, 2), options=o); json.dump(rep, open(f'{a.out}/report.json', 'w'), indent=1); C.log(f'done in {time.time() - t0:.0f} s, {rep["peak_memory_gb"]} GB -> {a.out}')


# ---------------------------------------------------------------- writing
def write_all(frame, B, files, a):
    """stitch the bands of every grid back into its own layout, a few rows at a time, and list what changed turn"""
    parts, ramp, rows, tally = {}, [], [], np.zeros((4, 2)); m = min(EDGE, a.overlap // 4)
    who = lambda w, d: (w, '' if w is None else os.path.basename(d))          # a grid is the turn and the name of its folder, as in Frame.digest: the path of a kept band is where the fit was then, and the fit may have moved since
    for i, (p, q, fresh) in enumerate(B):                   # weight of this band over z: 1 inside, sliding over the slices it shares with its neighbours
        up = None if fresh else (p + m, p + a.overlap - m); down = (q - a.overlap + m, q - m) if i + 1 < len(B) and not B[i + 1][2] else None; ramp.append((p, q, up, down))
        for j, g in enumerate(json.loads(str(np.load(files[i])['info']))['parts']): parts.setdefault(who(g['w'], g['folder']), []).append(dict(g, file=files[i], j=j, band=i))
    lost = set(parts) - {who(q['w'], d) for d, q in frame.grids.items()}
    if lost: raise SystemExit(f'restack: the finished bands in --work hold {len(lost)} of {len(parts)} turns that are not in this fit ({", ".join(sorted({d or "one grid" for _, d in lost})[:4])}); nothing was written.  Use an empty --work folder.')
    seams = [r[2] for r in ramp if r[2]]; os.makedirs(a.out, exist_ok=True)
    for d in frame.grids: rows += write(frame, d, parts.get(who(frame.grids[d]['w'], d), []), ramp, seams, a, tally)
    rows.sort(key=lambda r: -r['area_cm2'])
    with open(f'{a.out}/changes.csv', 'w', newline='') as f: w = csv.DictWriter(f, ['folder', 'turn', 'moved_by', 'area_cm2', 'stability', 'row0', 'row1', 'col0', 'col1', 'x', 'y', 'z']); w.writeheader(); w.writerows(rows)
    share = lambda k: round(float(tally[k, 0] / tally[k, 1]), 4) if tally[k, 1] else None; r = dict(regions_renumbered=len(rows), area_renumbered_cm2=round(sum(r['area_cm2'] for r in rows), 2), seams=len(seams), seam_nodes_on_two_sheets=share(0), jumps=dict(note=f'share of mesh edges between rows more than {TEAR:g} voxels longer than usual', at_seams=share(1), elsewhere=share(2), input_fit=share(3)))
    if seams: C.log(f'  {len(seams)} seam(s): the two bands put {100 * (share(0) or 0):.1f}% of the shared mesh on different sheets; edges that jump: {100 * (share(1) or 0):.1f}% at the seams, {100 * (share(2) or 0):.1f}% elsewhere, {100 * (share(3) or 0):.1f}% in the input')
    return r


def _weight(z, r):
    """1 in the slices a band answers for, a smooth ramp in the slices it shares, 0 outside"""
    p, q, up, down = r; w = ((z >= p if not up else z >= up[0]) & (z < q if not down else z < down[1])).astype(np.float32); s = lambda t: t * t * (3 - 2 * t)
    if up: w = w * s(np.clip((z - up[0]) / (up[1] - up[0]), 0, 1)).astype(np.float32)
    if down: w = w * s(np.clip((down[1] - z) / (down[1] - down[0]), 0, 1)).astype(np.float32)
    return w


def write(frame, d, parts, ramp, seams, a, tally):
    """one grid.  tally: nodes on two sheets at the seams; jumping edges at seams, elsewhere, in the input: (count, of)"""
    q = frame.grids[d]; f = C.finer(q['step'], a.refine); H, L = q['shape']; h, l = (H - 1) * f + 1, (L - 1) * f + 1; chunk = max(1, min(128, 4000000 // l) // f) * f; meta = json.loads(io._get(f'{d}/meta.json') or b'{}'); meta['scale'] = [x * f for x in meta.get('scale') or [frame.scale / q['step']] * 2]
    name = place(frame, d); out = os.path.join(a.out, name); os.makedirs(out, exist_ok=True); X = [io.read_grid(f'{d}/{c}.tif').astype(np.float32) for c in 'xyz']; box = np.array([[np.inf, -np.inf]] * 3)
    W = [io.RowWriter(f'{out}/{n}.tif', (h, l), t) for n, t in (('x', 'f4'), ('y', 'f4'), ('z', 'f4'), ('stability', 'u1'), ('turn_shift', 'i4'), ('state', 'u1'))]; low = [np.zeros((H, L), t) for t in (np.uint8, np.int16)]; step = q['step'] / f; tail = None
    for r in range(0, h, chunk):
        e = min(r + chunk, h); lo, hi = r // f, min((e - 1) // f + 2, H); base = np.stack([x[lo:hi] for x in X], -1)
        P, inside = _up(base, f, r, e, lo) if f > 1 else (base[:e - r], (base[:e - r] > 0).all(-1)); raw = P * frame.scale; sm, sw = np.zeros_like(P), np.zeros(inside.shape, np.float32); A = [np.zeros(inside.shape, t) for t in (np.uint8, np.int16, np.uint8)]; best = np.zeros(inside.shape, np.float32); clash = np.zeros(inside.shape, bool)
        for g in parts:
            r1, c1 = g['r0'] * f, g['c0'] * f; n, m = g['shape']; u, v = max(r, r1), min(e, r1 + n)
            if u >= v: continue
            D = g.get('data')
            if D is None: D = g['data'] = _unpack(g)
            ok = D['ok'][u - r1:v - r1]; wt = np.where(ok, _weight(D['z0'][u - r1:v - r1], ramp[g['band']]), 0)
            if g['core']: wt[:, :g['core'][0] * f] = 0; wt[:, g['core'][1] * f if g['core'][1] + g['c0'] < L else m:] = 0
            s = slice(u - r, v - r), slice(c1, c1 + m); p = D['P'][u - r1:v - r1]; both = (sw[s] > 0) & (wt > 0); far = both & (np.linalg.norm(np.where(both[..., None], sm[s] / np.maximum(sw[s], 1e-9)[..., None] - p, 0), axis=-1) > TEAR); clash[s] |= far; tally[0] += far.sum(), both.sum(); sm[s] += p * wt[..., None]; sw[s] += wt; top = wt > best[s]; best[s] = np.maximum(best[s], wt)
            for B_, k in zip(A, ('conf', 'shift', 'state')): B_[s][top] = D[k][u - r1:v - r1][top]
            if v == r1 + n: g.pop('data', None)
        k = (sw > 0) & inside; P[k] = sm[k] / sw[k][..., None] / frame.scale; P[~inside] = -1; A[0][clash] = 1; A[2][clash] = 4
        for x in A: x[~k] = 0
        for w, x in zip(W, [P[..., 0], P[..., 1], P[..., 2], *A]): w.write(x)
        if inside.any(): box[:, 0] = np.minimum(box[:, 0], P[inside].min(0)); box[:, 1] = np.maximum(box[:, 1], P[inside].max(0))
        _jumps(P * frame.scale, raw, inside, k, tail, seams, step, tally); tail = P[-1:] * frame.scale, raw[-1:], inside[-1:], k[-1:]
        c = np.arange(r // f, (e - 1) // f + 1)                      # the input rows above this chunk are not needed again: keep the repaired nodes there, for the list of changes
        if len(c):
            for x, y in zip(X + low, [P[c * f - r][:, ::f, i] for i in range(3)] + [A[0][c * f - r][:, ::f], A[1][c * f - r][:, ::f]]): x[c] = y
    for w in W: w.close()
    io.write_meta(out, meta, np.where(np.isfinite(box), box, 0).tolist()); return regions(frame, d, name, X, low, f, a)


def regions(frame, d, name, X, low, f, a):
    """connected parts of a grid that moved by the same number of turns, measured on the nodes of the input"""
    conf, shift = low; q = frame.grids[d]; cell = (q['step'] * a.um * 1e-4) ** 2; labels = io.read_labels(d) if q['w'] is None else None; rows = []
    for v in np.unique(shift[shift != 0]):
        lab, _ = ni.label(shift == v); size = np.bincount(lab.ravel())
        for i, s in enumerate(ni.find_objects(lab), 1):
            if size[i] * cell < .02: continue
            g = lab[s] == i; t = q['w'] if labels is None else int(np.median(labels[s][g])); rows.append(dict(folder=name, turn='' if t is None else t, moved_by=int(v), area_cm2=round(float(size[i] * cell), 3), stability=round(float(conf[s][g].mean()) / 255, 2), row0=s[0].start * f, row1=(s[0].stop - 1) * f + 1, col0=s[1].start * f, col1=(s[1].stop - 1) * f + 1, **{c: round(float(x[s][g].mean()), 1) for c, x in zip('xyz', X)}))
    return rows


def _unpack(g):
    """one grid of one band, back in its own rows and columns"""
    d = np.load(g['file']); n = tuple(g['shape']); ok = np.unpackbits(d[f'{g["j"]}_ok'], count=n[0] * n[1]).reshape(n).astype(bool); out = dict(ok=ok)
    for k in ('P', 'z0', 'conf', 'shift', 'state'): v = d[f'{g["j"]}_{k}']; x = np.zeros(n + v.shape[1:], v.dtype); x[ok] = v; out[k] = x
    return out


def _jumps(P, raw, inside, k, tail, seams, step, tally):
    """count mesh edges between rows that are much longer than the step: P repaired, raw the input, k solved nodes"""
    if tail is not None: P, raw, inside, k = (np.concatenate(v) for v in zip(tail, (P, raw, inside, k)))
    g = inside[1:] & inside[:-1] & k[1:] & k[:-1]
    if not g.any(): return
    z = (raw[1:, :, 2] + raw[:-1, :, 2])[g] / 2; at = np.zeros(len(z), bool)
    for u, v in seams: at |= (z >= u) & (z < v)
    long = lambda Q: np.linalg.norm(Q[1:][g] - Q[:-1][g], axis=-1) > step + TEAR; j = long(P); tally[1] += j[at].sum(), at.sum(); tally[2] += j[~at].sum(), (~at).sum(); tally[3] += long(raw).sum(), len(z)


def _up(A, f, r, e, lo):
    """rows r..e of the f times finer grid, from the input rows that start at lo -> P, all four corners valid"""
    H, L = A.shape[:2]; good = (A > 0).all(-1); u, v = np.arange(r, e) / f - lo, np.arange((L - 1) * f + 1) / f; i, c = np.minimum(u.astype(int), max(H - 2, 0)), np.minimum(v.astype(int), L - 2); fr, fc = (u - i).astype(np.float32)[:, None], (v - c).astype(np.float32)[None]; i1 = np.minimum(i + 1, H - 1)
    def mix(B): t = B[i] * (1 - fr) + B[i1] * fr; return t[:, c] * (1 - fc) + t[:, c + 1] * fc
    return np.stack([mix(np.where(good, A[..., k], 0)) for k in range(3)], -1), mix(good.astype(np.float32)) > .999
