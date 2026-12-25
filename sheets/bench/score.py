"""Score one method on one block.

usage: score.py BLOCK NAME FOLDER... [--local] [--cost cost.json]

With more than one FOLDER the patches of all of them are scored as one method: what two sets cover together. FOLDER holds one tifxyz per patch (any depth), in voxels of the scroll's m7 prediction, or in block voxels with --local.
Prints the row and writes WORK/results/BLOCK/NAME.json. Definitions: PROTOCOL.md, section 5.
"""
import argparse, sys
from common import *
from scipy.spatial import cKDTree

NEAR, LAT, STEP = 4., 4., 6.
AREAS = (0.02, 0.1, 0.5)            # cm2; 0.1 is the main one
JUDGED, SHARE, FLOOR = 0.02, 0.05, 0.002


def patches(folder, o=(0, 0, 0)):
    """[(name, P in block voxels, valid)]"""
    out = []
    for d, _, f in sorted(os.walk(folder)):
        if 'x.tif' in f: P, ok = read_tifxyz(d); out.append((os.path.relpath(d, folder), P - np.float32(o), ok))
    return out


def score(ref, ps, n, um):
    cm2 = (um * 1e-4) ** 2; X, N, W, I, A, names = [], [], [], [], [], []
    for name, P, ok in ps:
        x, m, w, _ = sample(P, ok, STEP); i = ((x >= 0) & (x <= n - 1)).all(1); a = w[i].sum() * cm2
        if a < AREAS[0]: continue
        X.append(x[i]); N.append(m[i]); W.append(w[i] * cm2); I.append(np.full(i.sum(), len(A))); A.append(a); names.append(name)
    R = dict(files=len(ps))
    if not A: return R
    X, N, W, I = map(np.concatenate, (X, N, W, I)); A = np.array(A); K = len(ref['rel']); S = ref['s'].astype(int); T = cKDTree(ref['x']); rel = ref['rel'] > 0

    def on(Y, M, tree, rx, rn, idx=None, r=np.hypot(NEAR, LAT)):
        d, i = tree.query(Y, distance_upper_bound=r, workers=2); f = np.isfinite(d); i = np.where(f, i, 0); i = idx[i] if idx is not None else i; v = Y - rx[i]; h = (v * rn[i]).sum(1)
        return f & (np.maximum((v ** 2).sum(1) - h * h, 0) < LAT ** 2) & (np.abs((M * rn[i]).sum(1)) > .5), i, h
    f, i, h = on(X, N, T, ref['x'], ref['n']); f &= np.abs(h) <= NEAR; P = len(A); dup = duplicates(X, N, W, I, A)
    for tag, good in (('', ref['ok']), ('_all', np.ones(len(S), bool))):
        g = f & good[i]; H = np.zeros((P, K)); np.add.at(H, (I[g], S[i[g]]), W[g]); J = H.sum(1); dom = H.argmax(1); wrong = (H * rel[dom]).sum(1); unk = J - wrong - H[np.arange(P), dom]
        bad = rel[dom] & (H >= np.maximum(SHARE * J, FLOOR)[:, None]); mixed = bad.any(1)
        if tag == '':       # which patches are worst; distance to the sheet the patch is on, wherever that sheet has reference (up to 12 voxels away)
            R_wrong = wrong; D = []; Q = []
            for s in np.unique(dom[J > 0]):
                j = np.flatnonzero((S == s) & good); m = np.flatnonzero((dom[I] == s) & (J[I] > 0)); e, _, hh = on(X[m], N[m], cKDTree(ref['x'][j]), ref['x'], ref['n'], j, 12.6); D.append(np.abs(hh[e])); Q.append(m[e])
            D = np.concatenate(D) if D else np.zeros(0); Q = np.concatenate(Q) if Q else np.zeros(0, int)
        g0 = np.random.default_rng(0); rr = np.flatnonzero(good); rr = rr[g0.random(len(rr)) < min(1, 150000 / max(1, len(rr)))]
        for mn in AREAS:
            b = A >= mn; e = b & (J >= JUDGED); k = f'{mn}{tag}'; r = R[k] = dict(patches=int(b.sum()), area=A[b].sum(), unique=float((W * ~dup * b[I]).sum()), median=float(np.median(A[b])) if b.any() else 0, largest=A.max() if b.any() else 0,
                judged=int(e.sum()), judged_cm2=J[e].sum(), wrong_cm2=wrong[e].sum(), unknown_cm2=unk[e].sum(), purity=1 - wrong[e].sum() / max((J - unk)[e].sum(), 1e-12) if e.any() else None, mixed=int((e & mixed).sum()), mixed_share=float((e & mixed).sum() / e.sum()) if e.any() else None)
            m = np.flatnonzero(b[I] & (J[I] > 0)); r['coverage'] = 0.
            if len(m):
                d, q = cKDTree(X[m]).query(ref['x'][rr], k=12, distance_upper_bound=np.hypot(NEAR, 5.), workers=2); fq = np.isfinite(d); q = m[np.where(fq, q, 0)]; v = ref['x'][rr][:, None] - X[q]; hh = np.abs((v * ref['n'][rr][:, None]).sum(-1))
                r['coverage'] = float((ref['w'][rr] * (fq & (hh <= NEAR) & (dom[I[q]] == S[rr][:, None])).any(1)).sum() / ref['w'][rr].sum())
            if tag == '':
                u = b[I[Q]]; r['dist_median_um'] = float(np.median(D[u]) * um) if u.any() else None; r['off_sheet'] = float((W[Q][u] * (D[u] > NEAR)).sum() / W[Q][u].sum()) if u.any() else None
    k = np.argsort(-R_wrong)[:5]; R['worst'] = [[names[j], float(A[j]), float(R_wrong[j])] for j in k if R_wrong[j] > 0]; return R


def duplicates(X, N, W, I, A):
    """samples whose spot is already held by a larger patch of the same method (within 3 voxels off the sheet and 5.4 in all)"""
    rank = np.empty(len(A), int); rank[np.argsort(-A, kind='stable')] = np.arange(len(A)); r = rank[I]; T = cKDTree(X); out = np.zeros(len(X), bool)
    for c in range(0, len(X), 200000):
        e = slice(c, c + 200000); d, i = T.query(X[e], k=32, distance_upper_bound=5.4, workers=2); f = np.isfinite(d); i = np.where(f, i, 0); v = X[i] - X[e][:, None]; h = np.abs((v * N[e][:, None]).sum(-1))
        out[e] = (f & (h < 3) & (r[i] < r[e][:, None])).any(1)
    return out


HEAD = f"{'block':7s} {'method':22s} {'patches':>7s} {'cm2':>7s} {'unique':>7s} {'median':>6s} {'max':>5s} | {'judged':>6s} {'cm2':>6s} {'purity':>7s} {'mixed':>9s} | {'cover':>6s} {'dist um':>7s} {'off':>6s} | {'CPU s':>6s} {'GB':>5s} {'cm2/CPUh':>8s}"


def row(b, m, R, k='0.1'):
    r = R.get(k)
    if not r or not r['patches']: return f'{b:7s} {m:22s} nothing'
    c = R.get('cost') or {}; f = lambda v, s: '-'.rjust(int(s.split('.')[0])) if v is None else format(v, s)
    return f"{b:7s} {m:22s} {r['patches']:7d} {r['area']:7.2f} {r['unique']:7.2f} {r['median']:6.2f} {r['largest']:5.2f} | {r['judged']:6d} {r['judged_cm2']:6.2f} {f(r['purity'], '7.4f')} {r['mixed']:3d}/{r['judged']:<5d} | {r['coverage']:6.3f} {f(r.get('dist_median_um'), '7.1f')} {f(r.get('off_sheet'), '6.3f')} | {f(c.get('cpu_s'), '6.0f')} {f(c.get('rss_gb'), '5.2f')} {f(r['unique'] / c['cpu_s'] * 3600 if c.get('cpu_s') else None, '8.0f')}"


if __name__ == '__main__':
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); a.add_argument('block'); a.add_argument('name'); a.add_argument('folder', nargs='+'); a.add_argument('--local', action='store_true'); a.add_argument('--cost'); a.add_argument('--quiet', action='store_true'); a.add_argument('--near', type=float, default=NEAR, help='voxels off the sheet that still count; the protocol says 4'); a = a.parse_args()
    if a.near != NEAR: NEAR = a.near; a.name += f'@near{a.near:g}'
    b = block(a.block); ref = dict(np.load(f'{WORK}/ref/{a.block}.npz')); R = score(ref, [(f'{k}/{n}' if len(a.folder) > 1 else n, P, ok) for k, d in enumerate(a.folder) for n, P, ok in patches(d, (0, 0, 0) if a.local else b['o'])], b['n'], SCROLLS[b['scroll']]['um'])
    if a.cost: c = json.load(open(a.cost)); R['cost'] = dict(cpu_s=sum(x['cpu_s'] for x in c), rss_gb=max(x['rss_gb'] for x in c)) if isinstance(c, list) else c        # a list of steps (cost.py) or one record
    os.makedirs(f'{WORK}/results/{a.block}', exist_ok=True); json.dump(R, open(f'{WORK}/results/{a.block}/{a.name}.json', 'w'), default=float, indent=1)
    if not a.quiet: print(HEAD); [print(row(a.block, f'{a.name} >={k}', R, k)) for k in ('0.02', '0.1', '0.5', '0.1_all')]
