"""python run_native.py BLOCK_FOLDER... --fibres SCROLL=FILE.npz --out native.json
The official snap at the resolution it was made for: 2.4 um CT, default parameters, on windows of about 1.1 x 1.1 mm centred on
pieces of writing-layer fibre (so ruler 2 can judge them). Ours keeps reading 9.6 um. Same vertices, up to 8 windows per block,
drawn with a fixed seed. Only for blocks whose volume is a 2.4 um scan read at level 2 (PHercParis4, PHerc1451)."""
import argparse, json, os, random, time
import numpy as np
from scipy import ndimage as ni
from scipy.spatial import cKDTree
import rival
from ruler import Block, fibre_runs, fibres_in, height, snap
from run import ours, sheets
import vcio

BUCKET = "https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/"


def run(folder, lines, most=8, half=18):
    import offset_ct_snap as oc
    B = Block(folder)
    assert B.info["level"] == 2
    F, o = fibres_in(B, lines.get(B.info["scroll"], [])), np.array(B.info["o"])
    W = []
    for q in sheets(B, "leaf", 99):
        q["own"] = B.own(q["P"], q["v"]) if B.meshes else None
        T, ij, (h, w) = cKDTree(q["P"][q["v"]]), np.argwhere(q["v"]), q["v"].shape
        for r in fibre_runs(q["P"], q["v"], q["N"], F):
            if r[1] == "H":
                y, x = ij[T.query(r[2][len(r[2]) // 2])[1]]
                y0, x0 = int(np.clip(y - half, 0, max(0, h - 2 * half - 1))), int(np.clip(x - half, 0, max(0, w - 2 * half - 1)))
                s = np.s_[y0:y0 + 2 * half + 1, x0:x0 + 2 * half + 1]
                if q["v"][s].mean() > 0.95:
                    W.append((q, s))
    random.Random(5).shuffle(W)
    ct, p, whole, out = vcio.Level(BUCKET + B.info["vol"].rstrip("/"), 0, cache_mb=300), rival.params(), {}, []
    for q, s in W[:most]:
        t = time.time()
        P, v, N = q["P"][s], q["v"][s], q["N"][s]
        full = P[tuple(ni.distance_transform_edt(~v, return_distances=False, return_indices=True))]
        Q, _ = snap.refine(((full + o + 0.5) * 4 - 0.5).astype(np.float32), np.ones(v.shape, bool), 3)
        lo, hi = np.floor(Q.reshape(-1, 3).min(0)).astype(int) - 65, np.ceil(Q.reshape(-1, 3).max(0)).astype(int) + 66
        box = ct.read(lo, hi)
        t1 = time.process_time()
        r = oc.snap_to_paper(Q[..., ::-1].astype(np.float64), box, lo[::-1].astype(float), p)
        cpu = time.process_time() - t1
        X = (((r.snapped[..., ::-1] + 0.5) / 4 - 0.5) - o)[::3, ::3].astype(np.float32)
        k = (r.state > 0)[::3, ::3] & v
        if id(q) not in whole:
            whole[id(q)] = ours(0.5)(B, q)
        A, ka = whole[id(q)]
        runs, row = fibre_runs(P, v, N, F), {}
        for name, (Y, g) in {"before": (P, v), "official snap at 2.4 um": (X, k), "ours at 9.6 um": (A[s], ka[s])}.items():
            c = B.judge(P, v, N, q["own"][s] if B.meshes else None, Y, g, N)
            h = [height(Y[g], N[g], f) if g.sum() > 10 else np.full(len(f), np.nan) for _, hv, f, _ in runs if hv == "H"]
            row[name] = dict(count=c, fibres=dict(H=[[None if np.isnan(z) else round(float(z), 2) for z in a] for a in h]))
        out.append(row)
        print(os.path.basename(folder), f"window {len(out)}: official kept {k.sum() / v.sum():.2f} in {cpu:.1f} s cpu, ours kept {ka[s].sum() / v.sum():.2f}, {time.time() - t:.0f} s", flush=True)
    return dict(scroll=B.info["scroll"], windows=out)


if __name__ == "__main__":
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument("blocks", nargs="+")
    a.add_argument("--fibres", nargs="*", default=[])
    a.add_argument("--out", default="native.json")
    a = a.parse_args()
    lines = {}
    for x in a.fibres:
        s, f = x.split("=", 1)
        d = np.load(f)
        lines[s] = [(m[0], m[1], d[f"p{i}"].astype(float)) for i, m in enumerate(json.loads(str(d["meta"])))]
    D = json.load(open(a.out)) if os.path.isfile(a.out) else dict(blocks={})
    for b in a.blocks:
        D["blocks"][os.path.basename(b.rstrip("/"))] = run(b, lines)
        json.dump(D, open(a.out, "w"))
