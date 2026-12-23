"""python run.py BLOCK_FOLDER... --fibres FIBRES.npz --out results.json: every method on every block, same vertices, raw counts.

BLOCK_FOLDER is what ruler.Block reads. FIBRES.npz holds, per scroll, arrays p0, p1, ... of points (zyx, voxels of the block's
level, whole scroll) and `meta`, a JSON list of [name, "H" or "V"]. Up to 10 sheets per block and kind, drawn with a fixed seed.
"""
import argparse, json, os, random, time
import numpy as np
import rival
from ruler import Block, add, fibre_runs, fibres_in, grid_step, height, snap


def reader(ct):
    def read(lo, hi):
        lo, hi = np.array(lo), np.array(hi)
        a, b = np.maximum(lo, 0), np.minimum(hi, ct.shape)
        out = np.zeros(hi - lo, np.uint8)
        if (b > a).all():
            out[tuple(slice(p - q, r - q) for p, q, r in zip(a, lo, b))] = ct[tuple(slice(p, r) for p, r in zip(a, b))]
        return out
    return read


def ours(hole):
    def f(B, q):
        r = snap.snap(reader(B.ct), q["P"], q["v"], B.info["um"], hole=hole)
        return r.P, r.ok
    return f


def official(scale):
    p = rival.params(scale)
    return lambda B, q: rival.snap(B.ct, q["P"], q["v"], p)


METHODS = {
    "before": lambda B, q: (q["P"], q["v"]),
    "constant shift": lambda B, q: (q["P"] + q["N"], q["v"]),
    "official snap, defaults": official(1.0),
    "official snap, lengths scaled": official(0.256),
    "ours, keep all": ours(0.0),
    "ours": ours(0.5),
}


def sheets(B, kind, most=10):
    if kind == "leaf":
        src = [(Z, ok, 3) for Z, ok in B.sheets]
    else:
        src = []
        for Z, ok in B.meshes:
            m = ok & ((Z > 0) & (Z < B.n)).all(-1)
            if m.sum() >= 250:
                src.append((Z, m, max(1, int(round(grid_step(Z, ok) / 3.33)))))
    if len(src) > most:
        src = [src[i] for i in sorted(random.Random(7).sample(range(len(src)), most))]
    out = []
    for Z, ok, f in src:
        P, v = snap.refine(Z, ok, f)
        N = snap.normals(P, v, snap.Params.base / (grid_step(Z, ok) / f))
        side = [np.mean([snap.kernel.sample(B.ct, P[v] + s * k * N[v]) for k in (2, 3, 4, 5, 6)]) for s in (1, -1)]
        if v.sum() > 500:
            out.append(dict(P=P, v=v, N=N if side[0] > side[1] else -N))
    return out


def run(folder, lines):
    B = Block(folder)
    F = fibres_in(B, lines.get(B.info["scroll"], []))
    out = dict(scroll=B.info["scroll"], corner=B.info["o"])
    for kind in ("leaf", "mesh"):
        S = sheets(B, kind)
        if not S:
            continue
        for q in S:
            q["own"] = B.own(q["P"], q["v"]) if B.meshes else None
            q["runs"] = fibre_runs(q["P"], q["v"], q["N"], F)
        out[kind] = dict(cm2=sum(int(q["v"].sum()) for q in S) * 3.33**2 * (B.info["um"] * 1e-4) ** 2, methods={})
        for name, f in METHODS.items():
            rows, fib, t = [], {"H": [], "V": []}, time.process_time()
            res = [f(B, q) for q in S]
            t = time.process_time() - t
            for q, (Q, vq) in zip(S, res):
                rows.append(B.judge(q["P"], q["v"], q["N"], q["own"], Q, vq, q["N"]))
                for _, hv, p, _ in q["runs"]:
                    if hv in fib:
                        h = height(Q[vq], q["N"][vq], p) if vq.any() else np.full(len(p), np.nan)
                        fib[hv].append([None if np.isnan(x) else round(float(x), 2) for x in h])
            out[kind]["methods"][name] = dict(count=add(rows), fibres=fib, cpu_s=round(t, 1))
    return out


def main():
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument("blocks", nargs="+")
    a.add_argument("--fibres", nargs="*", default=[], help="SCROLL=file.npz")
    a.add_argument("--out", default="results.json")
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


if __name__ == "__main__":
    main()
