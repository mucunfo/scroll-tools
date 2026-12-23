"""python table_native.py native.json: the 2.4 um comparison, from the raw counts of run_native.py"""
import json, sys
import numpy as np
from ruler import add, quantile


def main(path="native.json"):
    D = json.load(open(path))["blocks"]
    W = [w for r in D.values() for w in r["windows"]]
    print(f"{len(W)} windows in {len(D)} blocks\n")
    print("| method | kept | in air | on another sheet | nearer to another winding (trusted / all) | distance to its own mesh, median um | writing-layer fibres within 19 um |")
    print("|---|---|---|---|---|---|---|")
    for m in W[0]:
        a = add([w[m]["count"] for w in W])
        y = np.concatenate([np.array(h, float) for w in W for h in w[m]["fibres"]["H"]])
        # one median per window would hide a sheet that sits at the wrong depth, so there is one for all windows
        k = np.isfinite(y)
        f = (np.abs(y[k] - np.median(y[k])) <= 2).sum() / len(k)
        s = [f"{a['other_after']} of {a['trusted']}", f"{a['trusted_after']} / {a['switch_after']}", f"{quantile(a['dist_after'], 0.5) * 9.6:.0f}"] if a.get("judged") else ["-"] * 3
        print(f"| {m} | {a['n_after'] / a['n_before']:.3f} | {a['air_after'] / max(1, a['n_after']):.3f} | {s[0]} | {s[1]} | {s[2]} | {f:.3f} (n {len(k)}, {k.mean():.2f} covered) |")


if __name__ == "__main__":
    main(*sys.argv[1:2])
