"""python table.py results.json [markdown]: the tables of the README from the raw counts of run.py"""
import json, sys
import numpy as np
from ruler import add, quantile, within


def main(path="results.json"):
    D = json.load(open(path))
    for kind, title in (("leaf", "sheets cut from the published m7 surface prediction"), ("mesh", "published meshes")):
        T = {b: r for b, r in D["blocks"].items() if kind in r and D["set"][b] == "test"}
        scrolls = sorted({r["scroll"] for r in T.values()})
        for s in scrolls + ["all"]:
            sel = [r for r in T.values() if s in (r["scroll"], "all")]
            if not sel:
                continue
            print(f"\n### {title}: {s}, {len(sel)} block(s), {sum(r[kind]['cm2'] for r in sel):.1f} cm2\n")
            print("| method | kept | in air | on another sheet | nearer to another winding (trusted / all) | distance to its own mesh, median um | writing-layer fibres within 19 um |")
            print("|---|---|---|---|---|---|---|")
            for m in sel[0][kind]["methods"]:
                a = add([r[kind]["methods"][m]["count"] for r in sel])
                h = [np.array(x, float) for r in sel for x in r[kind]["methods"][m]["fibres"]["H"]]
                n0 = max(1, a["n_before"])
                fib = "-"
                if h:
                    y = np.concatenate(h)
                    k = np.isfinite(y)
                    y = y[k]
                    fib = f"{(np.abs(y - np.median(y)) <= 2).sum() / len(k):.3f} (n {len(k)})"
                sw = d = o = "-"
                if a.get("judged"):
                    o = f"{a['other_after']} of {a['trusted']}"
                    sw = f"{a['trusted_after']} / {a['switch_after']}"
                    d = f"{quantile(a['dist_after'], 0.5) * 9.4:.0f}"
                print(f"| {m} | {a['n_after'] / n0:.3f} | {a['air_after'] / max(1, a['n_after']):.3f} | {o} | {sw} | {d} | {fib} |")


if __name__ == "__main__":
    main(*sys.argv[1:2])
