"""Extra blocks for ATLAS-30K only, added after the freeze (PROTOCOL.md, section 8): the data set covers chosen windows, and most measured blocks fall between them.

usage: draw_atlas.py meta.parquet        same lattice, candidates and acceptance as draw_blocks.py, one block per scroll, plus: at least 5 cm2 of ATLAS-30K patches centred in the block
"""
import sys
from common import *
from draw_blocks import N, SEEN, MIN_OK, MIN_LAYERS, candidates, cross, made
from reference import build
import pyarrow.parquet as pq

SEED, MIN_ATLAS = 20261224, 5.0

if __name__ == '__main__':
    F = f'{HERE}/blocks.json'; J = json.load(open(F)); J['blocks'] = [b for b in J['blocks'] if b['role'] != 'atlas']; T = pq.read_table(sys.argv[1]).to_pylist(); g = np.random.default_rng(SEED); log = []
    for sc in ('PHerc0139', 'PHercParis4', 'PHerc0814', 'PHerc1447'):
        v = SCROLLS[sc]['vol'][:14]; r = [q for q in T if v in q['scan']]; c = np.array([q['centre_xyz'] for q in r], float)[:, ::-1]; a = np.array([q['area_cm2'] for q in r]); C = candidates(sc)
        C = [o for o in C if a[((c >= o) & (c < np.array(o) + N)).all(1)].sum() >= MIN_ATLAS and not any(s == sc and cross(o, p, m=m) for s, p, m in SEEN) and not any(b['scroll'] == sc and cross(o, b['o']) for b in J['blocks'])]
        log.append(f'{sc}: {len(C)} candidates with ATLAS-30K'); print(log[-1], flush=True)
        for i in g.spawn(1)[0].permutation(len(C)):
            b = dict(id=f"A{sc[5:].replace('Paris', 'P')}", scroll=sc, role='atlas', o=list(C[i]), n=N); R = made(b) or build(b); good = R['area_ok'] >= MIN_OK and R['layers_ok'] >= MIN_LAYERS and R['area_ok'] >= .4 * R['area_published']
            log.append(f"{b['id']} {C[i]} published {R['area_published']:.1f} trusted {R['area_ok']:.1f} cm2 layers {R['layers_ok']} -> {'taken' if good else 'refused'}"); print(log[-1], flush=True)
            if good: J['blocks'].append(b); break
    J['log_atlas'] = log; json.dump(J, open(F, 'w'), indent=1)
