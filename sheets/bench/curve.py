"""Coverage and purity of a seeded grower against the processor time it was given.

usage: curve.py BLOCK NAME FOLDER...      FOLDER is the OUT of rivals/tracks.py or rivals/growpatch.py; writes WORK/results/BLOCK/NAME.curve.json
"""
import sys
from common import *
from score import patches, score


def steps(out):
    """[(processor seconds so far, seeds so far, names of the patches so far)]"""
    L = json.load(open(out + '/cost.json')); t = 0; r = []; names = []; seeds = 0
    for s in L:
        t += s['cpu_s']
        if s['step'].startswith('grow'): J = json.load(open(f"{out}/log/batch{int(s['step'][4:]):03d}.json")); names = names + J['patches']; seeds += len(J['seeds']); r.append((t, seeds, set(names)))
        elif s['step'].startswith('round'): seeds = int(s['step'][5:]); r.append((t, seeds, {f's{i}' for i in range(seeds)}))
    return r


def main(b, name, out, points=8):
    B = block(b); ref = dict(np.load(f'{WORK}/ref/{b}.npz')); P = patches(out + '/tifxyz'); S = steps(out); S = [S[i] for i in sorted({int(round(k)) for k in np.linspace(0, len(S) - 1, min(points, len(S)))})]; C = []
    for t, seeds, names in S:
        r = score(ref, [p for p in P if p[0].split('/')[0] in names], B['n'], SCROLLS[B['scroll']]['um']).get('0.1') or {}
        C.append(dict(cpu_s=t, seeds=seeds, patches=r.get('patches', 0), unique=r.get('unique', 0), coverage=r.get('coverage', 0), purity=r.get('purity'), mixed=r.get('mixed', 0), judged=r.get('judged', 0))); q = C[-1]
        print(f"{b:7s} {name:16s} CPU {t:6.0f} s seeds {seeds:5d} patches {q['patches']:4d} unique {q['unique']:6.2f} cm2 coverage {q['coverage']:.3f} purity {q['purity'] if q['purity'] is None else round(q['purity'], 4)} mixed {q['mixed']}/{q['judged']}", flush=True)
    os.makedirs(f'{WORK}/results/{b}', exist_ok=True); json.dump(C, open(f'{WORK}/results/{b}/{name}.curve.json', 'w'), default=float, indent=1)


if __name__ == '__main__': main(*sys.argv[1:4])
