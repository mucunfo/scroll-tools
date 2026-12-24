"""Tables over all blocks of one role, from WORK/results.

usage: table.py METHOD... [--role measure|tune|atlas|extra] [--area 0.1] [--ref trusted|all] [--per-block] [--md]

METHOD is the NAME given to score.py, or NAME=LABEL; the first one is the first row. --md prints markdown: the tables of README.md, or with --per-block one row per block.

`area judged` is the share of the patch area that lies on trusted reference: purity says nothing about the rest. `off the layer` is the share of the area farther than 4 voxels from the
layer the patch is on, wherever that layer has reference within 12.6 voxels, mean over the blocks (PROTOCOL.md, section 5).

Every block has the same weight. A block where a method returned nothing counts as zero coverage and zero area. Purity is the mean over the blocks where the method
has a judged patch, and the number of such blocks is printed.
"""
import argparse
from common import *
from score import HEAD, row


def load(b, m):
    f = f'{WORK}/results/{b}/{m}.json'; return json.load(open(f)) if os.path.isfile(f) else None


def markdown(ms, role, area, all_, per):
    k = area + ('_all' if all_ else ''); B = [b['id'] for b in blocks(role)]; pc = lambda v, d=1: '-' if v is None else f'{100 * v:.{d}f} %'; zero = dict(patches=0, unique=0, coverage=0, mixed=0, judged=0, largest=0); lab = [m.split('=', 1)[-1] for m in ms]; X = {}
    for m in ms:
        for b in B: R = load(b, m.split('=')[0]); X[m, b] = {**zero, **((R or {}).get(k) or {}), 'cost': (R or {}).get('cost') or {}, 'run': R is not None}
    if per:
        print('| block | ' + ' | '.join(f'{l}: purity, mixed, covered, cm²' for l in lab) + ' |\n|---' + '|---' * len(ms) + '|')
        for b in B: print(f'| {b} | ' + ' | '.join(f"{pc(x.get('purity') if x['judged'] else None)}, {x['mixed']}/{x['judged']}, {pc(x['coverage'], 0)}, {x['unique']:.1f}" if x['run'] else 'not run' for x in (X[m, b] for m in ms)) + ' |')
        return
    print('| | area, repeats counted once | purity: mean, worst block | mixed patches | area judged | off the layer | reference covered: mean, worst block | processor time | area per processor hour | memory |\n|---|---|---|---|---|---|---|---|---|---|')
    for m, l in zip(ms, lab):
        x = [X[m, b] for b in B if X[m, b]['run']]; p = [q['purity'] for q in x if q['judged']]; c = [q['coverage'] for q in x]; u = [q['unique'] for q in x]; t = [q['cost']['cpu_s'] for q in x if q['cost'].get('cpu_s')]; full = len(t) == len(x); j = sum(q.get('judged_cm2') or 0 for q in x); a = sum(q.get('area') or 0 for q in x); f = [q['off_sheet'] for q in x if q.get('off_sheet') is not None]
        print(f"| {l} | {np.mean(u):.1f} cm² | {pc(np.mean(p) if p else None)}, {pc(min(p) if p else None)} | {sum(q['mixed'] for q in x)} of {sum(q['judged'] for q in x)} | {pc(j / a if a else None, 0)} | {pc(np.mean(f) if f else None, 0)} | {pc(np.mean(c), 0)}, {pc(min(c), 0)} | " + (f"{np.mean(t):.0f} s | {sum(u) / sum(t) * 3600:.0f} cm² | {max(q['cost']['rss_gb'] for q in x):.1f} GB |" if full else 'not known | - | - |') + ('' if len(x) == len(B) else f' <!-- {len(x)} of {len(B)} blocks -->'))


def main(ms, role, area, all_, per):
    ms = [m.split('=')[0] for m in ms]; k = area + ('_all' if all_ else ''); B = [b['id'] for b in blocks(role)]; out = []
    if per:
        print(HEAD)
        for b in B:
            for m in ms: R = load(b, m); print(row(b, m, R, k) if R else f'{b:7s} {m:22s} not run')
        print()
    print(f"{len(B)} blocks ({role}), patches of {area} cm2 or more, {'whole' if all_ else 'trusted'} reference")
    print(f"{'method':22s} {'blocks':>6s} | {'purity mean':>11s} {'worst':>7s} {'(n)':>4s} | {'mixed patches':>14s} | {'coverage mean':>13s} {'worst':>6s} | {'unique cm2':>10s} {'largest':>7s} | {'dist um':>7s} {'off':>6s} | {'CPU s mean':>10s} {'GB max':>6s} {'cm2/CPUh':>8s}")
    for m in ms:
        R = [load(b, m) for b in B]; n = sum(r is not None for r in R); r = [x.get(k, {}) if x else {} for x in R]; p = [x['purity'] for x in r if x.get('purity') is not None]; c = [x.get('coverage', 0) if x.get('patches') else 0 for x in r]; u = [x.get('unique', 0) if x.get('patches') else 0 for x in r]
        d = [x['dist_median_um'] for x in r if x.get('dist_median_um') is not None]; o = [x['off_sheet'] for x in r if x.get('off_sheet') is not None]; t = [(x or {}).get('cost') or {} for x in R]; cpu = [x['cpu_s'] for x in t if x.get('cpu_s')]; gb = [x['rss_gb'] for x in t if x.get('rss_gb')]
        s = lambda v, f: format(v, f) if v == v and v is not None else '-'.rjust(int(f.split('.')[0].rstrip('d') or 1)); mean = lambda v: float(np.mean(v)) if v else float('nan')
        full = len(cpu) == n and n; print(f"{m:22s} {n:3d}/{len(B):<2d} | {s(mean(p), '11.4f')} {s(min(p) if p else float('nan'), '7.4f')} {len(p):4d} | {sum(x.get('mixed', 0) for x in r):5d}/{sum(x.get('judged', 0) for x in r):<8d} | {s(mean(c), '13.3f')} {s(min(c), '6.3f')} | {s(mean(u), '10.2f')} {s(max([x.get('largest', 0) for x in r]), '7.2f')} | {s(mean(d), '7.1f')} {s(mean(o), '6.3f')} | {s(mean(cpu) if full else float('nan'), '10.0f')} {s(max(gb) if gb else float('nan'), '6.2f')} {s(sum(u) / sum(cpu) * 3600 if full else float('nan'), '8.0f')}")


if __name__ == '__main__':
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); a.add_argument('methods', nargs='+'); a.add_argument('--role', default='measure'); a.add_argument('--area', default='0.1'); a.add_argument('--ref', default='trusted'); a.add_argument('--per-block', action='store_true'); a.add_argument('--md', action='store_true'); a = a.parse_args()
    (markdown if a.md else main)(a.methods, a.role, a.area, a.ref == 'all', a.per_block)
