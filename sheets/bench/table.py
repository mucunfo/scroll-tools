"""Tables over all blocks of one role, from WORK/results.

usage: table.py METHOD... [--role measure|tune] [--area 0.1] [--ref trusted|all] [--per-block]      METHOD is the NAME given to score.py; the first one is the first row

Every block has the same weight. A block where a method returned nothing counts as zero coverage and zero area. Purity is the mean over the blocks where the method
has a judged patch, and the number of such blocks is printed.
"""
import argparse
from common import *
from score import HEAD, row


def load(b, m):
    f = f'{WORK}/results/{b}/{m}.json'; return json.load(open(f)) if os.path.isfile(f) else None


def main(ms, role, area, all_, per):
    k = area + ('_all' if all_ else ''); B = [b['id'] for b in blocks(role)]; out = []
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
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); a.add_argument('methods', nargs='+'); a.add_argument('--role', default='measure'); a.add_argument('--area', default='0.1'); a.add_argument('--ref', default='trusted'); a.add_argument('--per-block', action='store_true'); a = a.parse_args()
    main(a.methods, a.role, a.area, a.ref == 'all', a.per_block)
