#!/usr/bin/env python3
"""The published segments of one scroll, as a reference for bench/score.py.

    python bench/fetch_segments.py PHerc0814 20250804134230 ref/PHerc0814        # also PHerc0841 20250821151531

Takes the tifxyz registered on that volume from the open data bucket."""
import os, re, sys, urllib.parse, urllib.request
S3 = 'https://vesuvius-challenge-open-data.s3.amazonaws.com/'
get = lambda u: urllib.request.urlopen(urllib.request.Request(u, headers={'User-Agent': 'restack-example'}), timeout=90).read()

if __name__ == '__main__':
    if len(sys.argv) != 4: raise SystemExit(__doc__)
    scroll, volume, out = sys.argv[1:]; ls = lambda p: re.findall('<Prefix>([^<]+/)</Prefix></CommonPrefixes>', get(f'{S3}?list-type=2&delimiter=/&prefix={urllib.parse.quote(p)}').decode()); n = 0
    for s in ls(f'{scroll}/segments/'):
        t = sorted((p for p in ls(s + 'mesh/') if f'-on-{volume}-' in p and p.endswith('.tifxyz/')), key=lambda p: ('-t2' not in p, p))
        if not t: continue
        d = f'{out}/{s.split("/")[-2]}'; os.makedirs(d, exist_ok=True); n += 1
        for f in ('x.tif', 'y.tif', 'z.tif', 'meta.json'):
            if not os.path.isfile(f'{d}/{f}'): b = get(S3 + t[0] + f); open(f'{d}/{f}.part', 'wb').write(b); os.replace(f'{d}/{f}.part', f'{d}/{f}')
    open(f'{out}/complete', 'w').close(); print(f'{n} segments in {out}')
