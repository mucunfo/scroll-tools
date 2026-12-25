"""The check of docs/HELDOUT.md again, one block at a time, on a processor. Prints each number next to the published one.

  python repeat.py 1667-f640                 sheets: input, reference, sheets.py, score (any id of blocks.json)
  python repeat.py --ink 1667-e640           ink on the traced sheets and on the published meshes, at the same labelled points (blocks of pairs.json)
  python repeat.py --page P4-121321-0        ink on one window of a published mesh, against its label (pages.json)
  python repeat.py --bench SCRIPT ARGS...    any script of the folder above with the blocks of this folder: --bench table.py sheets --role block

sheets.py and ink.py are taken from the commit that was measured (needs the git history; --tool FOLDER runs another copy of scroll-tools).
Everything is kept under work/ and a step that is finished is skipped.
"""
import argparse, glob, json, lzma, os, runpy, subprocess, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
BENCH = os.path.dirname(HERE)
ROOT = os.path.dirname(os.path.dirname(BENCH))
COMMIT = '28a193ddd5268a5bf4f260bb9ca5cb4e6dfaebf2'
WORK = os.environ['SHEETS_BENCH_WORK'] = os.path.abspath(os.environ.get('SHEETS_BENCH_WORK', f'{HERE}/work'))
if os.path.realpath(WORK) == os.path.realpath(f'{BENCH}/work'):
    sys.exit('SHEETS_BENCH_WORK: use another folder; the benchmark keeps the published meshes there with these slices cut out')
sys.path.insert(0, BENCH)
import common


# ---------------------------------------------------------------- the benchmark, opened for the blocks of this folder
class OwnSurface:
    """PHerc1667 has no published m7 prediction. surface/ID.xz holds ours: one bit per voxel of the block (surface_m7.py made them)."""

    def __init__(self):
        self.loaded = {}

    def read(self, *box):
        for b in common.blocks('block'):
            if b['scroll'] == 'PHerc1667' and all(o <= lo and hi <= o + b['n'] for o, (lo, hi) in zip(b['o'], box)):
                if b['id'] not in self.loaded:
                    bits = np.frombuffer(lzma.open(f'{HERE}/surface/{b["id"]}.xz').read(), np.uint8)
                    self.loaded = {b['id']: np.unpackbits(bits).reshape((b['n'],) * 3)}
                return self.loaded[b['id']][tuple(slice(lo - o, hi - o) for o, (lo, hi) in zip(b['o'], box))]
        raise SystemExit(f'no surface of PHerc1667 at {box}')


def blocks(role=None):
    with open(f'{HERE}/blocks.json') as f:
        return [b for b in json.load(f)['blocks'] if role in (None, b['role'])]


published_prediction, own = common.prediction, OwnSurface()
common.blocks = blocks
common.prediction = lambda scroll: own if scroll == 'PHerc1667' else published_prediction(scroll)
common.SCROLLS['PHerc1667'] = dict(vol='20251217075048-2.399um-0.2m-78keV-masked', lvl=2, um=9.596, kind='meshes')
common.HELD_OUT_SCROLLS = ('PHerc0332', 'PHerc0172')  # still closed
common.HELD_OUT_Z.clear()


def tool(folder):
    """Folder of scroll-tools whose sheets.py and ink.py run."""
    given, folder = folder, os.path.abspath(folder or f'{WORK}/tool-{COMMIT[:7]}')
    if not given and not os.path.isfile(f'{folder}/ink/ink.py'):
        os.makedirs(folder, exist_ok=True)
        pack = subprocess.run(['git', '-C', ROOT, 'archive', '--format=tar', COMMIT, 'sheets', 'ink'], capture_output=True)
        if pack.returncode:
            sys.exit(f'commit {COMMIT[:7]} is not here. Clone with git and the whole history (git fetch --unshallow), or pass --tool FOLDER')
        subprocess.run(['tar', '-x', '-C', folder], input=pack.stdout, check=True)
    if not os.path.isfile(f'{folder}/sheets/libsheets.so'):
        subprocess.run(['make', '-s', '-C', f'{folder}/sheets'], check=True)  # here, so that its time is not counted
    return folder


def show(value, percent=False):
    return '-' if value in (None, '') else f'{100 * float(value):.1f} %' if percent else f'{float(value):.3f}'


# ---------------------------------------------------------------- sheets
def trace(block, code, threads):
    import cost
    import crop

    out = f'{WORK}/out/{block["id"]}/sheets'
    if not os.path.isfile(f'{out}/used.json'):
        crop.crop(block)
        os.makedirs(out, exist_ok=True)
        um = common.SCROLLS[block['scroll']]['um']
        command = [sys.executable, f'{code}/sheets/sheets.py', f'{WORK}/input/{block["id"]}/pred.zarr', out]
        command += ['--um', str(um), '--threads', str(threads), '--clean']
        with open(f'{out}/run.log', 'w') as log:
            if cost.run(f'{out}/running.json', 'sheets', command, stdout=log, stderr=log):
                os.remove(f'{out}/running.json')
                sys.exit(f'sheets.py stopped, see {out}/run.log')
        os.replace(f'{out}/running.json', f'{out}/used.json')
        if not os.path.islink(f'{out}/tifxyz'):
            os.symlink('sheets', f'{out}/tifxyz')
    return out


def sheets(name, code, threads):
    import csv
    import reference
    import score

    block = common.block(name)
    out = trace(block, code, threads)
    if not os.path.isfile(f'{WORK}/ref/{name}.npz'):
        reference.build(block)
    ref = dict(np.load(f'{WORK}/ref/{name}.npz'))
    result = score.score(ref, score.patches(f'{out}/sheets'), block['n'], common.SCROLLS[block['scroll']]['um'])
    with open(f'{out}/used.json') as f:
        used = json.load(f)[-1]
    result['cost'] = dict(cpu_s=used['cpu_s'], rss_gb=used['rss_gb'])
    os.makedirs(f'{WORK}/results/{name}', exist_ok=True)
    with open(f'{WORK}/results/{name}/sheets.json', 'w') as f:
        json.dump(result, f, default=float, indent=1)
    with open(f'{HERE}/scores.csv') as f:
        rows = [r for r in csv.DictReader(f) if (r['block'], r['method'], r['reference']) == (name, 'sheets', 'trusted')]
    print(f'{name}: sheets.py, trusted reference\n| patches of | | covered | purity | mixed | cm2, repeats once | processor |\n|---|---|---|---|---|---|---|')
    for row in rows:
        here = result.get(row['min_cm2']) or dict.fromkeys(('coverage', 'mixed', 'judged', 'unique'), 0)
        for title, r, area, cpu in (('published', row, row['unique_cm2'], row['cpu_s']), ('here', here, here['unique'], used['cpu_s'])):
            cells = [show(r['coverage'], True), show(r.get('purity'), True), f'{r["mixed"]}/{r["judged"]}', show(area), f'{float(cpu):.0f} s']
            print(f'| {row["min_cm2"]} cm2 or more | {title} | ' + ' | '.join(cells) + ' |')


# ---------------------------------------------------------------- ink
def ink(code, threads, *arguments):
    command = [sys.executable, f'{code}/ink/ink.py', *map(str, arguments), '--threads', str(threads)]
    subprocess.run(command, check=True, stdout=subprocess.DEVNULL)


def tools_of(code):
    sys.path[:0] = [f'{code}/ink', f'{code}/ink/eval']
    import labels
    import sheet

    return labels, sheet


def auc(labels, value, is_ink):
    if len(value) < 50 or is_ink.all() or not is_ink.any():
        return None
    return labels.auc(np.round(value * 254).astype(int), is_ink)[0]


def nearest(labels, folder, name, level, points, reach):
    """For labelled points: distance to the nearest pixel of a page that was read, and its ink."""
    from scipy.spatial import cKDTree

    page, value, seen = labels.load_page(folder, name, level)
    place, row, col = labels.page_points(page, seen, 2)
    near = ((place >= points.min(0) - reach) & (place <= points.max(0) + reach)).all(1)
    distance, found = np.full(len(points), np.inf), np.zeros(len(points))
    if near.sum() >= 4:
        d, i = cKDTree(place[near]).query(points, distance_upper_bound=reach)
        there = np.isfinite(d)
        distance[there], found[there] = d[there], value[row[near][i[there]], col[near][i[there]]]
    return distance, found


def ink_pairs(name, code, threads):
    labels, sheet = tools_of(code)
    block = common.block(name)
    with open(f'{HERE}/pairs.json') as f:
        table = json.load(f)
    pairs = [p for p in table['pairs'] if p['block'] == name]
    if not pairs:
        sys.exit(f'{name} has no pair. Blocks with pairs: ' + ', '.join(dict.fromkeys(p['block'] for p in table['pairs'])))
    scroll = common.SCROLLS[block['scroll']]
    level, um, folder = scroll['lvl'], scroll['um'], f'{WORK}/ink/{name}'
    volume = common.BUCKET + common.volume_path(block['scroll'])
    traced = trace(block, code, threads)

    # the sheets of the block, moved to their place in the scan, and read
    for file in glob.glob(f'{traced}/sheets/*/x.tif'):
        file = os.path.dirname(file)
        one = sheet.load(file)
        one.points = one.points + np.float32(block['o'][::-1])
        sheet.save(f'{folder}/traced/{os.path.basename(file)}.tifxyz', one, os.path.basename(file), um)
    axis = table['axis'].get(block['scroll'])
    grid = ['--level', level, '--mesh-level', level, '--um', um]
    ink(code, threads, 'batch', f'{folder}/traced', volume, *grid, '-o', f'{folder}/ink_traced', '--min-cm2', 0.1, *(['--umbilicus', axis] if axis else []))
    read = sorted(os.path.basename(os.path.dirname(f)) for f in glob.glob(f'{folder}/ink_traced/*/report.json'))

    print(f'{name}: {len(read)} traced sheets read\n| segment | compared points | AUC published mesh: published, here | AUC traced sheet: published, here |\n|---|---|---|---|')
    masks = np.load(f'{HERE}/read_cells.npz')
    for p in pairs:
        # the same part of the published mesh, read
        mesh, out = os.path.basename(p['mesh'].rstrip('/')).removesuffix('.tifxyz'), f'{folder}/ink_published/{p["segment"]}'
        if not os.path.isfile(f'{out}/report.json'):
            one = sheet.load(p['mesh'])
            (r0, r1), (c0, c1) = (map(int, text.split(':')) for text in p['read'])
            keep = np.zeros(one.valid.shape, bool)
            keep[r0:r1, c0:c1] = np.unpackbits(masks[f'{name}/{p["segment"]}'], count=(r1 - r0) * (c1 - c0)).reshape(r1 - r0, c1 - c0)
            one.valid &= keep
            one.points = np.where(one.valid[..., None], one.points, -1).astype(np.float32)
            sheet.save(f'{folder}/published/{mesh}.tifxyz', one, mesh, um / 2**level)
            ink(code, threads, 'read', f'{folder}/published/{mesh}.tifxyz', volume, '-o', out, '--face', 'front', '--level', level, '--cells', *p['read'], '--no-layers')

        # labelled points inside the block and outside the slices that were free
        points, is_ink, _ = labels.labelled_points(dict(p, mesh=p['mesh'], cells=p['cells']))
        z = points[:, 2] * 2**level
        low, high = BAND.get(block['scroll'], (0, np.inf))
        inside = ((points[:, ::-1] >= block['o']) & (points[:, ::-1] < np.array(block['o']) + block['n'])).all(1)
        inside &= (z >= low) & (z < high)
        points, is_ink = points[inside], is_ink[inside]

        far, value = nearest(labels, out, mesh, level, points, labels.FAR)
        best, mine = np.full(len(points), np.inf), np.zeros(len(points))
        for one in read:
            d, v = nearest(labels, f'{folder}/ink_traced/{one}', one, level, points, 6)
            closer = d < best
            best[closer], mine[closer] = d[closer], v[closer]
        both = np.isfinite(far) & np.isfinite(best)
        cells = [f'{p["compared_points"]}, {both.sum()}']
        cells += [f'{show(p[key])}, {show(auc(labels, v[both], is_ink[both]))}' for key, v in (('auc_published', value), ('auc_traced', mine))]
        print(f'| {p["segment"][:22]} | ' + ' | '.join(cells) + ' |', flush=True)


BAND = {'PHercParis4': (44000, 50000), 'PHerc0139': (5229, 6341)}  # slices of the scan that were set aside


def page(name, code, threads):
    labels, _ = tools_of(code)
    with open(f'{HERE}/pages.json') as f:
        p = next((p for p in json.load(f)['pages'] if p['name'] == name), None)
    if not p:
        sys.exit(f'{name} is not in pages.json')
    out = f'{WORK}/pages/{name}'
    if not os.path.isfile(f'{out}/report.json'):
        ink(code, threads, 'read', p['mesh'].rstrip('/'), p['volume'], '-o', out, '--face', 'front', '--level', p['level'], '--cells', *p['cells'], '--no-layers')
    grid, value, seen = labels.load_page(out, os.path.basename(p['mesh'].rstrip('/')).removesuffix('.tifxyz'), p['level'])
    points, is_ink, _ = labels.labelled_points(p)
    z = points[:, 2] * 2 ** p['level']
    inside = (z >= p['z'][0]) & (z < (p['z'][1] or np.inf))
    row, col, found = labels.match(points[inside], grid, seen)
    with open(f'{out}/report.json') as f:
        report = json.load(f)
    here = auc(labels, value[row[found], col[found]], is_ink[inside][found])
    print(f'{name}: AUC published {p["auc"]:.3f}, here {show(here)}; writing score published {p["score"]:.2f}, here {report["score"]:.2f}')


if __name__ == '__main__':
    if sys.argv[1:2] == ['--bench']:
        script = f'{BENCH}/{sys.argv[2]}' if not os.path.isfile(sys.argv[2]) else os.path.abspath(sys.argv[2])
        sys.argv = sys.argv[2:]
        sys.path.insert(0, os.path.dirname(script))
        runpy.run_path(script, run_name='__main__')
        sys.exit()
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('names', nargs='+')
    p.add_argument('--ink', action='store_true')
    p.add_argument('--page', action='store_true')
    p.add_argument('--tool', help='folder of scroll-tools whose sheets.py and ink.py run, instead of the measured commit')
    p.add_argument('--threads', type=int, default=2)
    o = p.parse_args()
    for name in o.names:
        (ink_pairs if o.ink else page if o.page else sheets)(name, tool(o.tool), o.threads)
