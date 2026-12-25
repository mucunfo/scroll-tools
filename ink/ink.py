#!/usr/bin/env python3
"""Read ink on a CPU from sheets of papyrus.

  ink.py read  SHEET VOLUME -o OUT     one tifxyz sheet -> flattened layers, ink map, pictures with a 1 cm bar
  ink.py batch FOLDER VOLUME -o OUT    every tifxyz under FOLDER, sorted by how much looks like writing;
                                       can be stopped and started again

SHEET and VOLUME (OME-Zarr) may be local, http(s):// or s3://. Only the chunks a sheet crosses are read.
"""

import argparse
import glob
import hashlib
import html
import json
import os
import re
import sys
import time
import traceback

os.environ.setdefault('OMP_NUM_THREADS', '1')

import numpy as np

import controls
import face
import figure
import flatten
import rows
import score
import sheet as sheets
from models import HALF, MODELS, model_file, read_ink
from page import Page
from vol import Volume, write_zarr

VERSION = 3  # raise it when the same input would give another result: a batch then reads its sheets again
HOLD_MARGIN = 40  # voxels kept free on each side of a held-out range
DEEP = 16  # layers on each side of the surface in layers.zarr


def voxel_um(path, level):
    """Voxel size from a name such as 20250821151531-9.366um-1.2m-113keV-masked.zarr"""
    found = re.search(r'(\d+(?:\.\d+)?)um', str(path))
    return float(found.group(1)) * 2**level if found else None


def grid_size(sheet):
    """Pixels between the first and the last points of the grid: the page as --turn writes it."""
    return tuple(round((n - 1) * sheet.step) for n in sheet.valid.shape)


def turned_window(window, size):
    """(row0, row1, col0, col1) of the same place on the page turned by 180 degrees; size: `grid_size` of its sheet"""
    row0, row1, col0, col1 = window
    return size[0] - row1, size[0] - row0, size[1] - col1, size[1] - col0


def mirrored(values, step):
    """A map of a page as the map of `Sheet.turned_over`: the same papyrus seen from behind.

    The last cell of a page is half empty (a grid of n points has n - 1 cells), and stays on the right.
    """
    used = min(values.shape[1], int(round(values.shape[1] - step)))
    out = np.zeros_like(values)
    out[:, :used] = values[:, :used][:, ::-1]
    return out


def mirrored_window(window, shape, step):
    row0, row1, col0, col1 = window
    used = int(round(shape[1] - step))
    return row0, row1, max(used - col1, 0), max(used - col0, 0)


def write_json(path, data):
    with open(path + '.part', 'w') as f:
        json.dump(data, f, indent=1)
    os.replace(path + '.part', path)


class Reader:
    """The scan, the networks and the options, shared by all sheets."""

    def __init__(self, options):
        from net import Net

        self.options = o = options
        self.um = o.um
        self.hold = [tuple(float(z) / 2**o.level for z in text.split(':')) for text in o.hold_out]
        self.volume = Volume(o.volume, o.level, cache_mb=o.cache_mb, hold=self.hold)
        self.nets = []
        for name in o.model:
            tile = o.tile or (MODELS[name].tile if name in MODELS else 256)
            self.nets.append(Net(model_file(name, o.weights), tile, o.threads, o.precision))
        self.earlier = earlier_sides(o.face_from) if o.face_from else {}
        self.axis = face.load_axis(o.umbilicus, o.volume, o.um, o.umbilicus_um) if o.umbilicus else None

    # ------------------------------------------------------------ geometry
    def load(self, path):
        """The part of a sheet that may be read, in voxels of the level that is read."""
        o = self.options
        sheet = sheets.load(path).scaled(2.0 ** (o.mesh_level - o.level))
        if o.cells:
            sheet = sheet.window(*(slice(*map(int, text.split(':'))) for text in o.cells))
        for low, high in self.hold:
            z = sheet.points[..., 2]
            sheet.valid = sheet.valid & ~((z >= low - HOLD_MARGIN) & (z < high + HOLD_MARGIN))
        if not sheet.cells().any():
            raise ValueError('nothing left of the sheet')
        depth, height, width = self.volume.shape
        points = sheet.points[sheet.valid]
        outside = float((points >= (width, height, depth)).any(1).mean())
        if outside > 0.5:
            raise ValueError(f'{outside:.0%} of the sheet lies outside the scan: is --mesh-level right?')
        return sheet

    def side(self, sheet, path):
        """Side(front, decided, evidence) of a sheet on its own."""
        if self.options.face != 'auto':
            return self.given_side()
        known = self.known_side(path)
        if self.earlier and not known:
            raise SystemExit(f'--face-from: no report there is about {path}')
        return known or face.decide([sheet], self.um, self.volume, self.axis)[0]

    def known_side(self, path):
        """The side an earlier run decided, or None. A batch sees the neighbours of a sheet, a sheet read alone does not."""
        noted = sheets.noted_side(path)
        if noted.get('decided'):  # written by this tool, which turns the written side to the front
            return face.Side(bool(noted['front']), True, dict(inherited=str(path)))
        return self.earlier.get(place(path))

    def given_side(self):
        return face.Side(self.options.face != 'back', self.options.face != 'both', dict(given=self.options.face))

    def lay_out(self, sheet, info):
        """Flatten the sheet if it needs it. Notes what it did and how much papyrus was left out."""
        o = self.options
        before = sheet.area_cm2(self.um)
        low, high = sheet.stretch()
        distortion = float(np.percentile(high / np.maximum(low, 1e-3), 90))
        along, down = (np.median(e[sheet.cells()][:, 2]) for e in sheet.edges())
        tilt = np.degrees(np.arctan2(abs(along), abs(down)))  # rows of a page should follow z
        scale = np.median(np.sqrt(low * high))
        info.update(area_sheet_cm2=round(before, 3), distortion_p90=round(distortion, 3), flattened=False)
        if o.flatten == 'always' or (o.flatten == 'auto' and (distortion > 1.12 or tilt > 8 or not 0.9 < scale < 1.1)):
            smallest = o.min_piece_cm2 / (self.um * 1e-4) ** 2
            sheet, pieces, left_out = flatten.flatten(sheet, smallest)
            low, high = sheet.stretch()
            distortion = float(np.percentile(high / np.maximum(low, 1e-3), 90))
            info.update(
                flattened=True, pieces=pieces, pieces_left_out=left_out, distortion_p90_after=round(distortion, 3)
            )
        return sheet

    # ------------------------------------------------------------ one sheet
    def read(self, path, out, name, side=None, sheet=None):
        """Read one sheet and write everything about it to the folder `out`. -> the report

        Big sheets go through in blocks: memory stays flat, and a run that is stopped goes on at the next block.
        """
        o, um, volume = self.options, self.um, self.volume
        wall, cpu, received = time.time(), time.process_time(), volume.store.bytes
        info = {}
        sheet = self.load(path) if sheet is None else sheet
        side = side or self.side(sheet, path)
        if not side.front:
            sheet = sheet.turned_over()
        sheet = self.lay_out(sheet, info)
        window = self.control_window(sheet)  # a wrong --window stops here, not after an hour of reading
        os.makedirs(out, exist_ok=True)

        key = self.run_key(path, side)
        page = self.read_page(sheet, not side.decided, out, key)
        area = float(page.mask.sum()) * (um * 1e-4) ** 2
        lost = 1 - area / max(info['area_sheet_cm2'], 1e-9)
        if lost > 0.02:
            print(
                f'{name}: {lost:.0%} of the sheet was not read (loose pieces under {o.min_piece_cm2} cm2)', flush=True
            )
        if not area:
            raise ValueError('the sheet is too small to read')

        report = dict(sheet=name, source=str(path), volume=volume.path, level=volume.level, um=um, models=o.model)
        report.update(depth=o.depth, turn=o.turn)
        report.update(face='front' if side.front else 'back', face_decided=side.decided, face_evidence=side.evidence)
        report.update(score.writing(page.ink, page.mask, um, page.papyrus))
        report.update(info, area_not_read=round(max(lost, 0), 3))
        if report['flooded'] > 0.1:
            print(
                f'{name}: on {report["flooded"]:.0%} of the page nearly everything is called ink; not writing',
                flush=True,
            )
        page_px = self.write_results(sheet, page, side, out, name, report)
        cpu = time.process_time() - cpu + page.cpu_before
        if o.controls:
            report['controls'] = self.controls(sheet, page, out, name, side, window)
        report.update(
            page_px=page_px,
            cpu_s=round(cpu, 1),
            cpu_s_cm2=round(cpu / area, 1),
            render_cpu_s=round(page.state['render_cpu'], 1),
            wall_s=round(time.time() - wall, 1),
            read_mb=round((volume.store.bytes - received) / 1e6, 1),
            layer_mean=page.layer_means(),
            run=key,
        )
        page.close()
        write_json(f'{out}/report.json', report)
        return report

    def read_page(self, sheet, both, out, key):
        """Render and read the page block by block. both: read it from the back as well."""
        o = self.options
        half = DEEP if o.layers else HALF
        height, width = sheets.page_size(sheet)
        page = Page(out, key, height, width, half, both, o.layers)
        margin = max(net.tile for net in self.nets) // 2

        for row, col in [(r, c) for r in range(0, height, o.block) for c in range(0, width, o.block)]:
            if page.has((row, col)):
                continue
            start = time.process_time()
            row1, col1 = min(row + o.block, height), min(col + o.block, width)
            roi = max(0, row - margin), min(height, row1 + margin), max(0, col - margin), min(width, col1 + margin)
            stack, seen = sheets.render(sheet, self.volume, half, o.depth or None, roi)
            render_cpu = time.process_time() - start
            inner = slice(row - roi[0], row1 - roi[0]), slice(col - roi[2], col1 - roi[2])
            here = slice(row, row1), slice(col, col1)
            if seen.any():
                read = lambda back: read_ink(self.nets, stack, seen, half, o.overlap, back, view_count=o.views)[inner]
                page.mask[here] = seen[inner]
                page.ink[here], page.papyrus[here] = read(False), figure.fibres(stack, half)[inner]
                if both:
                    page.ink_back[here] = read(True)
                    page.papyrus_back[here] = figure.fibres(stack, half, back=True)[inner]
                if o.layers:
                    page.layers[(slice(None),) + here] = stack[(slice(None),) + inner]
            total = stack[(slice(None),) + inner][:, seen[inner]].sum(1)
            page.finish_block((row, col), total, time.process_time() - start, render_cpu)
        return page

    def controls(self, sheet, page, out, name, side, window):
        """Where the side is not decided and no window was given, the controls are for the side that looks more like writing."""
        o, um = self.options, self.um
        ink, mask, other = page.ink, page.mask, False
        if not side.decided and not window:
            back = mirrored(page.ink_back, sheet.step)
            other = score.writing(back, mirrored(mask, sheet.step), um)['score'] > score.writing(ink, mask, um)['score']
        if other:
            sheet, ink, mask = sheet.turned_over(), back, mirrored(mask, sheet.step)
        try:
            maps, window, spacing = controls.run(
                sheet, self.volume, self.nets, ink, mask, um, o.overlap, o.depth, o.views, window=window
            )
        except (ValueError, IndexError) as e:
            print(f'controls failed ({e}); the page itself is kept', file=sys.stderr)
            return None
        low, high = figure.ink_window(ink, mask)
        found = controls.table(maps, um)
        mixed = {line['map'] for line in found if line.get('mixed')}
        tiles = [
            (title + (', not empty' if title in mixed else ''), figure.grey(ink, mask, low, high))
            for title, ink, mask in maps
        ]
        caption = f'{name}, controls: same model, same display window, where the letters of this page cannot be'
        figure.panel(tiles, um, 4, 460, caption).save(f'{out}/{name}_controls.png')
        window = mirrored_window(window, mask.shape, sheet.step) if other else window
        window = turned_window(window, grid_size(sheet)) if o.turn else window
        about = dict(side='other side' if other else 'page', window=[int(v) for v in window], winding_um=round(spacing))
        return dict(about, maps=found, **controls.verdict(found))

    def control_window(self, sheet):
        """--window in pixels of the page as it was laid out, or None. With --turn the reader sees the page turned."""
        if not self.options.window:
            return None
        height, width = sheets.page_size(sheet)
        window = self.options.window
        row0, row1, col0, col1 = turned_window(window, grid_size(sheet)) if self.options.turn else window
        row0, row1, col0, col1 = max(row0, 0), min(row1, height), max(col0, 0), min(col1, width)
        if row1 - row0 < 64 or col1 - col0 < 64:
            raise SystemExit(f'--window: less than 64 pixels of it are on the page, which is {height} x {width}')
        return row0, row1, col0, col1

    def write_results(self, sheet, page, side, out, name, report):
        import tifffile

        o, um = self.options, self.um
        mask = page.mask
        # the grid ends one step before the page does: turning the whole page would shift it against NAME.tifxyz
        ends = tuple(slice(0, n) for n in grid_size(sheet))
        turn = (lambda a: a[(...,) + ends][..., ::-1, ::-1]) if o.turn else (lambda a: a)
        if page.layers is not None:
            layers = turn(page.layers)
            attrs = dict(source=report['source'], volume=self.volume.path, um=um, surface_layer=page.half)
            write_zarr(f'{out}/layers.zarr', layers, attrs)
        scale = 2.0**o.level
        kept = (sheet.upside_down() if o.turn else sheet).scaled(scale)
        noted = dict(front=True, decided=side.decided)
        sheets.save(f'{out}/{name}.tifxyz', kept, name, um / scale, noted)

        caption = f'{name}, {report["area_cm2"]:.1f} cm2, {um:g} um per pixel, {" + ".join(o.model)}'
        views = [('', page.ink, page.papyrus, turn)]
        if not side.decided:
            mirror = lambda a: turn(a)[:, ::-1]  # from the other side everything is seen mirrored
            views.append(('_other_side', page.ink_back, page.papyrus_back, mirror))
            caption += '. WRITTEN SIDE NOT DECIDED: compare with the other side'
        for suffix, ink, papyrus, view in views:
            ink, papyrus, seen = view(ink), view(papyrus), view(mask)
            low, high = figure.ink_window(ink, seen)
            values = np.where(seen, np.maximum(1, np.round(ink * 255)), 0).astype(np.uint8)
            per_cm = (1e4 / um, 1e4 / um)
            target = f'{out}/{name}{suffix}'
            tifffile.imwrite(
                f'{target}_ink.tif', values, compression='zlib', resolution=per_cm, resolutionunit='CENTIMETER'
            )
            figure.bar(figure.grey(ink, seen, low, high), um, caption + ('. The other side' if suffix else '')).save(
                f'{target}.png'
            )
            over = figure.overlay(papyrus, ink, seen)
            figure.bar(over, um, caption + '. Ink over the papyrus fibres').save(f'{target}_fibres.jpg', quality=90)
        ink, papyrus = turn(page.ink), turn(page.papyrus)
        seen = turn(mask)
        if o.rows:
            report['rows'] = rows.find_rows(ink, seen, um, report.get('row_angle', 0))
            rows.picture(ink, seen, um, report.get('row_angle', 0), report['rows']).save(f'{out}/{name}_rows.png')
        pair = [('papyrus', figure.grey(papyrus, seen)), ('ink', figure.grey(ink, seen, *figure.ink_window(ink, seen)))]
        figure.fit(figure.panel(pair, um, 2, 420), 900).save(f'{out}/thumb.jpg', quality=85)
        return list(seen.shape)

    # ------------------------------------------------------------ what a finished sheet depends on
    def run_key(self, path, side):
        """Changes when anything that can change the result changes: options, axis, scan, model or the sheet itself."""
        o = self.options
        names = 'model level mesh_level um overlap views depth flatten tile precision turn hold_out cells min_piece_cm2 block'
        used = {k: getattr(o, k) for k in names.split()}
        if o.turn:
            used['turn'] = 'on the grid'  # turned pages were one grid cell off before; the others stay as they are
        used.update(version=VERSION, volume=self.volume.path, front=side.front, decided=side.decided)
        for name in o.model:
            if os.path.isfile(name):
                used[name] = [os.path.getsize(name), os.path.getmtime(name)]
        digest = hashlib.sha1(json.dumps(used, sort_keys=True).encode())
        if os.path.isdir(path):
            for file in ('meta.json', 'x.tif', 'y.tif', 'z.tif'):
                if os.path.isfile(f'{path}/{file}'):
                    with open(f'{path}/{file}', 'rb') as f:
                        digest.update(hashlib.sha1(f.read()).digest())
        return digest.hexdigest()[:16]


# ---------------------------------------------------------------- what an earlier run found
def place(path):
    return str(path).rstrip('/') if '://' in str(path) else os.path.realpath(path)


def earlier_sides(where):
    """{sheet: Side} from a report.json, from the output folder of one sheet, or from that of a batch"""
    files = [where, f'{where}/report.json', *glob.glob(f'{glob.escape(where)}/*/report.json')]
    files = [f for f in files if os.path.isfile(f)]
    if not files:
        raise SystemExit(f'--face-from {where}: no report.json there')
    sides = {}
    for file in files:
        with open(file) as f:
            report = json.load(f)
        side = face.Side(report['face'] == 'front', report['face_decided'], dict(inherited=file))
        sides[place(report['source'])] = side
    return sides


# ---------------------------------------------------------------- many sheets
def find(folder):
    return sorted(d for d, _, files in os.walk(folder) if {'x.tif', 'y.tif', 'z.tif'} <= set(files))


def output_names(folder, paths):
    """One folder name per sheet. Where two sheets would share a name, a short code of the path tells them apart."""
    names = {}
    for path in paths:
        relative = os.path.relpath(path, folder)
        name = re.sub(r'[^\w.-]+', '_', relative.removesuffix('.tifxyz')).strip('.') or 'sheet'
        if name.lower() in {n.lower() for n in names.values()}:
            name += '-' + hashlib.sha1(relative.encode()).hexdigest()[:6]
        names[path] = name
    return names


def space_order(sheet):
    """Sort key: neighbours in space come one after another, so the chunks in memory are used again."""
    x, y, z = (int(v // 128) for v in np.median(sheet.points[sheet.valid], 0))
    interleaved = sum(((x >> i & 1) << 2 * i) | ((y >> i & 1) << 2 * i + 1) for i in range(12))
    return z // 4, interleaved, z


def note_failure(out, name, error):
    os.makedirs(f'{out}/{name}', exist_ok=True)
    with open(f'{out}/{name}/error.txt', 'w') as f:
        f.write(''.join(traceback.format_exception(error)))
    print(f'{name}: {type(error).__name__}: {error}', flush=True)


def batch(reader):
    o = reader.options
    paths = find(o.sheet)
    names = output_names(o.sheet, paths)
    failed, small, loaded = 0, 0, {}
    for path in paths:
        try:
            sheet = reader.load(path)
        except Exception as e:
            failed += 1
            note_failure(o.out, names[path], e)
            continue
        if sheet.area_cm2(o.um) < o.min_cm2:
            small += 1
        else:
            loaded[path] = sheet
    print(f'{len(paths)} sheets: {len(loaded)} to read, {small} under {o.min_cm2} cm2, {failed} unreadable', flush=True)
    if not loaded:
        return
    sides = decide_sides(reader, loaded)

    done, todo = [], []
    for path in sorted(loaded, key=lambda p: space_order(loaded[p])):
        try:
            with open(f'{o.out}/{names[path]}/report.json') as f:
                report = json.load(f)
        except (OSError, ValueError):
            report = {}
        complete = not o.layers or os.path.isdir(f'{o.out}/{names[path]}/layers.zarr')
        if complete and report.get('run') == reader.run_key(path, sides[path]):
            done.append(report)
        else:
            todo.append(path)
    print(f'{len(done)} already read, {len(todo)} to go', flush=True)

    start, area = time.time(), 0.0
    for i, path in enumerate(todo, 1):
        if o.hours and time.time() - start > o.hours * 3600:
            print('time is up; run the same command again to go on')
            break
        name = names[path]
        folder = f'{o.out}/{name}'
        try:
            if os.path.isfile(f'{folder}/report.json'):  # an old answer to another question
                os.remove(f'{folder}/report.json')
            report = reader.read(path, folder, name, sides[path], loaded.pop(path))
        except Exception as e:
            failed += 1
            note_failure(o.out, name, e)
            continue
        if os.path.isfile(f'{folder}/error.txt'):
            os.remove(f'{folder}/error.txt')
        done.append(report)
        area += report['area_cm2']
        seconds = time.time() - start
        left = seconds / i * (len(todo) - i) / 3600
        print(
            f'[{i}/{len(todo)}] {name}  {report["area_cm2"]:.2f} cm2  score {report["score"]:.3f}'
            f'  rows z {report.get("row_z", 0):.1f}  | {area / seconds * 3600:.0f} cm2/h, about {left:.1f} h left',
            flush=True,
        )
        if i % 10 == 0:
            write_ranking(o.out, done)
    write_ranking(o.out, done)
    print(
        f'{o.out}/ranking.html   {len(done)} read, {failed} failed (error.txt in their folders; run again to retry them)'
    )


def decide_sides(reader, loaded):
    """Side of every sheet, settled for groups of neighbouring sheets, with one line about each group."""
    o = reader.options
    if o.face != 'auto':
        return {path: reader.given_side() for path in loaded}
    known = {path: reader.known_side(path) for path in loaded}
    known = {path: side for path, side in known.items() if side}
    paths = list(loaded)
    sides = face.decide([loaded[p] for p in paths], reader.um, reader.volume, reader.axis)
    groups = {}
    for side in sides:
        groups.setdefault(side.evidence['group'], []).append(side)
    unsure = [g for g in groups.values() if not g[0].decided]
    for members in sorted(groups.values(), key=len, reverse=True)[:5]:
        cues = {k: abs(v) for k, v in members[0].evidence.items() if k in ('axis', 'seat', 'bend', 'circle')}
        turned = sum(not s.front for s in members)
        verdict = 'decided' if members[0].decided else 'NOT DECIDED, both sides are read'
        print(f'written side, group of {len(members)}: {verdict}; {turned} turned over; {cues}', flush=True)
    if unsure and any(len(g[0].evidence['clear']) > 1 for g in unsure):
        hint = ' Is it the umbilicus of this scan?' if reader.axis else ''
        print(f'warning: the cues for the written side contradict each other.{hint}', file=sys.stderr)
    if known:
        print(f'written side of {len(known)} sheets kept from an earlier run', flush=True)
    return {**dict(zip(paths, sides)), **known}


def write_ranking(out, reports):
    """ranking.csv and a page of thumbnails, best first."""
    reports = sorted(reports, key=lambda r: -r['score'])
    columns = 'sheet score area_cm2 area_not_read flooded contrast letters_cm2 row_z row_angle fibre_angle fibre_horizontal'.split()
    columns += ['face', 'face_decided', 'cpu_s_cm2']
    with open(f'{out}/ranking.csv.part', 'w') as f:
        f.write(','.join(columns) + '\n')
        for r in reports:
            f.write(','.join(str(r.get(c, '')) for c in columns) + '\n')
    os.replace(f'{out}/ranking.csv.part', f'{out}/ranking.csv')

    style = (
        'body{background:#121212;color:#ddd;font:14px sans-serif}img{width:100%}a{color:#9cf}b{color:#fa6}'
        'div{display:inline-block;margin:8px;vertical-align:top;max-width:460px}'
    )
    with open(f'{out}/ranking.html.part', 'w') as f:
        f.write(
            f'<!doctype html><meta charset=utf-8><title>Sheets by likeness to writing</title><style>{style}</style>'
        )
        for i, r in enumerate(reports[:400], 1):
            n = html.escape(r['sheet'])
            f.write(f'<div><a href="{n}/{n}.png"><img loading=lazy src="{n}/thumb.jpg"></a><br>{i}. {n}<br>')
            f.write(f'score {r["score"]:.3f}, {r["area_cm2"]:.2f} cm2, rows z {r.get("row_z", 0):.1f}, ')
            f.write(f'letters/cm2 {r.get("letters_cm2", 0):.2f}')
            if r.get('flooded', 0) > 0.1:
                f.write(f', flooded {r["flooded"]:.0%}')
            if not r['face_decided']:
                f.write(f'<br><b>written side not decided</b>: <a href="{n}/{n}_other_side.png">the other side</a>')
            f.write('</div>')
    os.replace(f'{out}/ranking.html.part', f'{out}/ranking.html')


# ---------------------------------------------------------------- command line
def parse(arguments=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    add = p.add_argument
    add('command', choices=['read', 'batch'])
    add('sheet', help='a tifxyz folder; for batch, a folder of them')
    add('volume', help='OME-Zarr of the scan')
    add('-o', '--out', required=True)

    add = p.add_argument_group('where things are').add_argument
    add(
        '--level',
        type=int,
        default=0,
        help='pyramid level to read; a voxel should be 7.9 to 9.6 um (2 for a 2.4 um scan)',
    )
    add('--mesh-level', type=int, default=0, help='level the sheet coordinates are written in, when it is not 0')
    add('--um', type=float, help='voxel size of the level that is read (default: from the name of the volume)')
    add('--cells', nargs=2, metavar=('R0:R1', 'C0:C1'), help='only these rows and columns of the tifxyz grid')
    add('--depth', type=float, default=0.0, help='voxels to move the surface along its normal')
    add(
        '--hold-out',
        nargs='*',
        default=[],
        metavar='Z0:Z1',
        help='z ranges (level 0) that are blanked as they are read',
    )

    add = p.add_argument_group('which side is written').add_argument
    add(
        '--face',
        choices=['auto', 'front', 'back', 'both'],
        default='auto',
        help='auto: see "Which side?" in the README',
    )
    add(
        '--face-from',
        metavar='REPORT',
        help='auto: keep the side an earlier run decided: a report.json, or the output folder of a sheet or of a batch',
    )
    add('--umbilicus', help='scroll axis: a published umbilicus.json, or index.json of ../sheets')
    add('--umbilicus-um', type=float, help='voxel size the umbilicus is written in, when the file does not say')
    add('--turn', action='store_true', help='turn the page by 180 degrees')

    add = p.add_argument_group('reading').add_argument
    known = ', '.join(MODELS)
    add('--model', nargs='+', default=['argus-v3'], help=f'one or more, averaged: {known} or a .pth file')
    add('--weights', default=os.path.expanduser('~/.cache/scroll-ink'), help='folder of the models')
    add('--tile', type=int, help='tile size in pixels (default: the one the model was trained on)')
    add('--overlap', type=float, default=0.25, help='share of a tile that the next one covers again')
    add(
        '--views',
        type=int,
        choices=[1, 2, 4, 8],
        default=1,
        help='average this many flips and quarter turns of each tile',
    )
    add('--flatten', choices=['auto', 'always', 'never'], default='auto')
    add('--min-piece-cm2', type=float, default=0.05, help='loose pieces of a sheet under this area are left out')

    add = p.add_argument_group('output').add_argument
    add(
        '--layers',
        action=argparse.BooleanOptionalAction,
        help='keep the flattened layers (default: read yes, batch no)',
    )
    add('--controls', action='store_true', help='read: also run the model where the letters of this page cannot be')
    add(
        '--window',
        nargs=4,
        type=int,
        metavar=('Y0', 'Y1', 'X0', 'X1'),
        help='controls: look here, in pixels of NAME_ink.tif (default: where most pieces of letter size are)',
    )
    add('--rows', action='store_true', help='also measure the rows: baselines, height of the letters, distance')
    add('--min-cm2', type=float, default=0.3, help='batch: skip sheets under this area')
    add('--hours', type=float, help='batch: stop after this long')

    add = p.add_argument_group('machine').add_argument
    add('--threads', type=int, default=os.cpu_count())
    add('--precision', choices=['f32', 'bf16'], help='default: bf16 where the processor has it')
    add('--block', type=int, default=2048, help='pixels of a page held at once')
    add('--cache-mb', type=int, default=800, help='memory for chunks of the scan')

    o = p.parse_args(arguments)
    o.controls = o.controls or bool(o.window)
    if o.layers is None:
        o.layers = o.command == 'read'
    o.um = o.um or voxel_um(o.volume, o.level)
    if not o.um:
        p.error('--um is needed: the voxel size is not in the volume name')
    if not 7 <= o.um <= 10.5:
        print(
            f'warning: {o.um:g} um per voxel; the models were trained on 7.9 to 9.6 um. Try another --level',
            file=sys.stderr,
        )
    return o


def main(arguments=None):
    options = parse(arguments)
    reader = Reader(options)
    if options.command == 'batch':
        return batch(reader)
    name = os.path.basename(options.sheet.rstrip('/')).removesuffix('.tifxyz')
    report = reader.read(options.sheet, options.out, name)
    print(json.dumps(report, indent=1))
    print(f'{options.out}/{name}.png')
    if not report['face_decided']:
        print(f'written side not decided: compare with {options.out}/{name}_other_side.png')


if __name__ == '__main__':
    main()
