"""How well does the ink map agree with published labels?

  python eval/accuracy.py                                  the main table: ink.py with its defaults
  python eval/accuracy.py --controls                       the same windows where their letters cannot be
  python eval/accuracy.py --models argus-v3 reader-v3 ...  every model at the tile and overlap of its authors
  python eval/accuracy.py --role tune ...                  the windows the settings were chosen on

Every window of windows.json is read once with `ink.py read`; its flattened layers are kept in --out and used again.
"""

import argparse
import functools
import json
import os
import resource
import subprocess
import sys
import time

import numpy as np

import labels
from labels import HERE

import controls
import sheet as sheets
from models import HALF, MODELS, model_file, read_ink
from net import Net, normalise
from vol import Volume

TOOL = f'{HERE}/../ink.py'


def read_window(window, o):
    """`ink.py read` on one window. -> folder, name of the page"""
    folder = f'{o.out}/{window["name"]}'
    name = os.path.basename(window['mesh'].rstrip('/')).removesuffix('.tifxyz')
    if not os.path.isfile(f'{folder}/report.json'):
        command = [sys.executable, TOOL, 'read', window['mesh'], window['volume'], '-o', folder, '--face', 'front']
        command += ['--level', str(window['level']), '--cells', *window['cells'], '--threads', str(o.threads)]
        if 'hold_out' in window:
            command += ['--hold-out', *window['hold_out']]
        subprocess.run(command, check=True, stdout=subprocess.DEVNULL)
    return folder, name


def labelled_pixels(window, page, seen, folder):
    """Rows, columns and label of the page pixels that carry a label, and their area in voxels."""
    kept = f'{folder}/labelled.npz'
    if os.path.isfile(kept):
        d = np.load(kept)
        return d['row'], d['col'], d['ink'], float(d['area'])
    points, ink, spacing = labels.labelled_points(window)
    row, col, found = labels.match(points, page, seen)
    d = dict(row=row[found], col=col[found], ink=ink[found], area=found.sum() * spacing**2)
    np.savez_compressed(kept, **d)
    return d['row'], d['col'], d['ink'], float(d['area'])


class OnnxNet:
    """An exported network in ONNX Runtime, such as the INT8 files of vesuvius-lite; same input as net.Net."""

    def __init__(self, path, tile, threads):
        import onnxruntime

        options = onnxruntime.SessionOptions()
        options.intra_op_num_threads = threads
        self.session = onnxruntime.InferenceSession(path, options, providers=['CPUExecutionProvider'])
        self.input = self.session.get_inputs()[0].name
        self.tile = tile

    def __call__(self, slab):
        logit = self.session.run(None, {self.input: normalise(slab)[None, None]})[0]
        return 1 / (1 + np.exp(-logit.reshape(self.tile, self.tile)))


class Timed:
    """A network that notes how many tiles it read and the processor seconds this took."""

    def __init__(self, net):
        self.net, self.tile = net, net.tile
        self.tiles, self.seconds = 0, 0.0

    def __call__(self, slab):
        start = time.process_time()
        ink = self.net(slab)
        self.seconds += time.process_time() - start
        self.tiles += 1
        return ink


def with_models(models, layers, seen, o, need=None, cost=None):
    """{model: ink map} from the flattened layers, each model with its own tile and overlap unless told otherwise.

    need: pixels that matter; tiles without any are skipped. cost: a dict that receives seconds per tile.
    """
    for name in models:
        known = MODELS.get(name.rsplit('/', 1)[-1].removesuffix('-int8.onnx'))
        tile = o.tile or known.tile
        overlap = known.overlap if o.overlap is None else o.overlap
        if name.endswith('.onnx'):
            net = OnnxNet(name, tile, o.threads)
        else:
            net = Net(model_file(name, o.weights), tile, o.threads, o.precision)
        net(layers[:17, :tile, :tile])  # the first call prepares the network
        net = Timed(net)
        ink = read_ink([net], layers, seen, layers.shape[0] // 2, overlap, need=need, view_count=o.views)
        if cost is not None:
            cost.update(tile=tile, overlap=overlap, tiles=net.tiles, cpu_s_tile=round(net.seconds / net.tiles, 3))
        yield name, ink


def where_letters_cannot_be(window, page, layers, seen, report, o, need, folder):
    """{control: ink map} on the grid of the page. The maps are kept in the folder, also for figures.py."""
    net = Net(model_file('argus-v3', o.weights), MODELS['argus-v3'].tile, o.threads)
    um, level, middle = report['um'], window['level'], layers.shape[0] // 2
    hold = [tuple(float(z) / 2**level for z in text.split(':')) for text in window.get('hold_out', [])]
    step = min(round(75 / um), middle - HALF)  # the kept layers reach 8 voxels further than the network looks
    read = lambda stack, mask, centre, back=False: read_ink([net], stack, mask, centre, 0.25, back, need)

    @functools.cache
    def windings():
        volume = Volume(window['volume'], level, hold=hold)
        return volume, controls.look_across(page, volume, um)

    def neighbour(side):
        volume, seen = windings()
        offset, _ = controls.next_winding(page, volume, um, side, seen=seen)
        return read(*sheets.render(page, volume, HALF, offset), HALF)

    def between(side):
        volume, seen = windings()
        offset = np.full(page.valid.shape, side * controls.half_winding(seen[-1]), np.float32)
        return read(*sheets.render(page, volume, HALF, offset), HALF)

    makers = {
        'wrong side': lambda: read(layers, seen, middle, True),
        '75 um further in': lambda: read(layers, seen, middle + step),
        '75 um further out': lambda: read(layers, seen, middle - step),
        'shuffled papyrus': lambda: read(*controls.shuffle(layers, seen, um), middle),
        'half a winding in': lambda: between(1),
        'half a winding out': lambda: between(-1),
        'next winding in': lambda: neighbour(1),
        'next winding out': lambda: neighbour(-1),
    }
    for title, make in makers.items():
        kept = f'{folder}/control {title}.npz'
        if not os.path.isfile(kept):
            np.savez_compressed(kept, ink=np.round(make() * 254).astype(np.uint8))
        yield title, np.load(kept)['ink'] / 254


def peak():
    """Largest memory of this process so far, in GB."""
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**20


def score(name, ink, pixels):
    row, col, label, _ = pixels
    value = np.round(ink[row, col] * 254).astype(int)
    area, precision = labels.auc(value, label)
    return dict(map=name, auc=round(area, 4), ap=round(precision, 4), over_half=round(float((value > 127).mean()), 4))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--out', default='out/accuracy')
    p.add_argument('--windows', nargs='*', default=[])
    p.add_argument('--role', choices=['test', 'tune'])
    p.add_argument('--controls', action='store_true')
    p.add_argument('--models', nargs='*', default=[], help='names, .pth or .onnx files')
    p.add_argument('--tile', type=int)
    p.add_argument('--overlap', type=float)
    p.add_argument('--views', type=int, default=1)
    p.add_argument('--precision', choices=['f32', 'bf16'])
    p.add_argument('--weights', default=os.path.expanduser('~/.cache/scroll-ink'))
    p.add_argument('--threads', type=int, default=os.cpu_count())
    o = p.parse_args()

    for window in labels.windows(o.windows, o.role):
        folder, name = read_window(window, o)
        with open(f'{folder}/report.json') as f:
            report = json.load(f)
        page, ink, seen = labels.load_page(folder, name, window['level'])
        pixels = labelled_pixels(window, page, seen, folder)
        about = dict(window=window['name'], role=window['role'], trained=window['trained'])
        about['labelled_cm2'] = round(pixels[3] * (report['um'] * 1e-4) ** 2, 2)
        about['ink_share'] = round(float(pixels[2].mean()), 3)
        maps, cost = [('ink.py', ink)], dict(tool_cpu_s_cm2=report['cpu_s_cm2'])
        if o.models or o.controls:
            stack = Volume(f'{folder}/layers.zarr')
            layers = stack.box((0, 0, 0), stack.shape)
            need = np.zeros(seen.shape, bool)
            need[pixels[0], pixels[1]] = True
            if o.models:
                maps = with_models(o.models, layers, seen, o, need, cost)
            else:
                maps = where_letters_cannot_be(window, page, layers, seen, report, o, need, folder)
        for title, ink in maps:
            line = dict(about, **score(title, ink, pixels), views=o.views, precision=o.precision, **cost)
            line.update(area_cm2=report['area_cm2'], peak_gb=round(peak(), 2))
            print(json.dumps(line), flush=True)
            with open(f'{o.out}/results.jsonl', 'a') as f:
                f.write(json.dumps(line) + '\n')


if __name__ == '__main__':
    main()
