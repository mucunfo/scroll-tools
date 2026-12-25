"""Check on the real data that the compressed zarr v3 copy of a volume gives the same voxels as the zarr v2 original.

    python volumes/same.py [PHerc1447 ...]        12 boxes of 128 voxels per scroll, drawn at random, through every reader
"""

import importlib.util
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
BUCKET = 'https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/'
READERS = {
    'ink': ('ink/vol.py', lambda m, path: m.Volume(path).box),
    'snap': ('sheets/snap/vcio.py', lambda m, path: m.Level(path).read),
    'restack': ('restack/restacklib/io.py', lambda m, path: m.Zarr(path).read),
    'sheets': ('sheets/volume.py', lambda m, path: bits(m.Prediction(path, thr=110))),
}


def bits(prediction):
    def read(lo, hi):
        block = prediction.block(lo, (2, 2, 2))
        return np.zeros((128, 128, 128), np.uint8) if block is None else np.unpackbits(block, axis=2, bitorder='little')

    return read


def main():
    with open(f'{HERE}/scrolls.json') as f:
        scrolls = json.load(f)
    for scroll in sys.argv[1:] or scrolls:
        name = f'{BUCKET}{scroll}/volumes/{scrolls[scroll]["old"]}'
        rng = np.random.default_rng(0)
        for tool, (file, make) in READERS.items():
            spec = importlib.util.spec_from_file_location(f'{tool}_reader', os.path.join(HERE, '..', file))
            module = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(module)
            old, new = make(module, f'{name}.zarr'), make(module, f'{name}-fast-q1-c64-v0.3.2.vcd3d.zarr')
            different = full = 0
            for _ in range(3):
                lo = [int(rng.integers(a, b)) // 8 * 8 for a, b in ((3000, 11000), (3000, 4500), (3000, 4500))]
                hi = [v + 128 for v in lo]
                a, b = old(lo, hi), new(lo, hi)
                different += int((a != b).sum())
                full += int((a > 0).sum())
            print(f'{scroll} {tool}: {different} voxels differ of {3 * 128**3} ({full} not empty)', flush=True)


if __name__ == '__main__':
    main()
