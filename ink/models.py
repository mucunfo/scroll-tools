"""The open models this tool knows, and how an ink map is put together from tiles."""

import collections
import hashlib
import os
import tempfile

import numpy as np

HUB = 'https://huggingface.co'
HALF = 8  # layers on each side of the surface that the networks look at

Model = collections.namedtuple('Model', 'file sha256 tile overlap licence trained_on')
WITH_0009B = '0009B 0139 0172 0343P 0500P2 0814 1667 Paris4'

# sha256: from the model cards; for reader-v3 and ink-9um, of the file served on 2026-12-23.
# tile and overlap: what the authors trained last on and recommend (argus-v3 names no overlap).
# trained_on: scrolls in the training set, as stated by the authors.
MODELS = {
    'argus-v3': Model(
        'ruiconte/argus-v3/resolve/main/argus-v3.pth',
        '2d887d2bffaadcefae1507bea269e04e1e79c47a6320cce6071d701b4089bbe3', 256, 0.5, 'MIT', WITH_0009B,
    ),
    'rectina-m6': Model(
        'evilaliv3/rectina/resolve/main/m6/ckpt_020000.pth',
        '586d06892d9967f86d78ca45d57f648c519e1f26cc1139633032d21ff03839b7', 384, 0.5, 'MIT', WITH_0009B,
    ),
    'reader-v3': Model(
        'domenicor046/reader-v3/resolve/main/reader-v3.pth',
        'ea405417450abd8ace1b8ff79ebce3adb646c5e48ab95da46844d77efe984d8a', 384, 0.5, 'MIT', WITH_0009B,
    ),
    'reader-v4': Model(
        'domenicor046/reader-v4/resolve/main/reader-v4.pth',
        'd3bf96b910916d0a9653aaaf11d6033cbc17b3db32c0130a56084917fab8fecb', 384, 0.5, 'MIT', WITH_0009B,
    ),
    'ink-9um': Model(
        'scrollprize/ink_9um/resolve/main/hybrid_3d2d-seed42/step-075000.pth',
        'e635558ae6a1a807a7e5ec1e83adfd45bc3c0ac53883ea43f1d4e085d62a9cab', 128, 0.5, 'MIT', '0139 0814 1667 Paris4',
    ),
}  # fmt: skip


def model_file(name, folder):
    """Path of a checkpoint; downloads a known model the first time and checks it."""
    if os.path.isfile(name):
        return name
    if name not in MODELS:
        raise SystemExit(f'unknown model {name}: give a .pth file or one of {", ".join(MODELS)}')
    model = MODELS[name]
    path = os.path.join(folder, name + '.pth')
    if os.path.isfile(path):
        return path

    import urllib.request

    os.makedirs(folder, exist_ok=True)
    print(f'downloading {name} ({model.licence}) from {HUB}/{model.file.split("/resolve/")[0]}', flush=True)
    request = urllib.request.Request(f'{HUB}/{model.file}', headers={'User-Agent': 'scroll-tools'})
    digest = hashlib.sha256()
    number, part = tempfile.mkstemp('.part', name, folder)  # two runs may start together on a new machine
    with urllib.request.urlopen(request, timeout=120) as reply, open(number, 'wb') as f:
        while block := reply.read(1 << 20):
            f.write(block)
            digest.update(block)
    if digest.hexdigest() != model.sha256:
        os.remove(part)
        raise SystemExit(f'{name}: checksum does not match, download again')
    os.replace(part, path)
    return path


def tile_starts(length, tile, step):
    return [0] if length <= tile else sorted({*range(0, length - tile, step), length - tile})


def views(slab, count):
    """The slab in `count` of its 8 flips and quarter turns, each with the way back."""
    for i in range(count):
        turns, mirrored = i % 4, i >= 4
        seen = slab[:, :, ::-1] if mirrored else slab
        yield (
            np.rot90(seen, turns, (1, 2)),
            lambda p, t=turns, m=mirrored: np.rot90(p, -t)[:, ::-1] if m else np.rot90(p, -t),
        )


def read_ink(nets, stack, mask, centre, overlap=0.25, back=False, need=None, view_count=1, min_cover=0.02):
    """Ink probability [H, W]: mean of one or more networks over overlapping tiles with a Hann window.

    stack [layers, H, W] uint8; `centre` is the layer of the surface. back: read from the other side of the sheet.
    need: optional pixel map; tiles without any of it are skipped. view_count: 1, or up to 8 flips and turns averaged.
    """
    slab = stack[centre - HALF : centre + HALF + 1]
    if centre < HALF or len(slab) != 2 * HALF + 1:
        raise ValueError('the stack is too thin for this depth')
    if back:
        slab = slab[::-1]
    height, width = mask.shape
    total = np.zeros((height, width), np.float32)
    weight = np.zeros((height, width), np.float32)
    for net in nets:
        tile = net.tile
        step = max(1, round(tile * (1 - overlap)))
        window = np.hanning(tile).astype(np.float32)
        window = np.maximum(np.outer(window, window), 1e-3)
        for y in tile_starts(height, tile, step):
            for x in tile_starts(width, tile, step):
                part = slice(y, y + tile), slice(x, x + tile)
                inside = mask[part]
                if inside.mean() < min_cover or (need is not None and not need[part].any()):
                    continue
                h, w = inside.shape
                cut = slab[(slice(None),) + part]
                if (h, w) != (tile, tile):
                    cut = np.pad(cut, ((0, 0), (0, tile - h), (0, tile - w)))
                maps = [undo(net(np.ascontiguousarray(seen))) for seen, undo in views(cut, view_count)]
                total[part] += (np.mean(maps, 0) * window)[:h, :w]
                weight[part] += window[:h, :w]
    return np.where(mask & (weight > 0), total / np.maximum(weight, 1e-9), 0).astype(np.float32)
