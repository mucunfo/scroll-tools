"""The maps of a page while it is read. They are kept on disk, so a run that was stopped goes on inside a big page."""

import json
import os
import shutil

import numpy as np


class Page:
    """ink, papyrus, mask, and with `both` also ink_back and papyrus_back: [height, width]. layers: the flattened stack or None.

    The files live in FOLDER/part until `close`. `key` says what the page depends on: with another key it starts anew.
    """

    def __init__(self, folder, key, height, width, half, both, keep_layers):
        self.folder = f'{folder}/part'
        self.half = half
        self.ink_back = self.papyrus_back = self.layers = None
        shape = height, width
        maps = dict(ink=(np.float32, shape), papyrus=(np.float32, shape), mask=(bool, shape))
        if both:
            maps.update(ink_back=(np.float32, shape), papyrus_back=(np.float32, shape))
        if keep_layers:
            maps.update(layers=(np.uint8, (2 * half + 1, height, width)))

        key = f'{key} {height} {width} {half} {sorted(maps)}'
        self.state = dict(key=key, done=[], total=[0.0] * (2 * half + 1), cpu=0.0, render_cpu=0.0)
        kept = self._kept_state()
        going_on = kept.get('key') == key
        if going_on:
            self.state = kept
        else:
            shutil.rmtree(self.folder, ignore_errors=True)
            os.makedirs(self.folder)
        self.cpu_before = self.state['cpu']  # processor seconds of earlier runs
        self.maps = {
            name: np.memmap(f'{self.folder}/{name}', kind, 'r+' if going_on else 'w+', shape=size)
            for name, (kind, size) in maps.items()
        }
        for name, values in self.maps.items():
            setattr(self, name, values)

    def _kept_state(self):
        try:
            with open(f'{self.folder}/state.json') as f:
                return json.load(f)
        except (OSError, ValueError):
            return {}

    def has(self, block):
        return list(block) in self.state['done']

    def finish_block(self, block, total, cpu, render_cpu):
        """The block is safe on disk before it counts as done."""
        for values in self.maps.values():
            values.flush()
        state = self.state
        state['total'] = [a + float(b) for a, b in zip(state['total'], total)]
        state['cpu'] += cpu
        state['render_cpu'] += render_cpu
        state['done'].append(list(block))
        with open(f'{self.folder}/state.part', 'w') as f:
            json.dump(state, f)
        os.replace(f'{self.folder}/state.part', f'{self.folder}/state.json')

    def layer_means(self):
        pixels = max(int(self.mask.sum()), 1)
        return [round(v / pixels, 1) for v in self.state['total']]

    def close(self):
        for name in self.maps:
            setattr(self, name, None)
        self.maps = {}
        shutil.rmtree(self.folder, ignore_errors=True)
