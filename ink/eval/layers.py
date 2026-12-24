"""Do the flattened layers agree with the published surface volume of the same mesh? Run accuracy.py on 0841-w00 first.

python eval/layers.py

With 28 published layers the surface lies between two of them, so our layers are averaged in pairs before the comparison.
"""

import sys

import numpy as np

from labels import windows
from vol import Volume

PUBLISHED = 'surface-volumes/9.366um-1.2m-113keV-volume-20250821151531.zarr'
SIZE = 512


def main(folder='out/accuracy'):
    window = windows(['0841-w00'])[0]
    ours = Volume(f'{folder}/0841-w00/layers.zarr')
    theirs = Volume(f'{window["mesh"].split("/mesh/")[0]}/{PUBLISHED}')
    row, col = (int(text.split(':')[0]) * 20 for text in window['cells'])
    count = theirs.shape[0]
    found = []
    for y, x in ((600, 600), (600, 2600), (1800, 1600), (2200, 3000)):
        a = ours.box((0, y, x), (33, y + SIZE, x + SIZE)).astype(np.float32)
        b = theirs.box((0, row + y, col + x), (count, row + y + SIZE, col + x + SIZE)).astype(np.float32)
        a = (a[1:] + a[:-1]) / 2  # layer k of a now lies at k + 0.5
        table = np.corrcoef(a[:, ::4, ::4].reshape(len(a), -1), b[:, ::4, ::4].reshape(count, -1))[: len(a), len(a) :]
        same = np.mean([table[i + 2, i] for i in range(count)])  # our surface is layer 16, theirs 13.5
        reversed_order = np.mean([table[len(a) - 3 - i, i] for i in range(count)])
        found.append(same)
        print(f'window at {y}, {x}: r {same:.3f} over {count} layers; {reversed_order:.3f} with the order reversed')
    print(f'mean r {np.mean(found):.3f}')


if __name__ == '__main__':
    main(*sys.argv[1:])
