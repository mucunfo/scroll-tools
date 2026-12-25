"""The change of coordinates between the old and the new volume of a scroll. Points are z, y, x in voxels of level 0."""

import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
TERMS = '1', 'w', 'v', 'u', 'v v', 'v u', 'u u'


class Transform:
    """new -> old is written down; old -> new is its inverse, found by repetition to a ten-thousandth of a voxel.

    old - new = move . (1, w, v, u, v v, v u, u u)  with  w = z / 1000,  v = (y - axis y) / 1000,  u = (x - axis x) / 1000

    for each of z, y, x: a shift, a stretch, a small tilt and a shallow bowl. Where the scroll was
    scanned in pieces there may be seams: every piece has its own `move`, and over `seam_width` voxels around each of the
    heights `seams` one passes into the next.
    `rings` is what is the same all around the axis: at every distance `r` from it, a shift along `z` and one `outward`
    (scans that were put side by side meet at certain distances).  `helix`, where there is one, is a wave in z that goes around the axis once per turn of the helical scan.
    """

    def __init__(self, about):
        self.about = about
        self.axis = np.array(about['axis_yx'], float)
        self.moves = [np.array(m, float) for m in about['moves']]
        self.seams, self.width, self.helix = about['seams'], about['seam_width'], about['helix']
        self.rings = about['rings']

    @classmethod
    def load(cls, name):
        """name: a scroll of this folder (PHerc1447) or a JSON file."""
        folder = os.path.join(HERE, 'transforms')
        path = name if os.path.isfile(name) else os.path.join(folder, f'{name}.json')
        if not os.path.isfile(path):
            have = sorted(f[:-5] for f in os.listdir(folder) if f.endswith('.json'))
            raise SystemExit(f'no transform for {name}; there are: {", ".join(have)}')
        with open(path) as f:
            return cls(json.load(f))

    def shift(self, p):
        """old - new at points of the new volume."""
        T = terms(p, self.axis)
        out = T @ self.moves[0].T
        for k, z in enumerate(self.seams):
            out = out + above(p[..., 0], z, self.width)[..., None] * (T @ (self.moves[k + 1] - self.moves[k]).T)
        y, x = p[..., 1] - self.axis[0], p[..., 2] - self.axis[1]
        r = np.hypot(y, x)
        outward = np.interp(r, self.rings['r'], self.rings['outward']) / np.maximum(r, 1e-6)
        out[..., 0] += np.interp(r, self.rings['r'], self.rings['z'])
        out[..., 1] += outward * y
        out[..., 2] += outward * x
        if self.helix:
            c, s = waves(p, self.axis, self.helix['period'], self.helix['core'])
            out[..., 0] += self.helix['cos'] * c + self.helix['sin'] * s
        return out

    def to_old(self, p):
        p = np.asarray(p, float)
        return p + self.shift(p)

    def to_new(self, q):
        q = np.asarray(q, float)
        p = q - self.shift(q)
        for _ in range(30):
            step = q - p - self.shift(p)
            p = p + step
            if not step.size or np.nanmax(np.abs(step)) < 1e-5:
                break
        return p


def terms(p, axis):
    w, v, u = p[..., 0] / 1000, (p[..., 1] - axis[0]) / 1000, (p[..., 2] - axis[1]) / 1000
    return np.stack([np.ones_like(w), w, v, u, v * v, v * u, u * u], -1)


def above(z, seam, width):
    """0 below the seam, 1 above it, a straight ramp between."""
    return np.clip((z - seam) / width + 0.5, 0, 1)


def waves(p, axis, period, core):
    """Cosine and sine of the angle around the axis less the angle of the scan at that height; both fade out on the axis."""
    y, x = p[..., 1] - axis[0], p[..., 2] - axis[1]
    near, phase = np.minimum(np.hypot(y, x) / core, 1), np.arctan2(y, x) - 2 * np.pi * p[..., 0] / period
    return near * np.cos(phase), near * np.sin(phase)
