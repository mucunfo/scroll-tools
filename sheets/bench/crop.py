"""The input every method gets: the m7 surface prediction of one block as a local OME-Zarr (values 0 / 255, block voxels).

usage: crop.py BLOCK...      writes WORK/input/BLOCK/pred.zarr
"""
import sys
from common import *


def crop(b, C=128):
    import numcodecs
    cod = numcodecs.Blosc('zstd', 3, numcodecs.Blosc.SHUFFLE); d = f'{WORK}/input/{b["id"]}/pred.zarr'; n = b['n']; o = b['o']; V = prediction(b['scroll']); um = SCROLLS[b['scroll']]['um']; on = 0
    if os.path.isfile(d + '/done'): return d
    os.makedirs(d + '/0', exist_ok=True)
    json.dump({'zarr_format': 2, 'shape': [n] * 3, 'chunks': [C] * 3, 'dtype': '|u1', 'compressor': cod.get_config(), 'fill_value': 0, 'order': 'C', 'filters': None, 'dimension_separator': '/'}, open(d + '/0/.zarray', 'w'))
    json.dump({'zarr_format': 2}, open(d + '/.zgroup', 'w'))
    json.dump({'multiscales': [{'version': '0.4', 'axes': [{'name': k, 'type': 'space', 'unit': 'micrometer'} for k in 'zyx'], 'datasets': [{'path': '0', 'coordinateTransformations': [{'type': 'scale', 'scale': [um] * 3}]}]}]}, open(d + '/.zattrs', 'w'))
    json.dump({'type': 'vol', 'uuid': f'{b["id"]}-m7', 'name': f'{b["id"]}-m7', 'width': n, 'height': n, 'slices': n, 'voxelsize': um, 'format': 'zarr', 'min': 0, 'max': 255}, open(d + '/meta.json', 'w'))
    for z in range(0, n, C):
        a = (V.read((o[0] + z, o[0] + z + C), (o[1], o[1] + n), (o[2], o[2] + n)) > 0).astype(np.uint8) * 255; on += int((a > 0).sum())
        for y in range(0, n, C):
            os.makedirs(f'{d}/0/{z // C}/{y // C}', exist_ok=True)
            for x in range(0, n, C):
                c = a[:, y:y + C, x:x + C]
                if c.any(): open(f'{d}/0/{z // C}/{y // C}/{x // C}', 'wb').write(cod.encode(np.ascontiguousarray(c)))
    open(d + '/done', 'w').write(str(on / n ** 3)); return d


def load(name, n):
    """the same crop as a dense 0/1 array"""
    import numcodecs
    d = f'{WORK}/input/{name}/pred.zarr/0'; a = np.zeros((n,) * 3, np.uint8); cod = numcodecs.Blosc()
    for z in range(n // 128):
        for y in range(n // 128):
            for x in range(n // 128):
                f = f'{d}/{z}/{y}/{x}'
                if os.path.isfile(f): a[z * 128:z * 128 + 128, y * 128:y * 128 + 128, x * 128:x * 128 + 128] = np.frombuffer(cod.decode(open(f, 'rb').read()), np.uint8).reshape(128, 128, 128) > 0
    return a


if __name__ == '__main__':
    for k in sys.argv[1:]: t = time.time(); d = crop(block(k)); print(k, d, 'surface share', open(d + '/done').read()[:6], f'{time.time() - t:.0f}s', flush=True)
