"""Look at places where a sheet and the published meshes disagree (strip.py writes them as `slip`).

usage: places.py SCROLL FOLDER OUT.jpg SHEET[@Z,Y,X] ... [--strip WORK/results/strips/NAME.json] [--size 260] [--note TEXT ...]

One row per place, three pictures of the same slice of the tomography: alone; with the published meshes, each in its own colour and with its wrap number; with the sheet in
red and the other sheets in blue. Without @Z,Y,X the place comes from --strip.
"""
import argparse
from common import *
from figures import bar, font, grey, segments
from reference import meshes
from PIL import Image, ImageDraw

PAL = [(255, 214, 0), (64, 196, 255), (255, 120, 215), (0, 230, 150), (255, 145, 40), (178, 118, 255), (150, 235, 60), (255, 82, 82)]


def draw(I, up, sets, size):
    """sets: [(segments (y0, x0, y1, x1), colour, label)]"""
    im = Image.fromarray(np.stack([I] * 3, -1)).resize((size * up,) * 2, 3); d = ImageDraw.Draw(im)
    for s, c, label in sets:
        for y0, x0, y1, x1 in s: d.line([((x0 + .5) * up, (y0 + .5) * up), ((x1 + .5) * up, (y1 + .5) * up)], fill=c, width=3)
    seen = []
    for s, c, label in sets:                                         # the label sits on the line, where no other label is
        if not label or not len(s): continue
        m = s[:, :2] * up; m = m[((m > 20) & (m < size * up - 60)).all(1)]; far = [min([np.hypot(*(p - q)) for q in seen] or [1e9]) for p in m[::7]]
        if len(far) and max(far) > 26: p = m[::7][int(np.argmax(far))]; seen.append(p); d.text((p[1], p[0]), label, fill=c, font=font(22), stroke_width=3, stroke_fill=(0, 0, 0), anchor='mm')
    return im


def main(a):
    um = SCROLLS[a.scroll]['um']; J = {r['name']: r for r in json.load(open(a.strip))['sheets']} if a.strip else {}; f = f'{a.folder}/../index.json'; k = json.load(open(f)).get('per_prediction_voxel', 1) if os.path.isfile(f) else 1; V = ct(a.scroll); M = meshes(a.scroll); n = a.size; up = max(1, round(780 / n)); rows = []; S = {}
    def load(d): P, ok = read_tifxyz(f'{a.folder}/{d}'); return (P + .5) / k - .5, ok
    for i, w in enumerate(a.sheet):
        name, at = (w.split('@') + [None])[:2]; z, y, x = map(int, at.split(',')) if at else map(int, J[name][a.at]['at']); o = (y - n // 2, x - n // 2); I = grey(V.read((z, z + 1), (o[0], o[0] + n), (o[1], o[1] + n))[0].astype(float), top=235); lo, hi = np.array([z - 30, *o]), np.array([z + 30, o[0] + n, o[1] + n]); R = []; Q = []
        def near(P, ok):
            m = ok & ((P > lo - 30) & (P < hi + 30)).all(-1)
            if not m.any(): return np.zeros((0, 4))
            r, c = np.flatnonzero(m.any(1)), np.flatnonzero(m.any(0)); q = (slice(max(0, r[0] - 1), r[-1] + 2), slice(max(0, c[0] - 1), c[-1] + 2)); return segments(P[q], ok[q] & (P[q] > 0).all(-1), z) - [o[0], o[1], o[0], o[1]]
        for j, (m, wrap, P, ok) in enumerate(M):
            s = near(P, ok)
            if len(s): R.append((s, PAL[(wrap if wrap is not None else j) % len(PAL)], f'w{wrap}' if wrap is not None else ''))
        for d in sorted(os.listdir(a.folder)):
            if d not in S: S[d] = load(d)
            s = near(*S[d])
            if len(s): Q.append((s, (255, 60, 50) if d == name else (90, 150, 255), ''))
        Q.sort(key=lambda e: e[1][0]); W = n * up; t = a.note[i] if i < len(a.note) else ''; P = [draw(I, up, e, n) for e in ([], R, Q)]; d = ImageDraw.Draw(P[0]); b = 1000 / um * up; d.line((W - 20 - b, W - 20, W - 20, W - 20), (255, 255, 255), 5); d.text((W - 20 - b / 2, W - 28), '1 mm', (255, 255, 255), font(22), anchor='mb')
        rows.append(np.vstack([np.asarray(bar(3 * W + 16, f'{t}  ({name}, z {z}, y {y}, x {x})', 24, 40)), np.hstack([np.asarray(P[0]), np.full((W, 8, 3), 255, np.uint8), np.asarray(P[1]), np.full((W, 8, 3), 255, np.uint8), np.asarray(P[2])])]))
    H = np.vstack([np.asarray(bar(rows[0].shape[1], f'{a.scroll}: tomography  |  published meshes with their wrap numbers  |  the sheet (red) and the other sheets (blue)', 26, 44)), *rows]); im = Image.fromarray(H); s = min(1, 1800 / im.width); im.resize((round(im.width * s), round(im.height * s)), 1).save(a.out, quality=87); print(a.out, im.size)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); p.add_argument('scroll'); p.add_argument('folder'); p.add_argument('out'); p.add_argument('sheet', nargs='+'); p.add_argument('--strip'); p.add_argument('--at', default='slip', help='slip (against the trusted reference) or slip_all'); p.add_argument('--size', type=int, default=260); p.add_argument('--note', nargs='*', default=[]); main(p.parse_args())
