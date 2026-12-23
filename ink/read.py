"""Ink maps from a layer stack: tiling, blending, model table."""
import hashlib, os
import numpy as np
from scipy import ndimage as ni
from net import Net

HF = 'https://huggingface.co'
# sha256: from the model cards; for reader-v3 and ink-9um, of the file served on 2026-12-23
# name: (url path, sha256, tile the weights were last trained on, licence, scrolls in the training set, as stated by the authors)
MODELS = {
    'reader-v3': ('domenicor046/reader-v3/resolve/main/reader-v3.pth', 'ea405417450abd8ace1b8ff79ebce3adb646c5e48ab95da46844d77efe984d8a', 384, 'MIT', '0009B 0139 0172 0343P 0500P2 0814 1667 Paris4'),
    'reader-v4': ('domenicor046/reader-v4/resolve/main/reader-v4.pth', 'd3bf96b910916d0a9653aaaf11d6033cbc17b3db32c0130a56084917fab8fecb', 384, 'MIT', '0009B 0139 0172 0343P 0500P2 0814 1667 Paris4'),
    'rectina-m6': ('evilaliv3/rectina/resolve/main/m6/ckpt_020000.pth', '586d06892d9967f86d78ca45d57f648c519e1f26cc1139633032d21ff03839b7', 384, 'MIT', '0009B 0139 0172 0343P 0500P2 0814 1667 Paris4'),
    'argus-v3': ('ruiconte/argus-v3/resolve/main/argus-v3.pth', '2d887d2bffaadcefae1507bea269e04e1e79c47a6320cce6071d701b4089bbe3', 256, 'MIT', '0009B 0139 0172 0343P 0500P2 0814 1667 Paris4'),
    'ink-9um': ('scrollprize/ink_9um/resolve/main/hybrid_3d2d-seed42/step-075000.pth', 'e635558ae6a1a807a7e5ec1e83adfd45bc3c0ac53883ea43f1d4e085d62a9cab', 128, 'MIT', '0139 0814 1667 Paris4'),
}


def model_file(name, folder):
    """Path of a checkpoint; downloads a known model the first time and checks it."""
    if os.path.isfile(name): return name
    if name not in MODELS: raise SystemExit(f'unknown model {name}: give a .pth file or one of {", ".join(MODELS)}')
    u, sha, *_ = MODELS[name]; f = os.path.join(folder, name + '.pth')
    if not os.path.isfile(f):
        import urllib.request
        os.makedirs(folder, exist_ok=True); print(f'downloading {name} ({MODELS[name][3]}) from {HF}/{u.split("/resolve/")[0]}', flush=True)
        with urllib.request.urlopen(urllib.request.Request(f'{HF}/{u}', headers={'User-Agent': 'scroll-tools'}), timeout=120) as r, open(f + '.part', 'wb') as o:
            while b := r.read(1 << 20): o.write(b)
        if sha and hashlib.sha256(open(f + '.part', 'rb').read()).hexdigest() != sha: raise SystemExit(f'{name}: checksum does not match, download again')
        os.replace(f + '.part', f)
    return f


def infer(nets, A, mask, centre, overlap=.25, reverse=False, min_cover=.02, need=None):
    """Mean ink probability [H, W] of one or more nets over the 17 layers around `centre`. reverse reads the stack from the other face.
    need: optional pixel map; tiles without any of it are skipped."""
    B = A[centre - 8:centre + 9]
    if len(B) != 17 or centre < 8: raise ValueError('the stack is too thin for this depth')
    B = B[::-1] if reverse else B; H, W = mask.shape; P = np.zeros((H, W), np.float32); S = np.zeros((H, W), np.float32)
    for net in nets:
        T = net.tile; st = max(1, round(T * (1 - overlap))); w1 = np.hanning(T).astype(np.float32); w = np.maximum(np.outer(w1, w1), 1e-3)
        pos = lambda n: [0] if n <= T else sorted({*range(0, n - T, st), n - T})
        for y in pos(H):
            for x in pos(W):
                m = mask[y:y + T, x:x + T]
                if m.mean() < min_cover or need is not None and not need[y:y + T, x:x + T].any(): continue
                s = B[:, y:y + T, x:x + T]; h, k = m.shape
                if (h, k) != (T, T): s = np.pad(s, ((0, 0), (0, T - h), (0, T - k)))
                p = net(np.ascontiguousarray(s)); P[y:y + h, x:x + k] += (p * w)[:h, :k]; S[y:y + h, x:x + k] += w[:h, :k]
    return np.where(mask & (S > 0), P / np.maximum(S, 1e-9), 0).astype(np.float32)
