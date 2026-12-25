"""How surface/ID.xz were made: the official surface model scrollprize/surface_m7_nnunet (nnU-Net v2, fold 0) on a processor.

  python surface_m7.py 1667-f640 [--check]      --check: one tile, compared with the corner of surface/ID.xz that only this tile fills

Not needed to repeat a score. PHerc1667 has no published prediction, so every method of the check started from these files.
Same steps as nnUNetPredictor without mirroring: scan at 9.6 um, intensities of plans.json, tiles of 192 voxels in steps of 0.78, Gaussian weights,
softmax, threshold 0.2. A block took 35 to 105 minutes of processor time and needs about 5 GB of memory; the model is a download of 820 MB.
Needs: pip install torch dynamic-network-architectures
"""
import argparse, lzma, time
from repeat import *
import torch
import torch.nn.functional as F
from scipy.ndimage import gaussian_filter
from torch import nn

MODEL = 'https://huggingface.co/scrollprize/surface_m7_nnunet/resolve/cd83ccf7e1d58b70bd9074a9a7e158cd2c894f20/'
P, STEP, THRESHOLD = 192, .78, .2
LAST = torch.channels_last_3d


class Norm(nn.Module):
    """InstanceNorm3d written in place, eight slices at a time: the same numbers with less memory"""
    def __init__(self, o): super().__init__(); self.weight, self.bias, self.eps = o.weight, o.bias, o.eps

    def forward(self, x):
        y = x.permute(0, 2, 3, 4, 1); n = x[0, 0].numel(); u = torch.zeros(x.shape[1], dtype=torch.float64); q = u.clone()
        for d in range(0, y.shape[1], 8): f = y[:, d:d + 8].float(); u += f.sum((0, 1, 2, 3), dtype=torch.float32); q += (f * f).sum((0, 1, 2, 3), dtype=torch.float32)
        u /= n; k = self.weight.double() / (q / n - u * u + self.eps).sqrt(); c = (self.bias.double() - u * k).float(); k = k.float()
        for d in range(0, y.shape[1], 8): y[:, d:d + 8] = torch.add(c, y[:, d:d + 8].float() * k)
        return x


class Conv(nn.Module):
    """a convolution in float32, slab by slab, on activations kept in bfloat16"""
    def __init__(self, o):
        super().__init__(); self.up = isinstance(o, nn.ConvTranspose3d); self.k, self.s, self.p = o.kernel_size, o.stride, o.padding
        self.w = nn.Parameter(o.weight.float(), False); self.b = None if o.bias is None else nn.Parameter(o.bias.float(), False)

    def forward(self, x):
        k, s, p = self.k[0], self.s[0], self.p[0]; D = x.shape[2]; n = D if self.up else (D + 2 * p - k) // s + 1; t = 24 if x.shape[1] * x[0, 0].numel() > 2 ** 24 else n; out = None
        for a in range(0, n, t):
            b = min(a + t, n)
            if self.up: y = F.conv_transpose3d(x[:, :, a:b].float(), self.w, self.b, self.s); q = s
            else:
                lo, hi = a * s - p, (b - 1) * s - p + k; i = x[:, :, max(lo, 0):min(hi, D)].float()
                if lo < 0 or hi > D: i = F.pad(i, (0, 0, 0, 0, max(-lo, 0), max(hi - D, 0)))
                y = F.conv3d(i.contiguous(memory_format=LAST), self.w, self.b, self.s, (0,) + tuple(self.p[1:])); q = 1
            if out is None: out = torch.empty((1, y.shape[1], n * q) + tuple(y.shape[3:]), dtype=torch.bfloat16).to(memory_format=LAST)
            out[:, :, a * q:b * q] = y
        return out


class Pool(nn.Module):
    def __init__(self, o): super().__init__(); self.o = o; self.k = o.kernel_size if isinstance(o.kernel_size, int) else o.kernel_size[0]
    def forward(self, x): k = self.k; return torch.cat([self.o(x[:, :, a:a + 8 * k].float()).to(torch.bfloat16) for a in range(0, x.shape[2] // k * k, 8 * k)], 2)


def change(m):
    for name, c in m.named_children():
        new = Norm if isinstance(c, nn.InstanceNorm3d) else Conv if isinstance(c, (nn.Conv3d, nn.ConvTranspose3d)) else Pool if isinstance(c, nn.AvgPool3d) else None
        if new: setattr(m, name, new(c))
        else: change(c)
    return m


def network(threads):
    from dynamic_network_architectures.architectures.unet import ResidualEncoderUNet
    import urllib.request
    torch.set_num_threads(threads); torch.set_grad_enabled(False); d = f'{WORK}/m7'; os.makedirs(d, exist_ok=True)
    for f in ('plans.json', 'fold_0/checkpoint_best.pth'):
        if not os.path.isfile(f'{d}/{os.path.basename(f)}'): urllib.request.urlretrieve(MODEL + f, d + '/part'); os.replace(d + '/part', f'{d}/{os.path.basename(f)}')
    arch = json.load(open(d + '/plans.json'))['configurations']['3d_fullres']['architecture']['arch_kwargs']; arch.update(conv_op=nn.Conv3d, norm_op=nn.InstanceNorm3d, nonlin=nn.LeakyReLU)
    m = ResidualEncoderUNet(input_channels=1, num_classes=2, deep_supervision=False, **arch); w = torch.load(d + '/checkpoint_best.pth', map_location='cpu', weights_only=False, mmap=True)['network_weights']
    r = m.load_state_dict({k.replace('_orig_mod.', '').replace('module.', ''): v for k, v in w.items()}, strict=False, assign=True); assert not r.missing_keys, r.missing_keys[:5]
    return change(m).eval().to(memory_format=LAST)


def surface(m, ct):
    x = (np.clip(ct.astype(np.float32), 0, 212) - 87.54424285888672) / 47.74376678466797
    with torch.inference_mode(): return torch.softmax(m(torch.from_numpy(x[None, None]).to(torch.bfloat16).to(memory_format=LAST)).float(), 1)[0, 1].numpy()


if __name__ == '__main__':
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); a.add_argument('block'); a.add_argument('--check', action='store_true'); a.add_argument('--threads', type=int, default=2); a = a.parse_args()
    b = common.block(a.block); o, n = b['o'], b['n']; k = int(np.ceil((n - P) / (P * STEP))) + 1; starts = [int(round((n - P) * i / (k - 1))) for i in range(k)]; scan = common.ct(b['scroll']); m = network(a.threads)
    box = lambda z, y, x: scan.read(*((c + s, c + s + P) for c, s in zip(o, (z, y, x)))); old = f'{HERE}/surface/{a.block}.xz'
    if a.check:
        e = starts[1]; t = time.time(); new = surface(m, box(0, 0, 0))[:e, :e, :e] > THRESHOLD; was = own.read(*((c, c + e) for c in o)) > 0
        print(f'{a.block}: corner of {e} voxels, surface {new.mean():.4f} here, {was.mean():.4f} in the file; {(new != was).mean():.3%} of the voxels differ, Dice {2 * (new & was).sum() / max(1, new.sum() + was.sum()):.4f}, {time.time() - t:.0f} s')
        sys.exit()
    G = np.zeros((P,) * 3, np.float32); G[(P // 2,) * 3] = 1; G = gaussian_filter(G, P / 8, mode='constant'); G = np.maximum(G / G.max() * 10, 1e-3); S = np.zeros((n,) * 3, np.float16); W = np.zeros((n,) * 3, np.float16)
    for z in starts:
        for y in starts:
            for x in starts: q = box(z, y, x); s = np.s_[z:z + P, y:y + P, x:x + P]; S[s] += (surface(m, q) * G if q.any() else 0 * G).astype(np.float16); W[s] += G.astype(np.float16); print(a.block, z, y, x, flush=True)
    new = S > THRESHOLD * np.maximum(W, 1e-3); out = f'{WORK}/{a.block}.xz'; open(out, 'wb').write(lzma.compress(np.packbits(new).tobytes(), preset=9 | lzma.PRESET_EXTREME))
    was = own.read(*((c, c + n) for c in o)) > 0; print(f'{out}: surface {new.mean():.4f}, {(new != was).mean():.3%} of the voxels differ from {old}')
