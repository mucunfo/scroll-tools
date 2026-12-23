"""The open 9 um ink networks, built directly in OpenVINO from the original PyTorch checkpoints.

No torch, no ONNX export and no quantisation: the .pth/.pt file is a zip of raw tensors, and the network
(`Local3DStem2DUNet` of the Vesuvius Challenge `ink_9um` models: a 3D stem fused over depth, then a 2D U-Net) is small enough
to write down once. Every checkpoint of that family loads: ink_9um, Reader V2/V3/V4, ScribblePU, Argus, Rectina.
"""
import collections, os, pickle, zipfile
import numpy as np

DTYPES = {'FloatStorage': '<f4', 'HalfStorage': '<f2', 'DoubleStorage': '<f8', 'LongStorage': '<i8', 'IntStorage': '<i4',
          'ShortStorage': '<i2', 'CharStorage': 'i1', 'ByteStorage': 'u1', 'BoolStorage': '?'}


def load_pth(path):
    """Read a torch.save() file with numpy only. Nothing in the pickle can run code: only tensors and plain containers pass."""
    z = zipfile.ZipFile(path)
    pk = next(n for n in z.namelist() if n.endswith('/data.pkl') or n == 'data.pkl'); root = pk[:-len('data.pkl')]

    def tensor(storage, offset, size, stride, *_):
        a = np.frombuffer(z.read(f'{root}data/{storage[1]}'), storage[0])
        s = tuple(k * a.itemsize for k in stride)
        if min((*size, *stride, offset, 0)) < 0 or np.prod(size) and offset + sum((n - 1) * k for n, k in zip(size, stride)) >= len(a): raise pickle.UnpicklingError('tensor outside its storage')
        return np.lib.stride_tricks.as_strided(a[offset:], tuple(size), s).copy()

    class Unpickler(pickle.Unpickler):
        def persistent_load(self, pid): return pid[1], pid[2]
        def find_class(self, module, name):
            if module == 'torch._utils' and name.startswith('_rebuild_tensor'): return tensor
            if module == 'torch._utils' and name == '_rebuild_parameter': return lambda t, *_: t
            if name in DTYPES: return DTYPES[name]
            if (module, name) == ('collections', 'OrderedDict'): return collections.OrderedDict
            raise pickle.UnpicklingError(f'{module}.{name} is not allowed in a checkpoint')
    with z.open(pk) as f: return Unpickler(f).load()


def weights(path):
    """-> (state dict, config). Picks the same container the official inference picks, and drops DDP / torch.compile prefixes."""
    c = load_pth(path); sd = next((c[k] for k in ('ema_model', 'state_dict', 'model_state_dict', 'model') if isinstance(c.get(k), dict)), c)
    out = {}
    for k, v in sd.items():
        for p in ('module.', '_orig_mod.'): k = k[len(p):] if k.startswith(p) else k
        out[k] = v
    return out, c.get('config') or {}


def build(path, tile, batch=1, depth=17):
    """OpenVINO model: normalised [batch, 1, depth, tile, tile] float32 -> ink probability [batch, tile, tile]."""
    import openvino as ov, openvino.opset13 as o
    w, _ = weights(path); used = set()

    def g(n): used.add(n); return w[n].astype(np.float32)
    def has(n): return n in w
    def c(a): return o.constant(np.ascontiguousarray(a))

    def conv(x, n, stride=1):
        k = g(n + '.weight'); nd = k.ndim - 2; p = [k.shape[-1] // 2] * nd
        x = o.convolution(x, c(k), [stride] * nd, p, p, [1] * nd)
        return o.add(x, c(g(n + '.bias').reshape((1, -1) + (1,) * nd))) if has(n + '.bias') else x

    def norm(x, n, nd=2):
        x = o.mvn(x, c(np.arange(2, 2 + nd)), True, 1e-5, 'INSIDE_SQRT'); s = (1, -1) + (1,) * nd
        return o.add(o.multiply(x, c(g(n + '.weight').reshape(s))), c(g(n + '.bias').reshape(s)))

    def act(x): return o.prelu(x, c(np.float32([0.01])))
    def cna(x, n, stride=1): return act(norm(conv(x, n + '.conv', stride), n + '.norm'))

    x = i = o.parameter([batch, 1, depth, tile, tile], np.float32, name='slab')
    for a, b in ((0, 1), (3, 4)): x = act(norm(conv(x, f'depth_fusion.features.{a}'), f'depth_fusion.features.{b}', 3))
    att = o.softmax(conv(x, 'depth_fusion.attention_logits'), 2); ax = c(np.int64([2]))
    x = o.concat([o.reduce_sum(o.multiply(x, att), ax, False), o.reduce_max(x, ax, False)], 1)
    e = 'network.shared_encoder.'; j = 0
    while has(f'{e}stem.convs.{j}.conv.weight'): x = cna(x, f'{e}stem.convs.{j}'); j += 1
    skips = []; s = 0
    while has(f'{e}stages.{s}.blocks.0.conv1.conv.weight'):
        b = 0
        while has(f'{e}stages.{s}.blocks.{b}.conv1.conv.weight'):
            n = f'{e}stages.{s}.blocks.{b}.'; st = 2 if s and not b else 1; r = x
            if st == 2: r = o.avg_pool(r, [2, 2], [0, 0], [0, 0], [2, 2], False)
            pre = n + f'skip.{1 if st == 2 else 0}'
            if has(pre + '.conv.weight'): r = norm(conv(r, pre + '.conv'), pre + '.norm')
            y = norm(conv(cna(x, n + 'conv1', st), n + 'conv2.conv'), n + 'conv2.norm'); x = act(o.add(y, r)); b += 1
        skips.append(x); s += 1
    d = next(p for p in ('network.shared_decoder.', 'network.task_decoders.ink.') if has(p + 'transpconvs.0.weight'))
    for k in range(s - 1):
        t = f'{d}transpconvs.{k}'; q = g(t + '.weight')
        x = o.convolution_backprop_data(x, c(q), [2, 2])
        if has(t + '.bias'): x = o.add(x, c(g(t + '.bias').reshape(1, -1, 1, 1)))
        x = o.concat([x, skips[s - 2 - k]], 1); j = 0
        while has(f'{d}stages.{k}.convs.{j}.conv.weight'): x = cna(x, f'{d}stages.{k}.convs.{j}'); j += 1
    head = next(p for p in ('network.task_heads.ink', f'{d}seg_layers.{s - 2}') if has(p + '.weight'))
    x = o.squeeze(o.sigmoid(conv(x, head)), c(np.int64([1])))
    left = [k for k in w if k not in used and '.all_modules.' not in k and 'seg_layers' not in k]
    if left: raise ValueError(f'{os.path.basename(path)}: tensors this network does not use, wrong architecture: {left[:4]}')
    return ov.Model([x], [i], 'ink')


def normalise(a):
    """The rule all of these models were trained with: clip to the 1st-99th percentile, subtract the median, divide by 1.4826 MAD.
    a: uint8 [..]. Done on a 256-bin histogram, equal to the official one to float precision."""
    h = np.bincount(a.ravel(), minlength=256); n = a.size; cum = np.cumsum(h)

    def pct(cu, v, q):                       # numpy 'linear' percentile of the values v with cumulative counts cu
        r = q / 100 * (n - 1); lo = int(r)
        x = v[np.searchsorted(cu, lo, 'right')]; y = v[np.searchsorted(cu, min(lo + 1, n - 1), 'right')]
        return x + (y - x) * (r - lo)
    g = np.arange(256, dtype=np.float64); lo, hi = pct(cum, g, 1), pct(cum, g, 99); t = np.clip(g, lo, hi); med = pct(cum, t, 50)
    dv = np.abs(t - med); i = np.argsort(dv, kind='stable'); mad = 1.4826 * pct(np.cumsum(h[i]), dv[i], 50)
    if mad < 1e-6:
        m = (h * g).sum() / n; sd = np.sqrt((h * (g - m) ** 2).sum() / n); mad = sd if sd >= 1e-6 else (hi - lo) / 2 if hi - lo >= 2e-6 else 1
    return ((t - med) / mad).astype(np.float32)[a]


class Net:
    """Compiled model with a tile size. `threads` CPU threads; bf16 is used by itself where the CPU has it (AMX / AVX512-BF16)."""
    def __init__(self, path, tile=256, threads=2, precision=None):
        import openvino as ov
        core = ov.Core(); cap = core.get_property('CPU', 'OPTIMIZATION_CAPABILITIES')
        self.precision = precision or ('bf16' if 'BF16' in cap else 'f32'); self.tile = tile; self.path = path
        self.m = core.compile_model(build(path, tile), 'CPU', {'INFERENCE_NUM_THREADS': threads, 'PERFORMANCE_HINT': 'LATENCY',
                                                              'INFERENCE_PRECISION_HINT': self.precision})

    def __call__(self, slab): return self.m(normalise(slab)[None, None])[0][0]
