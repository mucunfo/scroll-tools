"""The open 9 um ink networks, built directly in OpenVINO from the original PyTorch checkpoints.

No torch, no ONNX export and no quantisation: a .pth file is a zip of raw tensors, and the network (`Local3DStem2DUNet` of
the Vesuvius Challenge `ink_9um` models: a 3D stem fused over depth, then a 2D U-Net) is small enough to write down once.
Every checkpoint of that family loads: ink_9um, Reader V2/V3/V4, ScribblePU, Argus, Rectina.
"""

import collections
import os
import pickle
import zipfile

import numpy as np

DEPTH = 17  # layers the network looks at
STORAGE_TYPES = {
    'FloatStorage': '<f4',
    'HalfStorage': '<f2',
    'DoubleStorage': '<f8',
    'LongStorage': '<i8',
    'IntStorage': '<i4',
    'ShortStorage': '<i2',
    'CharStorage': 'i1',
    'ByteStorage': 'u1',
    'BoolStorage': '?',
}


def load_checkpoint(path):
    """Read a torch.save() file with numpy only.

    Nothing in the pickle can run code: only tensors and plain containers pass.
    """
    archive = zipfile.ZipFile(path)
    index = next(n for n in archive.namelist() if n.endswith('/data.pkl') or n == 'data.pkl')
    root = index[: -len('data.pkl')]

    def tensor(storage, offset, size, stride, *_):
        dtype, key = storage
        data = np.frombuffer(archive.read(f'{root}data/{key}'), dtype)
        last = offset + sum((n - 1) * k for n, k in zip(size, stride))
        if min((*size, *stride, offset, 0)) < 0 or (np.prod(size) and last >= len(data)):
            raise pickle.UnpicklingError('tensor outside its storage')
        strides = tuple(k * data.itemsize for k in stride)
        return np.lib.stride_tricks.as_strided(data[offset:], tuple(size), strides).copy()

    class Unpickler(pickle.Unpickler):
        def persistent_load(self, pid):
            return pid[1], pid[2]

        def find_class(self, module, name):
            if module == 'torch._utils' and name.startswith('_rebuild_tensor'):
                return tensor
            if module == 'torch._utils' and name == '_rebuild_parameter':
                return lambda data, *_: data
            if name in STORAGE_TYPES:
                return STORAGE_TYPES[name]
            if (module, name) == ('collections', 'OrderedDict'):
                return collections.OrderedDict
            raise pickle.UnpicklingError(f'{module}.{name} is not allowed in a checkpoint')

    with archive.open(index) as f:
        return Unpickler(f).load()


def state_dict(path):
    """The weights the official inference picks, without the DDP and torch.compile prefixes."""
    checkpoint = load_checkpoint(path)
    names = ('ema_model', 'state_dict', 'model_state_dict', 'model')
    weights = next((checkpoint[k] for k in names if isinstance(checkpoint.get(k), dict)), checkpoint)
    clean = {}
    for name, value in weights.items():
        for prefix in ('module.', '_orig_mod.'):
            name = name.removeprefix(prefix)
        clean[name] = value
    return clean


class Builder:
    """Layers of the network, reading their weights by name and noting which names were used."""

    def __init__(self, weights):
        import openvino.opset13 as ops

        self.ops = ops
        self.weights = weights
        self.used = set()

    def has(self, name):
        return name in self.weights

    def get(self, name):
        self.used.add(name)
        return self.weights[name].astype(np.float32)

    def constant(self, value):
        return self.ops.constant(np.ascontiguousarray(value))

    def conv(self, x, name, stride=1):
        kernel = self.get(name + '.weight')
        dims = kernel.ndim - 2
        pad = [kernel.shape[-1] // 2] * dims
        x = self.ops.convolution(x, self.constant(kernel), [stride] * dims, pad, pad, [1] * dims)
        if self.has(name + '.bias'):
            x = self.ops.add(x, self.constant(self.get(name + '.bias').reshape((1, -1) + (1,) * dims)))
        return x

    def norm(self, x, name, dims=2):
        """Instance normalisation with learned scale and shift."""
        x = self.ops.mvn(x, self.constant(np.arange(2, 2 + dims)), True, 1e-5, 'INSIDE_SQRT')
        shape = (1, -1) + (1,) * dims
        x = self.ops.multiply(x, self.constant(self.get(name + '.weight').reshape(shape)))
        return self.ops.add(x, self.constant(self.get(name + '.bias').reshape(shape)))

    def activation(self, x):
        return self.ops.prelu(x, self.constant(np.float32([0.01])))

    def conv_block(self, x, name, stride=1):
        return self.activation(self.norm(self.conv(x, name + '.conv', stride), name + '.norm'))

    def conv_blocks(self, x, name):
        """name.0, name.1, ... as many as the checkpoint has"""
        i = 0
        while self.has(f'{name}.{i}.conv.weight'):
            x = self.conv_block(x, f'{name}.{i}')
            i += 1
        return x

    def residual_block(self, x, name, stride):
        side = x
        if stride == 2:
            side = self.ops.avg_pool(side, [2, 2], [0, 0], [0, 0], [2, 2], False)
        projection = f'{name}.skip.{1 if stride == 2 else 0}'
        if self.has(projection + '.conv.weight'):
            side = self.norm(self.conv(side, projection + '.conv'), projection + '.norm')
        main = self.conv_block(x, name + '.conv1', stride)
        main = self.norm(self.conv(main, name + '.conv2.conv'), name + '.conv2.norm')
        return self.activation(self.ops.add(main, side))


def build(path, tile, batch=1):
    """OpenVINO model: normalised [batch, 1, DEPTH, tile, tile] float32 -> ink probability [batch, tile, tile]."""
    import openvino as ov

    weights = state_dict(path)
    b = Builder(weights)
    ops = b.ops

    # 3D stem, then the depth axis is folded away by attention and by maximum
    slab = x = ops.parameter([batch, 1, DEPTH, tile, tile], np.float32, name='slab')
    for conv, norm in ((0, 1), (3, 4)):
        x = b.conv(x, f'depth_fusion.features.{conv}')
        x = b.activation(b.norm(x, f'depth_fusion.features.{norm}', dims=3))
    attention = ops.softmax(b.conv(x, 'depth_fusion.attention_logits'), 2)
    depth_axis = b.constant(np.int64([2]))
    weighted = ops.reduce_sum(ops.multiply(x, attention), depth_axis, False)
    x = ops.concat([weighted, ops.reduce_max(x, depth_axis, False)], 1)

    # residual encoder
    encoder = 'network.shared_encoder'
    x = b.conv_blocks(x, f'{encoder}.stem.convs')
    skips = []
    while b.has(f'{encoder}.stages.{len(skips)}.blocks.0.conv1.conv.weight'):
        stage, i = len(skips), 0
        while b.has(f'{encoder}.stages.{stage}.blocks.{i}.conv1.conv.weight'):
            x = b.residual_block(x, f'{encoder}.stages.{stage}.blocks.{i}', stride=2 if stage and not i else 1)
            i += 1
        skips.append(x)

    # decoder
    names = 'network.shared_decoder', 'network.task_decoders.ink'
    decoder = next(n for n in names if b.has(f'{n}.transpconvs.0.weight'))
    for i, skip in enumerate(reversed(skips[:-1])):
        up = f'{decoder}.transpconvs.{i}'
        x = ops.convolution_backprop_data(x, b.constant(b.get(up + '.weight')), [2, 2])
        if b.has(up + '.bias'):
            x = ops.add(x, b.constant(b.get(up + '.bias').reshape(1, -1, 1, 1)))
        x = b.conv_blocks(ops.concat([x, skip], 1), f'{decoder}.stages.{i}.convs')

    heads = 'network.task_heads.ink', f'{decoder}.seg_layers.{len(skips) - 2}'
    x = b.conv(x, next(n for n in heads if b.has(n + '.weight')))
    x = ops.squeeze(ops.sigmoid(x), b.constant(np.int64([1])))

    left = [k for k in weights if k not in b.used and '.all_modules.' not in k and 'seg_layers' not in k]
    if left:
        raise ValueError(f'{os.path.basename(path)}: not this architecture, unused tensors: {left[:4]}')
    return ov.Model([x], [slab], 'ink')


def normalise(slab):
    """The rule all of these models were trained with, for a uint8 array.

    Clip to the 1st-99th percentile, subtract the median, divide by 1.4826 MAD. Done on a histogram of 256 values; equal to
    the official code to float precision.
    """
    counts = np.bincount(slab.ravel(), minlength=256)
    n = slab.size

    def percentile(cumulative, values, q):
        """numpy's linear percentile of sorted values with cumulative counts"""
        rank = q / 100 * (n - 1)
        low = int(rank)
        a = values[np.searchsorted(cumulative, low, 'right')]
        b = values[np.searchsorted(cumulative, min(low + 1, n - 1), 'right')]
        return a + (b - a) * (rank - low)

    grey = np.arange(256, dtype=np.float64)
    cumulative = np.cumsum(counts)
    low, high = percentile(cumulative, grey, 1), percentile(cumulative, grey, 99)
    clipped = np.clip(grey, low, high)
    median = percentile(cumulative, clipped, 50)
    deviation = np.abs(clipped - median)
    order = np.argsort(deviation, kind='stable')
    scale = 1.4826 * percentile(np.cumsum(counts[order]), deviation[order], 50)
    if scale < 1e-6:
        mean = (counts * grey).sum() / n
        scale = np.sqrt((counts * (grey - mean) ** 2).sum() / n)
        if scale < 1e-6:
            scale = (high - low) / 2 if high - low >= 2e-6 else 1
    return ((clipped - median) / scale).astype(np.float32)[slab]


class Net:
    """Compiled network for one tile size. bfloat16 is used by itself where the processor has it (AMX or AVX512-BF16)."""

    def __init__(self, path, tile=256, threads=2, precision=None):
        import openvino as ov

        core = ov.Core()
        if not precision:
            precision = 'bf16' if 'BF16' in core.get_property('CPU', 'OPTIMIZATION_CAPABILITIES') else 'f32'
        self.precision = precision
        self.tile = tile
        self.path = path
        options = {
            'INFERENCE_NUM_THREADS': threads,
            'PERFORMANCE_HINT': 'LATENCY',
            'INFERENCE_PRECISION_HINT': precision,
            # tied to a core only when it has the machine to itself: several runs side by side all sat on the first core
            'ENABLE_CPU_PINNING': threads >= (os.cpu_count() or 1),
        }
        self.model = core.compile_model(build(path, tile), 'CPU', options)

    def __call__(self, slab):
        """uint8 [DEPTH, tile, tile] -> ink probability [tile, tile]"""
        return self.model(normalise(slab)[None, None])[0][0]
