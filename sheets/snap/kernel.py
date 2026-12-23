"""Compiled kernels (kernel.cpp, built on first use) with a numpy fallback that gives the same answer."""
import ctypes, os, subprocess, sys, tempfile
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
_lib = None
_tried = False


def _load():
    global _lib, _tried
    if _tried:
        return _lib
    _tried = True
    if os.environ.get("SNAP_NUMPY") == "1":
        return None
    src, so = f"{HERE}/kernel.cpp", f"{HERE}/_kernel.so"
    try:
        if not os.path.isfile(so) or os.path.getmtime(so) < os.path.getmtime(src):
            d = HERE if os.access(HERE, os.W_OK) else tempfile.mkdtemp()
            so = f"{d}/_kernel.so"
            tmp = f"{so}.{os.getpid()}"
            subprocess.run([os.environ.get("CXX", "g++"), "-std=c++17", "-O3", "-march=native", "-ffast-math", "-shared", "-fPIC", "-pthread", src, "-o", tmp],
                           check=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            os.replace(tmp, so)
        _lib = ctypes.CDLL(so)
    except (OSError, subprocess.CalledProcessError) as e:
        print(f"snap: no compiled kernel ({type(e).__name__}); using numpy, about 10 times slower in the solver", file=sys.stderr)
    return _lib


def _p(a):
    return a.ctypes.data_as(ctypes.c_void_p)


def sample(V, X, threads=2):
    """trilinear samples of the uint8 box V (z, y, x) at the points X[..., 3] (zyx), clamped to the box"""
    lib = _load()
    if lib is not None:
        V = np.ascontiguousarray(V, np.uint8)
        X = np.ascontiguousarray(X, np.float32)
        out = np.empty(X.shape[:-1], np.float32)
        lib.sample(_p(V), *V.shape, _p(X), ctypes.c_int64(out.size), _p(out), int(threads))
        return out
    n = np.array(V.shape)
    X = np.clip(X, 0, n - 1.001)
    i = X.astype(np.int64)
    z, y, x = np.moveaxis((X - i).astype(np.float32), -1, 0)
    F, s, t = V.reshape(-1), n[2], n[1] * n[2]
    b = i[..., 0] * t + i[..., 1] * s + i[..., 2]
    g = lambda o: F[b + o].astype(np.float32)
    c0 = (g(0) * (1 - x) + g(1) * x) * (1 - y) + (g(s) * (1 - x) + g(s + 1) * x) * y
    c1 = (g(t) * (1 - x) + g(t + 1) * x) * (1 - y) + (g(t + s) * (1 - x) + g(t + s + 1) * x) * y
    return c0 * (1 - z) + c1 * z


def solve(U, eh, ev, pen, it):
    """least cost labels on a grid. U (h, w, L); eh (h, w-1), ev (h-1, w) = ties; pen[k] = cost of a step of k labels.
    -> labels, min-marginals (cost of the best solution that uses each label, up to a constant per cell)"""
    h, w, n = U.shape
    L = max(16, (n + 15) // 16 * 16)
    U = np.concatenate([U, np.full((h, w, L - n), 1e4, np.float32)], -1).astype(np.float32) if L > n else np.ascontiguousarray(U, np.float32)
    pen = np.asarray(pen, np.float32)
    lib = _load()
    if lib is not None:
        eh, ev = np.ascontiguousarray(eh, np.uint8), np.ascontiguousarray(ev, np.uint8)
        lab, M = np.zeros((h, w), np.int32), np.zeros_like(U)
        if lib.trws(_p(U), _p(eh), _p(ev), h, w, L, _p(pen), len(pen) - 1, int(it), _p(lab), _p(M)):
            raise ValueError("solver: at most 64 labels and steps of 15")
        return lab, M[..., :n]
    return _solve_numpy(U, eh, ev, pen, it, n)


def _minconv(M, pen):
    O = M.copy()
    for k in range(1, len(pen)):
        np.minimum(O[:, k:], M[:, :-k] + pen[k], out=O[:, k:])
        np.minimum(O[:, :-k], M[:, k:] + pen[k], out=O[:, :-k])
    return O - O.min(1, keepdims=True)


def _solve_numpy(U, eh, ev, pen, it, n0):
    """the same TRW-S sweep; cells on one anti-diagonal do not touch each other, so each is one array operation"""
    h, w, L = U.shape
    n = h + w - 1
    I, J = np.meshgrid(np.arange(h), np.arange(w), indexing="ij")
    s = I + J
    T = np.zeros((n, h, L), np.float32)
    T[s, I] = U
    ER, ED = np.zeros((n + 1, h, 1), np.float32), np.zeros((n + 1, h, 1), np.float32)
    ER[s[:, :-1], I[:, :-1], 0] = eh
    ED[s[:-1], I[:-1], 0] = ev
    ML, MU, MR, MD = (np.zeros((n + 1, h + 1, L), np.float32) for _ in range(4))
    for _ in range(it):
        for a in range(n - 1):
            i0, i1 = max(0, a - w + 1), min(h, a + 1)
            r = slice(i0, i1)
            B = (T[a, r] + ML[a, r] + MU[a, r] + MR[a, r] + MD[a, r]) * 0.5
            ML[a + 1, r] = _minconv(B - MR[a, r], pen) * ER[a, r]
            MU[a + 1, i0 + 1:i1 + 1] = _minconv(B - MD[a, r], pen) * ED[a, r]
        for a in range(n - 1, 0, -1):
            i0, i1 = max(0, a - w + 1), min(h, a + 1)
            r, j0 = slice(i0, i1), max(i0, 1)
            B = (T[a, r] + ML[a, r] + MU[a, r] + MR[a, r] + MD[a, r]) * 0.5
            MR[a - 1, r] = _minconv(B - ML[a, r], pen) * ER[a - 1, r]
            MD[a - 1, j0 - 1:i1 - 1] = _minconv((B - MU[a, r])[j0 - i0:], pen) * ED[a - 1, j0 - 1:i1 - 1]
    M = T + ML[:-1, :-1] + MU[:-1, :-1] + MR[:-1, :-1] + MD[:-1, :-1]
    l, lab = np.zeros((n + 1, h + 1), np.int32), np.arange(L)
    P = np.concatenate([pen, 100 + np.arange(L, dtype=np.float32)])
    for a in range(n):
        i0, i1 = max(0, a - w + 1), min(h, a + 1)
        r = slice(i0, i1)
        C = T[a, r] + MR[a, r] + MD[a, r]
        if a:
            k = np.arange(i0, i1)
            up = np.where(k > 0, l[a - 1, k - 1], 0)
            C = C + P[np.abs(l[a - 1, r][:, None] - lab)] * ER[a - 1, r]
            C = C + P[np.abs(up[:, None] - lab)] * np.where(k > 0, ED[a - 1, k - 1, 0], 0)[:, None]
        l[a, r] = C.argmin(1)
    return l[s, I], M[s, I][..., :n0]
