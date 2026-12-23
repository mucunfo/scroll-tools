"""ctypes bindings of librestack.so (built by `make`, or by the first run)"""
import ctypes as C, os, subprocess, sys
import numpy as np
_h = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'librestack.so')
if not os.path.isfile(_h):          # first run: build it
    print('restack: building the C++ part', file=sys.stderr, flush=True)
    try: subprocess.run(['make', '-C', os.path.dirname(os.path.dirname(_h)), 'restacklib/librestack.so'], check=True, stdout=subprocess.DEVNULL)
    except (OSError, subprocess.CalledProcessError): raise SystemExit('restack: could not build the C++ part; it needs make and g++ with OpenMP')
L = C.CDLL(_h)
_p = lambda a: a.ctypes.data_as(C.c_void_p)
f4 = lambda a: np.ascontiguousarray(a, np.float32)
i4 = lambda a: np.ascontiguousarray(a, np.int32)
L.sheets_run.restype = C.c_void_p


def sheets(pred, radius=10, reach=60.):
    """binary block (z, y, x) -> dict: s [n,9] centre/normal/thickness/voxels, label, comp, same (a, b, contact), same_w, nxt (inner, outer), nxt_gw (gap, weight)"""
    b = np.packbits(pred.reshape(-1), bitorder='little'); b = np.concatenate([b, np.zeros(16, np.uint8)]); h = C.c_void_p(L.sheets_run(_p(b), *map(C.c_int, pred.shape), C.c_int(radius), C.c_float(reach))); del b
    n = np.zeros(3, np.int64); L.sheets_size(h, _p(n)); s = np.empty((n[0], 9), np.float32); i = np.empty((n[0], 2), np.int32); a = np.empty((n[1], 3), np.int32); aw = np.empty(n[1], np.float32); q = np.empty((n[2], 2), np.int32); qw = np.empty((n[2], 2), np.float32)
    L.sheets_copy(h, _p(s), _p(i), _p(a), _p(aw), _p(q), _p(qw)); L.sheets_free(h)
    return dict(s=s, label=i[:, 0], comp=i[:, 1], same=a, same_w=aw, nxt=q, nxt_gw=qw)


def solve(n, sn, sv, sw, ea, eb, et, et2, lo, hi, W0, rounds=400):
    W = i4(W0).copy(); e = np.zeros(2); a = [i4(sn), f4(sv), f4(sw), i4(ea), i4(eb), f4(et), f4(et2), f4(lo), f4(hi)]
    cuts = L.winding_solve(C.c_int(n), C.c_int64(len(sn)), *map(_p, a[:3]), C.c_int64(len(ea)), *map(_p, a[3:]), _p(W), _p(e), C.c_int(rounds)); return W, e, cuts


def phase(pos, nor, psi, x, fx, radius=56., lateral=14., cell=16.):
    m = len(x); ph = np.empty(m, np.float32); d = np.empty(m, np.float32); k = np.empty(m, np.int32); a = [f4(pos), f4(nor), f4(psi), f4(x), f4(fx)]
    L.fit_phase(C.c_int(len(pos)), *map(_p, a[:3]), C.c_float(cell), C.c_int64(m), *map(_p, a[3:]), C.c_float(radius), C.c_float(lateral), _p(ph), _p(d), _p(k)); return ph, d, k


def locate(pos, nor, psi, x, target, rmax=384., cell=16.):
    m = len(x); d = np.empty(m, np.float32); l = np.empty(m, np.float32); k = np.empty(m, np.int32); a = [f4(pos), f4(nor), f4(psi), f4(x), f4(target)]
    L.fit_locate(C.c_int(len(pos)), *map(_p, a[:3]), C.c_float(cell), C.c_int64(m), *map(_p, a[3:]), C.c_float(rmax), _p(d), _p(l), _p(k)); return d, l, k


def gap(pos, nor, psi, which, step, radius=32., lateral=12., cell=16.):
    w = i4(which); g = np.empty(len(w), np.float32); a = [f4(pos), f4(nor), f4(psi)]
    L.fit_gap(C.c_int(len(pos)), *map(_p, a), C.c_float(cell), C.c_float(radius), C.c_float(lateral), C.c_int(step), C.c_int64(len(w)), _p(w), _p(g)); return g
