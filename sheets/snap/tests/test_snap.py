"""Synthetic checks: they catch broken code, they say nothing about real papyrus. Real measurements are in ../bench.
Run: python -m unittest discover -s tests   (or pytest)"""
import http.server, json, os, sys, tempfile, threading, unittest
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
os.environ["no_proxy"] = os.environ["NO_PROXY"] = "127.0.0.1"          # the test server is local
import kernel, snap, vcio


def scroll(n=(150, 170, 90), wave=4.0, pitch=16.0, thick=7.0, seed=0):
    """stacked wavy sheets; the writing face is on the low-x side. -> uint8 volume, face(z, y, k) = x of the face of sheet k"""
    z, y, x = np.meshgrid(*[np.arange(k, dtype=np.float32) for k in n], indexing="ij")
    face = lambda z, y, k=0: 45 + pitch * k + 0.05 * y + wave * np.sin(z / 14.0) * np.cos(y / 19.0)
    V = np.full(n, 40, np.float32)
    for k in range(-3, 4):
        d = x - face(z, y, k)
        V += 100 * np.clip(d + 0.5, 0, 1) * np.clip(thick - d + 0.5, 0, 1)
    V += np.random.default_rng(seed).normal(0, 8, n)
    return np.clip(V, 0, 255).astype(np.uint8), face


def flat(face, step=10):
    """the same sheet with its folds cut straight, as a surface prediction gives it"""
    z, y = np.meshgrid(np.arange(8, 143, step, np.float32), np.arange(8, 163, step, np.float32), indexing="ij")
    return np.stack([z, y, 45 + 0.05 * y + 0.5], -1).astype(np.float32), np.ones(z.shape, bool)


def reader(V):
    def read(lo, hi):
        lo, hi = np.array(lo), np.array(hi)
        out = np.zeros(hi - lo, np.uint8)
        a, b = np.maximum(lo, 0), np.minimum(hi, V.shape)
        if (b > a).all():
            out[tuple(slice(p - q, r - q) for p, q, r in zip(a, lo, b))] = V[tuple(slice(p, r) for p, r in zip(a, b))]
        return out
    return read


class Snap(unittest.TestCase):
    def test_follows_the_folds(self):
        V, face = scroll()
        P, ok = flat(face)
        r = snap.snap(reader(V), P, ok, snap.UNIT)
        Q = r.P[r.ok]
        err = Q[:, 2] - face(Q[:, 0], Q[:, 1]) - snap.Params.depth
        self.assertGreater(r.ok.sum() / r.asked.sum(), 0.9)
        self.assertLess(np.median(np.abs(err)), 0.6)
        self.assertLess((np.abs(err) > 6).mean(), 0.002)      # nobody on a neighbour, 16 voxels away
        self.assertLess(r.air[1], 0.3 * r.air[0])

    def test_grid_orientation_does_not_matter(self):
        V, face = scroll()
        P, ok = flat(face)
        a = snap.snap(reader(V), P, ok, snap.UNIT)
        b = snap.snap(reader(V), P[:, ::-1], ok[:, ::-1], snap.UNIT)
        self.assertLess(np.abs(a.P - b.P[:, ::-1])[a.ok & b.ok[:, ::-1]].max(), 1.5)

    def test_no_papyrus_is_a_hole(self):
        V, face = scroll()
        V[60:100] = 40
        P, ok = flat(face)
        r = snap.snap(reader(V), P, ok, snap.UNIT)
        z = r.P[..., 0]
        self.assertLess(r.ok[(z > 70) & (z < 90)].mean(), 0.05)
        self.assertGreater(r.ok[(z < 50) | (z > 110)].mean(), 0.85)

    def test_input_holes_stay_holes(self):
        V, face = scroll()
        P, ok = flat(face)
        ok[5:7, 6:9] = False
        r = snap.snap(reader(V), np.where(ok[..., None], P, 0), ok, snap.UNIT)
        f = (r.ok.shape[0] - 1) // (ok.shape[0] - 1)
        self.assertFalse(r.ok[5 * f:6 * f + 1, 6 * f:8 * f + 1].any())

    def test_numpy_kernel_equals_the_compiled_one(self):
        if kernel._load() is None:
            self.skipTest("no compiler")
        g = np.random.default_rng(1)
        U, ok, X = g.random((40, 31, 25)).astype(np.float32), g.random((40, 31)) > 0.1, g.random((500, 3)).astype(np.float32) * 22 - 1
        V = g.integers(0, 255, (20, 21, 19)).astype(np.uint8)
        a, sa = kernel.solve(U, *snap.ties(ok), [0, 0.1, 0.3], 5), kernel.sample(V, X)
        lib, kernel._lib = kernel._lib, None
        try:
            b, sb = kernel.solve(U, *snap.ties(ok), [0, 0.1, 0.3], 5), kernel.sample(V, X)
        finally:
            kernel._lib = lib
        self.assertTrue((a[0] == b[0]).all())
        self.assertLess(np.abs(a[1] - b[1]).max(), 1e-2)
        self.assertLess(np.abs(sa - sb).max(), 1e-2)

    def test_download_cut_short_is_retried(self):
        body, seen = b"x" * 1000, []

        class H(http.server.BaseHTTPRequestHandler):
            def do_GET(self):
                seen.append(1)
                self.send_response(200)
                self.send_header("Content-Length", "1000")
                self.end_headers()
                self.wfile.write(body[:100] if len(seen) == 1 else body)

            def log_message(self, *a):
                pass
        s = http.server.HTTPServer(("127.0.0.1", 0), H)
        threading.Thread(target=s.serve_forever, daemon=True).start()
        try:
            self.assertEqual(vcio._http(f"http://127.0.0.1:{s.server_port}/c"), body)
        finally:
            s.shutdown()
            s.server_close()
        self.assertEqual(len(seen), 2)

    def test_command_line(self):
        V, face = scroll()
        P, ok = flat(face)
        with tempfile.TemporaryDirectory() as d:
            for lv in (0, 1):                                 # level 0 is a fake 4.7 um scan, level 1 the 9.4 um one that must be picked
                os.makedirs(f"{d}/v-4.7um-x.zarr/{lv}")
                A = V if lv else V.repeat(2, 0).repeat(2, 1).repeat(2, 2)
                c = 64
                with open(f"{d}/v-4.7um-x.zarr/{lv}/.zarray", "w") as f:
                    json.dump(dict(zarr_format=2, shape=A.shape, chunks=[c] * 3, dtype="|u1", compressor=None, fill_value=0, order="C", filters=None, dimension_separator="/"), f)
                for i in np.ndindex(*[-(-s // c) for s in A.shape]):
                    b = A[tuple(slice(k * c, k * c + c) for k in i)]
                    p = f"{d}/v-4.7um-x.zarr/{lv}/{i[0]}/{i[1]}"
                    os.makedirs(p, exist_ok=True)
                    np.pad(b, [(0, c - s) for s in b.shape]).tofile(f"{p}/{i[2]}")
            vcio.write_tifxyz(f"{d}/in", (P + 0.5) * 2 - 0.5, ok, 20, {}, {})
            snap.main([f"{d}/in", f"{d}/v-4.7um-x.zarr", f"{d}/out"])
            Q, good, meta = vcio.read_tifxyz(f"{d}/out")
            self.assertEqual(meta["snap"]["level"], 1)
            Q = ((Q + 0.5) / 2 - 0.5)[good]
            self.assertLess(np.median(np.abs(Q[:, 2] - face(Q[:, 0], Q[:, 1]) - snap.Params.depth)), 0.6)
            self.assertTrue(os.path.isfile(f"{d}/out/confidence.tif"))


if __name__ == "__main__":
    unittest.main()
