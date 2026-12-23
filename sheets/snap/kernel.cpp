// Two kernels for sheet-snap. kernel.py builds this file on first use; without a compiler it falls back to numpy (same answer, slower).
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <thread>
#include <vector>

// Sequential tree-reweighted message passing (TRW-S, Kolmogorov 2006) on a 4-connected grid with holes.
// U[h][w][L] cost of label l; eh / ev = 1 where a cell is tied to its right / lower neighbour; pen[k] = cost of a step of k labels.
// Steps above K labels are forbidden in the messages and very expensive when the labels are read out.
template <int L>
static void trws_(const float *U, const uint8_t *eh, const uint8_t *ev, int h, int w, const float *pen, int K, int it, int32_t *lab, float *M) {
    const size_t N = (size_t)h * w;
    std::vector<float> ml(N * L), mu(N * L), mr(N * L), md(N * L);
    float b[L];
    auto msg = [&](const float *back, float *__restrict out) {
        alignas(64) float t0[L + 32];
        float *__restrict t = t0 + 16;
        for (int l = 0; l < 16; l++) t0[l] = t[L + l] = 1e30f;
        for (int l = 0; l < L; l++) out[l] = t[l] = b[l] - back[l];
        for (int k = 1; k <= K; k++) {
            const float p = pen[k], *u = t - k, *d = t + k;
            for (int l = 0; l < L; l++) { float q = std::min(u[l], d[l]) + p; out[l] = std::min(out[l], q); }
        }
        float m = 1e30f;
        for (int l = 0; l < L; l++) m = std::min(m, out[l]);
        for (int l = 0; l < L; l++) out[l] -= m;
    };
    auto belief = [&](size_t i, float g, float *B) {
        const float *u = U + i * L, *a = &ml[i * L], *q = &mu[i * L], *r = &mr[i * L], *d = &md[i * L];
        for (int l = 0; l < L; l++) B[l] = g * (u[l] + a[l] + q[l] + r[l] + d[l]);
    };
    auto right = [&](int y, int x) { return x + 1 < w && eh[(size_t)y * (w - 1) + x]; };
    auto down = [&](int y, int x) { return y + 1 < h && ev[(size_t)y * w + x]; };
    for (int t = 0; t < it; t++) {
        for (int y = 0; y < h; y++) for (int x = 0; x < w; x++) {
            const size_t i = (size_t)y * w + x; const bool r = right(y, x), d = down(y, x);
            if (!r && !d) continue;
            belief(i, .5f, b);
            if (r) msg(&mr[i * L], &ml[(i + 1) * L]);
            if (d) msg(&md[i * L], &mu[(i + w) * L]);
        }
        for (int y = h - 1; y >= 0; y--) for (int x = w - 1; x >= 0; x--) {
            const size_t i = (size_t)y * w + x; const bool l = x > 0 && right(y, x - 1), u = y > 0 && down(y - 1, x);
            if (!l && !u) continue;
            belief(i, .5f, b);
            if (l) msg(&ml[i * L], &mr[(i - 1) * L]);
            if (u) msg(&mu[i * L], &md[(i - w) * L]);
        }
    }
    for (size_t i = 0; i < N; i++) belief(i, 1.f, M + i * L);
    auto P = [&](int k) { k = std::abs(k); return k <= K ? pen[k] : 100.f + (k - K - 1); };
    for (int y = 0; y < h; y++) for (int x = 0; x < w; x++) {
        const size_t i = (size_t)y * w + x; const bool l = x > 0 && right(y, x - 1), u = y > 0 && down(y - 1, x);
        float best = 1e30f; int a = 0;
        for (int k = 0; k < L; k++) {
            float s = U[i * L + k] + mr[i * L + k] + md[i * L + k];
            if (l) s += P(k - lab[i - 1]);
            if (u) s += P(k - lab[i - w]);
            if (s < best) { best = s; a = k; }
        }
        lab[i] = a;
    }
}

extern "C" {
int trws(const float *U, const uint8_t *eh, const uint8_t *ev, int h, int w, int L, const float *pen, int K, int it, int32_t *lab, float *M) {
    if (K > 15) return 1;
    if (L == 16) trws_<16>(U, eh, ev, h, w, pen, K, it, lab, M);
    else if (L == 32) trws_<32>(U, eh, ev, h, w, pen, K, it, lab, M);
    else if (L == 48) trws_<48>(U, eh, ev, h, w, pen, K, it, lab, M);
    else if (L == 64) trws_<64>(U, eh, ev, h, w, pen, K, it, lab, M);
    else return 1;
    return 0;
}

// trilinear samples of a uint8 box at n points (z, y, x), clamped to the box
void sample(const uint8_t *V, int nz, int ny, int nx, const float *X, int64_t n, float *out, int threads) {
    const size_t s = nx, t = (size_t)ny * nx;
    auto run = [=](int64_t a, int64_t b) {
        for (int64_t i = a; i < b; i++) {
            float z = std::min(std::max(X[3 * i], 0.f), nz - 1.001f), y = std::min(std::max(X[3 * i + 1], 0.f), ny - 1.001f), x = std::min(std::max(X[3 * i + 2], 0.f), nx - 1.001f);
            const int c = (int)z, r = (int)y, q = (int)x; z -= c; y -= r; x -= q;
            const uint8_t *p = V + c * t + r * s + q;
            const float c0 = (p[0] * (1 - x) + p[1] * x) * (1 - y) + (p[s] * (1 - x) + p[s + 1] * x) * y;
            const float c1 = (p[t] * (1 - x) + p[t + 1] * x) * (1 - y) + (p[t + s] * (1 - x) + p[t + s + 1] * x) * y;
            out[i] = c0 * (1 - z) + c1 * z;
        }
    };
    std::vector<std::thread> th;
    for (int k = 1; k < threads; k++) th.emplace_back(run, n * k / threads, n * (k + 1) / threads);
    run(0, n / std::max(1, threads));
    for (auto &x : th) x.join();
}
}
