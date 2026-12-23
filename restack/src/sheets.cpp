// Sheet fragments from a binary surface prediction.
//
//   voxels -> surfels (geodesic discs) -> relations between surfels -> mutex merge -> fragments
//
// Relations are of two kinds:  "same sheet" (two touching, parallel, coplanar surfels) and
// "next sheet" (first surfel hit when walking along the normal through empty space).
// Two surfels that see each other as "next sheet" can never end up in one fragment, which is
// what keeps fragments pure without a learned model.  Same method as ../sheets, trimmed to
// what restack needs and returning the relations themselves.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <unordered_set>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace {
using u32 = uint32_t; using u64 = uint64_t;

struct Surfel { float c[3], n[3], thick, elong; int count; };
struct Same  { int a, b, contact; float w; };          // a, b lie on one sheet
struct Next  { int a, b, dir; float gap, w; };         // b is the next sheet from a, dir = +1/-1 along n[a]

struct Result { std::vector<Surfel> s; std::vector<Same> same; std::vector<Next> next; std::vector<int> label; std::vector<int8_t> sign; std::vector<int> comp; };

void eig3(double A[3][3], double w[3], double V[3][3]) {         // Jacobi
    for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) V[i][j] = i == j;
    for (int sweep = 0; sweep < 12; sweep++) {
        if (std::fabs(A[0][1]) + std::fabs(A[0][2]) + std::fabs(A[1][2]) < 1e-9) break;
        for (int p = 0; p < 2; p++) for (int q = p + 1; q < 3; q++) {
            if (std::fabs(A[p][q]) < 1e-12) continue;
            double t = (A[q][q] - A[p][p]) / (2 * A[p][q]), x = (t >= 0 ? 1 : -1) / (std::fabs(t) + std::sqrt(t * t + 1)), c = 1 / std::sqrt(x * x + 1), s = x * c;
            for (int k = 0; k < 3; k++) { double a = A[k][p], b = A[k][q]; A[k][p] = c * a - s * b; A[k][q] = s * a + c * b; }
            for (int k = 0; k < 3; k++) { double a = A[p][k], b = A[q][k]; A[p][k] = c * a - s * b; A[q][k] = s * a + c * b; }
            for (int k = 0; k < 3; k++) { double a = V[k][p], b = V[k][q]; V[k][p] = c * a - s * b; V[k][q] = s * a + c * b; }
        }
    }
    for (int i = 0; i < 3; i++) w[i] = A[i][i];
}

// foreground voxels as a bitset with rank, so per-voxel labels cost memory only where there is papyrus
struct Grid {
    int nz, ny, nx; std::vector<u64> bits; std::vector<u32> rank; size_t nfg;
    Grid(const uint8_t* packed, int z, int y, int x) : nz(z), ny(y), nx(x), bits(((size_t)z * y * x + 63) / 64 + 1), rank(bits.size() + 1) {
        std::memcpy(bits.data(), packed, ((size_t)nz * ny * nx + 7) / 8);            // numpy.packbits(bitorder='little')
        for (size_t w = 0; w < bits.size(); w++) rank[w + 1] = rank[w] + __builtin_popcountll(bits[w]);
        nfg = rank[bits.size()];
    }
    size_t at(int z, int y, int x) const { return ((size_t)z * ny + y) * nx + x; }
    bool on(size_t i) const { return bits[i >> 6] >> (i & 63) & 1; }
    u32 index(size_t i) const { return rank[i >> 6] + __builtin_popcountll(bits[i >> 6] & ((1ull << (i & 63)) - 1)); }
    // f(voxel, foreground index, z, y, x) for the foreground of slices [za, zb), raster order
    template <class Fn> void each(int za, int zb, Fn f) const {
        size_t a = at(za, 0, 0), b = at(zb, 0, 0); if (a >= b) return; u32 k = index(a); size_t plane = (size_t)ny * nx;
        for (size_t w = a >> 6; w <= (b - 1) >> 6; w++) { u64 v = bits[w]; if (w == a >> 6) v &= ~0ull << (a & 63); if (w == b >> 6) v &= (1ull << (b & 63)) - 1;
            while (v) { size_t i = (w << 6) + __builtin_ctzll(v); v &= v - 1; size_t r = i % plane; f(i, k++, (int)(i / plane), (int)(r / nx), (int)(r % nx)); } }
    }
};

struct Parity {                                                  // union-find with a sign, for consistent normals
    std::vector<int> pa; std::vector<int8_t> pr;
    explicit Parity(int n) : pa(n), pr(n, 0) { for (int i = 0; i < n; i++) pa[i] = i; }
    int find(int x, int& p) {
        int r = x; p = 0; while (pa[r] != r) { p ^= pr[r]; r = pa[r]; }
        int q = p; while (x != r) { int up = pa[x], np = q ^ pr[x]; pa[x] = r; pr[x] = q; q = np; x = up; }
        return r;
    }
};

Result* extract(const uint8_t* packed, int nz, int ny, int nx, int R, float reach) {
    const float thick_max = 1.7f, dot_min = 0.75f, offset_max = 3.f; const int merge_support = 2, small = 12;
    Grid g(packed, nz, ny, nx); auto* out = new Result; auto& S = out->s;
    static const int dz[6] = {0,0,0,0,1,-1}, dy[6] = {0,0,1,-1,0,0}, dx[6] = {1,-1,0,0,0,0};
    const long step[6] = {1, -1, (long)nx, -(long)nx, (long)ny * nx, -(long)ny * nx};
    auto inside = [&](int z, int y, int x, int d) { z += dz[d]; y += dy[d]; x += dx[d]; return z >= 0 && z < nz && y >= 0 && y < ny && x >= 0 && x < nx; };

    // 1. seeds: raster scan, every seed covers the voxels within R steps on the foreground
    std::vector<size_t> seed;
    { std::vector<uint8_t> cov(g.nfg); int W = 2 * R + 3, H = R + 1, stamp = 0; std::vector<int> vis((size_t)W * W * W);
      struct Q { short z, y, x, d; }; std::vector<Q> q;
      g.each(0, nz, [&](size_t i, u32 f, int z, int y, int x) { if (cov[f]) return;
          seed.push_back(i); cov[f] = 1; stamp++; q.clear(); q.push_back({0,0,0,0}); vis[(H * W + H) * W + H] = stamp;
          for (size_t h = 0; h < q.size(); h++) { Q c = q[h]; if (c.d >= R) continue;
              for (int d = 0; d < 6; d++) { if (!inside(z + c.z, y + c.y, x + c.x, d)) continue;
                  int a = c.z + dz[d], b = c.y + dy[d], e = c.x + dx[d]; size_t j = g.at(z + a, y + b, x + e); if (!g.on(j)) continue;
                  int& v = vis[((a + H) * W + b + H) * W + e + H]; if (v == stamp) continue; v = stamp; cov[g.index(j)] = 1; q.push_back({(short)a,(short)b,(short)e,(short)(c.d + 1)}); } } }); }
    int T = (int)seed.size(); std::vector<int> L(g.nfg, 0);
    // 2. nearest seed for every voxel (geodesic Voronoi)
    { std::vector<size_t> q = seed, r; for (int k = 0; k < T; k++) L[g.index(seed[k])] = k + 1;
      while (!q.empty()) { r.clear();
          for (size_t i : q) { int l = L[g.index(i)], x = i % nx, y = (i / nx) % ny, z = i / ((size_t)ny * nx);
              for (int d = 0; d < 6; d++) if (inside(z, y, x, d)) { size_t j = i + step[d]; if (!g.on(j)) continue; int& m = L[g.index(j)]; if (!m) { m = l; r.push_back(j); } } }
          std::swap(q, r); } }
    // 3. centre, normal and thickness of every surfel
    S.resize(T);
    { std::vector<double> M((size_t)T * 10, 0);
      g.each(0, nz, [&](size_t, u32 f, int z, int y, int x) {
          double* k = &M[(size_t)(L[f] - 1) * 10], v[3] = {(double)z, (double)y, (double)x}; k[9]++; for (int a = 0; a < 3; a++) k[a] += v[a];
          k[3] += v[0]*v[0]; k[4] += v[0]*v[1]; k[5] += v[0]*v[2]; k[6] += v[1]*v[1]; k[7] += v[1]*v[2]; k[8] += v[2]*v[2]; });
      for (int i = 0; i < T; i++) { double* k = &M[(size_t)i * 10], n = k[9], c[3] = {k[0]/n, k[1]/n, k[2]/n}, w[3], V[3][3];
          double A[3][3] = {{k[3]/n-c[0]*c[0], k[4]/n-c[0]*c[1], k[5]/n-c[0]*c[2]}, {0, k[6]/n-c[1]*c[1], k[7]/n-c[1]*c[2]}, {0, 0, k[8]/n-c[2]*c[2]}}; A[1][0]=A[0][1]; A[2][0]=A[0][2]; A[2][1]=A[1][2];
          eig3(A, w, V); int m = 0; for (int a = 1; a < 3; a++) if (w[a] < w[m]) m = a; double mid = 1e9; for (int a = 0; a < 3; a++) if (a != m) mid = std::min(mid, w[a]);
          Surfel& s = S[i]; s.count = (int)n; s.thick = std::sqrt(std::max(0., w[m])); s.elong = std::sqrt(std::max(0., mid)); for (int a = 0; a < 3; a++) { s.c[a] = c[a]; s.n[a] = V[a][m]; } } }
    auto good = [&](int i) { const Surfel& s = S[i]; return s.count >= 20 && s.thick < thick_max && s.elong > 1.2f; };
    auto id = [&](int z, int y, int x) { size_t i = g.at(z, y, x); return g.on(i) ? L[g.index(i)] - 1 : -1; };
    auto dot = [&](int a, int b) { return S[a].n[0]*S[b].n[0] + S[a].n[1]*S[b].n[1] + S[a].n[2]*S[b].n[2]; };

    // 4a. same sheet: contact, parallel, coplanar
    { std::vector<u64> key;
      #pragma omp parallel
      { std::vector<u64> k;
        #pragma omp for schedule(static) nowait
        for (int zz = 0; zz < nz; zz++) g.each(zz, zz + 1, [&](size_t, u32 f, int z, int y, int x) { int i = L[f] - 1;
            int j; if (z + 1 < nz && (j = id(z + 1, y, x)) >= 0 && j != i) k.push_back((u64)std::min(i, j) << 32 | std::max(i, j));
            if (y + 1 < ny && (j = id(z, y + 1, x)) >= 0 && j != i) k.push_back((u64)std::min(i, j) << 32 | std::max(i, j));
            if (x + 1 < nx && (j = id(z, y, x + 1)) >= 0 && j != i) k.push_back((u64)std::min(i, j) << 32 | std::max(i, j)); });
        #pragma omp critical
        key.insert(key.end(), k.begin(), k.end()); }
      std::sort(key.begin(), key.end());
      for (size_t i = 0; i < key.size();) { size_t e = i; while (e < key.size() && key[e] == key[i]) e++;
          int a = key[i] >> 32, b = (u32)key[i], c = (int)(e - i); i = e; if (c < 4 || !good(a) || !good(b)) continue;
          float da = 0, db = 0, dn = std::fabs(dot(a, b)); for (int k = 0; k < 3; k++) { float d = S[b].c[k] - S[a].c[k]; da += d * S[a].n[k]; db += d * S[b].n[k]; }
          float o = std::max(std::fabs(da), std::fabs(db)); if (dn < dot_min || o > offset_max) continue;
          out->same.push_back({a, b, c, dn - 0.12f * o + 0.3f * std::min(1.f, c / 24.f) - 0.2f * std::max(S[a].thick, S[b].thick)}); } }
    // 4b. next sheet: five parallel rays along the normal, first hit after at least two empty steps
    #pragma omp parallel
    { std::vector<Next> l;
      #pragma omp for schedule(dynamic, 4096)
      for (int i = 0; i < T; i++) { if (!good(i)) continue; const Surfel& a = S[i]; float u[3] = {0,0,0}, v[3]; int m = std::fabs(a.n[0]) < 0.6f ? 0 : 1; u[m] = 1; float d = a.n[m], q = 0;
          for (int k = 0; k < 3; k++) { u[k] -= d * a.n[k]; q += u[k] * u[k]; } for (int k = 0; k < 3; k++) u[k] /= std::sqrt(q);
          v[0] = a.n[1]*u[2]-a.n[2]*u[1]; v[1] = a.n[2]*u[0]-a.n[0]*u[2]; v[2] = a.n[0]*u[1]-a.n[1]*u[0]; size_t b0 = l.size();
          for (int o = 0; o < 5; o++) { float ou = o == 1 ? 3 : o == 2 ? -3 : 0, ov = o == 3 ? 3 : o == 4 ? -3 : 0;
              for (int s = -1; s <= 1; s += 2) { int empty = 0; for (float t = 1; t < reach; t += 0.5f) { int p[3], lim[3] = {nz, ny, nx}; bool in = true;
                  for (int k = 0; k < 3; k++) { p[k] = (int)std::lrint(a.c[k] + s * t * a.n[k] + ou * u[k] + ov * v[k]); if (p[k] < 0 || p[k] >= lim[k]) in = false; } if (!in) break;
                  int j = id(p[0], p[1], p[2]); if (j < 0) { empty++; continue; }
                  if (empty >= 2 && t > 3) { if (j != i && good(j) && std::fabs(dot(i, j)) > dot_min) l.push_back({i, j, s, t, 1}); break; } empty = 0; } } }
          std::sort(l.begin() + b0, l.end(), [](const Next& x, const Next& y) { return x.b != y.b ? x.b < y.b : x.dir < y.dir; }); size_t w = b0;
          for (size_t k = b0; k < l.size();) { size_t e = k; Next x = l[k]; x.gap = 0; while (e < l.size() && l[e].b == x.b && l[e].dir == x.dir) x.gap += l[e++].gap; x.w = (e - k) / 5.f; x.gap /= (e - k); l[w++] = x; k = e; } l.resize(w); }
      #pragma omp critical
      out->next.insert(out->next.end(), l.begin(), l.end()); }
    std::sort(out->next.begin(), out->next.end(), [](const Next& x, const Next& y) { return x.a != y.a ? x.a < y.a : x.b != y.b ? x.b < y.b : x.dir < y.dir; });
    // 5. one orientation per connected component, most parallel pairs first
    { struct O { float w; int a, b; int8_t s; }; std::vector<O> v; auto add = [&](int a, int b) { float d = dot(a, b); v.push_back({std::fabs(d), a, b, (int8_t)(d < 0)}); };
      for (auto& e : out->same) add(e.a, e.b); for (auto& e : out->next) add(e.a, e.b); std::sort(v.begin(), v.end(), [](const O& x, const O& y) { return x.w != y.w ? x.w > y.w : x.a != y.a ? x.a < y.a : x.b < y.b; });
      Parity u(T); int p, q; for (auto& o : v) { int a = u.find(o.a, p), b = u.find(o.b, q); if (a != b) { u.pa[b] = a; u.pr[b] = p ^ q ^ o.s; } }
      out->sign.resize(T); out->comp.resize(T); for (int i = 0; i < T; i++) { out->comp[i] = u.find(i, p); out->sign[i] = p ? -1 : 1; } }
    // 6. mutex merge, strongest link first; links closed by >= 2 common neighbours go before the rest
    { auto e = out->same; std::sort(e.begin(), e.end(), [](const Same& x, const Same& y) { return x.w != y.w ? x.w > y.w : x.a != y.a ? x.a < y.a : x.b < y.b; });
      std::vector<std::vector<int>> nb(T); for (auto& x : e) { nb[x.a].push_back(x.b); nb[x.b].push_back(x.a); } for (auto& v : nb) std::sort(v.begin(), v.end()); std::vector<int> sup(e.size());
      #pragma omp parallel for schedule(dynamic, 1024)
      for (size_t i = 0; i < e.size(); i++) { int c = 0; for (int x : nb[e[i].a]) c += std::binary_search(nb[e[i].b].begin(), nb[e[i].b].end(), x); sup[i] = c; }
      std::vector<int> pa(T), size(T, 1); for (int i = 0; i < T; i++) pa[i] = i; auto find = [&](int x) { while (pa[x] != x) x = pa[x] = pa[pa[x]]; return x; };
      std::vector<std::unordered_set<int>> mutex(T); for (auto& s : out->next) { mutex[s.a].insert(s.b); mutex[s.b].insert(s.a); }
      for (int stage = 1; stage <= 2; stage++) for (size_t i = 0; i < e.size(); i++) { int a = find(e[i].a), b = find(e[i].b); if (a == b) continue;
          if (stage == 1 ? sup[i] < merge_support : std::min(size[a], size[b]) > small) continue; if (mutex[a].count(b)) continue;
          if (mutex[a].size() < mutex[b].size()) std::swap(a, b); pa[b] = a; size[a] += size[b]; for (int m : mutex[b]) { mutex[m].erase(b); mutex[m].insert(a); mutex[a].insert(m); } std::unordered_set<int>().swap(mutex[b]); }
      out->label.resize(T); for (int i = 0; i < T; i++) out->label[i] = good(i) ? find(i) : -1; }
    return out;
}
}  // namespace

extern "C" {
void* sheets_run(const uint8_t* packed, int nz, int ny, int nx, int R, float reach) { return extract(packed, nz, ny, nx, R, reach); }
void sheets_size(void* h, int64_t* n) { auto* r = (Result*)h; n[0] = r->s.size(); n[1] = r->same.size(); n[2] = r->next.size(); }
// surfels: n x 9 float (centre zyx, oriented normal zyx, thickness, voxels, 0); ids: n x 2 int (fragment, orientation component)
// same: m x 3 int (a, b, contact) + weight; next: k x 2 int (inner -> outer along the oriented normal) + (gap, weight)
void sheets_copy(void* h, float* s, int32_t* ids, int32_t* same, float* same_w, int32_t* next, float* next_gw) {
    auto* r = (Result*)h;
    for (size_t i = 0; i < r->s.size(); i++) { auto& x = r->s[i]; float g = r->sign[i], v[9] = {x.c[0], x.c[1], x.c[2], x.n[0]*g, x.n[1]*g, x.n[2]*g, x.thick, (float)x.count, 0}; std::memcpy(s + 9 * i, v, sizeof v); ids[2*i] = r->label[i]; ids[2*i+1] = r->comp[i]; }
    for (size_t i = 0; i < r->same.size(); i++) { auto& e = r->same[i]; same[3*i] = e.a; same[3*i+1] = e.b; same[3*i+2] = e.contact; same_w[i] = e.w; }
    for (size_t i = 0; i < r->next.size(); i++) { auto& e = r->next[i]; bool up = e.dir * r->sign[e.a] > 0; next[2*i] = up ? e.a : e.b; next[2*i+1] = up ? e.b : e.a; next_gw[2*i] = e.gap; next_gw[2*i+1] = e.w; }
}
void sheets_free(void* h) { delete (Result*)h; }
}
