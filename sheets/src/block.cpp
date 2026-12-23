// Stage 1. One block of the binary surface prediction -> surfels -> atoms, plus the evidence between atoms.
// Runs on one thread and depends only on the voxels of the block and of a one-tile halo.
#include "common.h"
#include <array>
#include <unordered_set>
#ifdef __GLIBC__
#include <malloc.h>
static const int memory_goes_back = mallopt(M_MMAP_THRESHOLD, 4 << 20);   // otherwise freed arrays pile up, one heap per thread
#endif
using namespace std;

namespace {

struct Params { int radius, cap, small, sup; float tmax, dmin, omax, reach; };

struct Frame { float c[3], n[3], th, el; u32 cnt; bool good; };

// eigenvectors of a symmetric 3x3 matrix, Jacobi rotations
void eig3(double A[3][3], double w[3], double V[3][3]) {
    for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) V[i][j] = i == j;
    for (int s = 0; s < 16; s++) {
        if (fabs(A[0][1]) + fabs(A[0][2]) + fabs(A[1][2]) < 1e-10) break;
        for (int p = 0; p < 2; p++) for (int q = p + 1; q < 3; q++) {
            if (fabs(A[p][q]) < 1e-13) continue;
            double t = (A[q][q] - A[p][p]) / (2 * A[p][q]); t = (t >= 0 ? 1 : -1) / (fabs(t) + sqrt(t * t + 1));
            double c = 1 / sqrt(t * t + 1), z = t * c;
            for (int k = 0; k < 3; k++) { double a = A[k][p], b = A[k][q]; A[k][p] = c * a - z * b; A[k][q] = z * a + c * b; }
            for (int k = 0; k < 3; k++) { double a = A[p][k], b = A[q][k]; A[p][k] = c * a - z * b; A[q][k] = z * a + c * b; }
            for (int k = 0; k < 3; k++) { double a = V[k][p], b = V[k][q]; V[k][p] = c * a - z * b; V[k][q] = z * a + c * b; }
        }
    }
    for (int i = 0; i < 3; i++) w[i] = A[i][i];
}

struct Volume {   // bit volume with fast "which surfel owns this voxel"
    int Z, Y, X, wx; const u64* bits; vector<u32> rank, lab;
    size_t word(int z, int y, int x) const { return ((size_t)z * Y + y) * wx + (x >> 6); }
    int surfel(int z, int y, int x) const {   // -1 for air
        size_t w = word(z, y, x); u64 b = bits[w], m = 1ull << (x & 63);
        return b & m ? (int)lab[rank[w] + __builtin_popcountll(b & (m - 1))] : -1;
    }
};

// A tile and a margin around it as plain arrays, so that the flood fills run in cache.
// Greedy cover: the first voxel that no seed reaches within R steps becomes a seed. Its flood takes over the voxels that
// it reaches in fewer steps than their seed so far, and stops elsewhere, so one pass gives both the cover and the nearest seeds.
struct Window {
    static constexpr u8 FREE = 255; int R, P; size_t N; vector<u8> dist; vector<u32> lab; vector<int> q, r; int D[6];
    Window(int R_) : R(R_), P(TILE + 2 * R_ + 2), N((size_t)P * P * P), dist(N), lab(N) { int d[6] = {1, -1, P, -P, P * P, -P * P}; memcpy(D, d, sizeof D); }
    int at(int z, int y, int x) const { return ((z + R + 1) * P + y + R + 1) * P + x + R + 1; }   // tile coordinates, -R .. TILE+R
    template <class F> void each(const Volume& V, int a, int b, int c, F f) const {   // f(window index, voxel number)
        for (int z = max(-R, -a); z < min(TILE + R, V.Z - a); z++) for (int y = max(-R, -b); y < min(TILE + R, V.Y - b); y++) for (int k = max(-1, -(c >> 6)); k <= 1 && (c >> 6) + k < V.wx; k++) {
            size_t w = V.word(a + z, b + y, c + k * 64); u64 v = V.bits[w]; if (!v) continue; u32 n = V.rank[w]; int i = at(z, y, k * 64);
            if (k < 0) { n += __builtin_popcountll(v & ((1ull << (64 - R)) - 1)); v &= ~0ull << (64 - R); } else if (k > 0) v &= (1ull << R) - 1;
            for (; v; v &= v - 1) f(i + __builtin_ctzll(v), n++);
        }
    }
    void run(Volume& V, vector<u8>& far, int a, int b, int c, vector<array<int, 3>>& seed) {
        fill(dist.begin(), dist.end(), 0); each(V, a, b, c, [&](int i, u32 n) { dist[i] = far[n]; lab[i] = V.lab[n]; });
        for (int z = 0; z < TILE; z++) for (int y = 0; y < TILE; y++) for (int x = 0, i = at(z, y, 0); x < TILE; x++, i++) {
            if (dist[i] != FREE) continue; u32 id = seed.size(); seed.push_back({a + z, b + y, c + x}); dist[i] = 0; lab[i] = id; q.assign(1, i); dist[i] = 1;
            for (int d = 2; d <= R + 1 && !q.empty(); d++) { r.clear(); for (int j : q) for (int k : D) { int m = j + k; if (dist[m] > d) { dist[m] = d; lab[m] = id; r.push_back(m); } } swap(q, r); }   // air is 0: never entered
        }
        each(V, a, b, c, [&](int i, u32 n) { far[n] = dist[i]; V.lab[n] = lab[i]; });
    }
};

struct Same { float w; u32 a, b; float c; };
struct Hit { u32 a, b; float gap, w; i8 side; };

struct Uf {   // union-find with parity: keeps the relative orientation of the normals
    vector<u32> p; vector<u8> s;
    Uf(size_t n) : p(n), s(n, 0) { for (size_t i = 0; i < n; i++) p[i] = i; }
    u32 find(u32 x, int& par) {
        u32 r = x; int q = 0; while (p[r] != r) { q ^= s[r]; r = p[r]; }
        par = q; while (p[x] != r && x != r) { u32 n = p[x]; int k = q ^ s[x]; p[x] = r; s[x] = q; q = k; x = n; }
        return r;
    }
};

float dot(const float* a, const float* b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

void run_block(const u64* bits, const i32* tiles, const i32* origin, const Params& P, const string& out) {
    Volume V; V.Z = tiles[0] * TILE; V.Y = tiles[1] * TILE; V.X = tiles[2] * TILE; V.wx = tiles[2]; V.bits = bits;
    const int Z = V.Z, Y = V.Y, X = V.X; const size_t W = (size_t)Z * Y * V.wx;
    V.rank.resize(W + 1); u64 total = 0; for (size_t w = 0; w < W; w++) { V.rank[w] = total; total += __builtin_popcountll(bits[w]); }
    V.lab.assign(total, 0);

    // --- surfels
    vector<Frame> fr; {
        vector<array<int, 3>> org; { Window win(P.radius); vector<u8> far(total, Window::FREE);
            for (int a = 0; a < Z; a += TILE) for (int b = 0; b < Y; b += TILE) for (int c = 0; c < X; c += TILE) {
                u64 any = 0; for (int z = 0; z < TILE; z++) for (int y = 0; y < TILE; y++) any |= bits[V.word(a + z, b + y, c)]; if (any) win.run(V, far, a, b, c, org);
            } }
        const u32 S = org.size(); vector<double> m((size_t)S * 10, 0); fr.resize(S); u32 f = 0;
        for (int z = 0; z < Z; z++) for (int y = 0; y < Y; y++) for (int c = 0; c < V.wx; c++) for (u64 w = bits[V.word(z, y, c * 64)]; w; w &= w - 1) {
            u32 i = V.lab[f++]; double* k = &m[(size_t)i * 10], g[3] = {(double)z - org[i][0], (double)y - org[i][1], (double)c * 64 + __builtin_ctzll(w) - org[i][2]};
            k[9]++; k[0] += g[0]; k[1] += g[1]; k[2] += g[2]; k[3] += g[0] * g[0]; k[4] += g[0] * g[1]; k[5] += g[0] * g[2]; k[6] += g[1] * g[1]; k[7] += g[1] * g[2]; k[8] += g[2] * g[2];
        }
        for (u32 l = 0; l < S; l++) {   // plane through the voxels of the surfel
            double* k = &m[(size_t)l * 10]; double q = max(1., k[9]), g[3] = {k[0] / q, k[1] / q, k[2] / q}, w[3], E[3][3];
            double A[3][3] = {{k[3] / q - g[0] * g[0], k[4] / q - g[0] * g[1], k[5] / q - g[0] * g[2]}, {0, k[6] / q - g[1] * g[1], k[7] / q - g[1] * g[2]}, {0, 0, k[8] / q - g[2] * g[2]}};
            A[1][0] = A[0][1]; A[2][0] = A[0][2]; A[2][1] = A[1][2]; eig3(A, w, E);
            int i = 0; for (int j = 1; j < 3; j++) if (w[j] < w[i]) i = j; double mid = 1e9; for (int j = 0; j < 3; j++) if (j != i) mid = min(mid, w[j]);
            Frame& r = fr[l]; r.cnt = k[9]; r.th = sqrt(max(0., w[i])); r.el = sqrt(max(0., mid)); r.good = r.cnt >= 20 && r.th < P.tmax && r.el > 1.2;
            for (int j = 0; j < 3; j++) { r.n[j] = E[j][i]; r.c[j] = g[j] + org[l][j]; }
        }
    }
    const u32 S = fr.size(); vector<u8> isCore(S); u32 coreVox = 0; const float hi[3] = {(float)(Z - TILE), (float)(Y - TILE), (float)(X - TILE)};
    for (u32 i = 0; i < S; i++) { auto* c = fr[i].c; isCore[i] = c[0] >= TILE && c[1] >= TILE && c[2] >= TILE && c[0] < hi[0] && c[1] < hi[1] && c[2] < hi[2]; if (isCore[i]) coreVox += fr[i].cnt; }

    // --- "same sheet": two surfels touch, are parallel and in one plane
    vector<Same> same; { struct Touch { u64 k; u32 n; }; vector<u64> k; vector<Touch> all, sum; k.reserve(5u << 20); {
        auto fold = [&] {   // sorted runs are counted as they come: the raw list would not fit
            sort(k.begin(), k.end()); sum.clear(); sum.reserve(all.size() + k.size() / 16); size_t j = 0;
            for (size_t i = 0; i < k.size();) { size_t e = i; while (e < k.size() && k[e] == k[i]) e++; while (j < all.size() && all[j].k < k[i]) sum.push_back(all[j++]); if (j < all.size() && all[j].k == k[i]) { sum.push_back({k[i], all[j++].n + (u32)(e - i)}); } else sum.push_back({k[i], (u32)(e - i)}); i = e; }
            sum.insert(sum.end(), all.begin() + j, all.end()); all.swap(sum); k.clear();
        };
        auto touch = [&](u32 i, u32 j) { if (i != j) k.push_back((u64)min(i, j) << 32 | max(i, j)); };
        for (int z = 0; z < Z; z++) for (int y = 0; y < Y; y++) {
            for (int c = 0; c < V.wx; c++) {
                const size_t wi = V.word(z, y, c * 64); const u64 w = bits[wi]; if (!w) continue; const u32 f = V.rank[wi]; const u32* L = V.lab.data();
                for (u64 m = w & (w >> 1 | (c + 1 < V.wx ? bits[wi + 1] << 63 : 0)); m; m &= m - 1) { u32 i = f + __builtin_popcountll(w & ((m & -m) - 1)); touch(L[i], L[i + 1]); }   // x + 1 is the next voxel in the list
                for (size_t up : {y + 1 < Y ? wi + V.wx : wi, z + 1 < Z ? wi + (size_t)Y * V.wx : wi}) {
                    if (up == wi) continue; const u64 v = bits[up]; const u32 g = V.rank[up]; for (u64 m = w & v; m; m &= m - 1) { u64 q = (m & -m) - 1; touch(L[f + __builtin_popcountll(w & q)], L[g + __builtin_popcountll(v & q)]); }
                }
            }
            if (k.size() > (4u << 20)) fold();
        }
        fold(); vector<Touch>().swap(sum); vector<u64>().swap(k);
        for (auto& t : all) {
            u32 a = t.k >> 32, b = (u32)t.k; float c = t.n;
            auto &A = fr[a], &B = fr[b]; if (!A.good || !B.good || c < 4) continue;
            float d[3] = {B.c[0] - A.c[0], B.c[1] - A.c[1], B.c[2] - A.c[2]}, dn = fabs(dot(A.n, B.n)), o = max(fabs(dot(d, A.n)), fabs(dot(d, B.n)));
            if (dn < P.dmin || o > P.omax) continue;
            same.push_back({dn - 0.12f * o + 0.3f * min(1.f, c / 24.f) - 0.2f * max(A.th, B.th), a, b, c});
        }
    }}
    // --- "next sheet": the first surfel met along the normal, five rays each way
    vector<Hit> hit; for (u32 i = 0; i < S; i++) {
        const Frame& a = fr[i]; if (!a.good || !isCore[i]) continue;
        float u[3] = {0, 0, 0}; int m = fabs(a.n[0]) < 0.6 ? 0 : 1; u[m] = 1; float d = a.n[m], nn = 0; for (int k = 0; k < 3; k++) { u[k] -= d * a.n[k]; nn += u[k] * u[k]; }
        nn = 1 / sqrtf(nn); for (float& k : u) k *= nn; float v[3] = {a.n[1] * u[2] - a.n[2] * u[1], a.n[2] * u[0] - a.n[0] * u[2], a.n[0] * u[1] - a.n[1] * u[0]};
        for (int s = -1; s <= 1; s += 2) {
            u32 id[5]; float g[5]; int n = 0;
            for (int o = 0; o < 5; o++) {
                float ou = o == 1 ? 3 : o == 2 ? -3 : 0, ov = o == 3 ? 3 : o == 4 ? -3 : 0; int gap = 0;
                for (float t = 1; t < P.reach; t += 0.5f) {
                    int q[3]; for (int k = 0; k < 3; k++) q[k] = lrintf(a.c[k] + s * t * a.n[k] + ou * u[k] + ov * v[k]);
                    if (q[0] < 0 || q[1] < 0 || q[2] < 0 || q[0] >= Z || q[1] >= Y || q[2] >= X) break;
                    size_t w = V.word(q[0], q[1], q[2]); if (!(bits[w] >> (q[2] & 63) & 1)) { gap++; continue; }
                    if (gap >= 2 && t > 3) {
                        u32 j = V.surfel(q[0], q[1], q[2]); if (j == i || !fr[j].good || fabs(dot(a.n, fr[j].n)) <= P.dmin) break;
                        int e = 0; while (e < n && id[e] != j) e++; if (e == n) { id[n] = j; g[n++] = 0; } g[e] += t + 1000; break;   // count in the thousands, sum of gaps below
                    }
                    gap = 0;
                }
            }
            for (int e = 0; e < n; e++) { float c = floorf(g[e] / 1000); hit.push_back({i, id[e], (g[e] - c * 1000) / c, c / 5, (i8)s}); }
        }
    }
    vector<vector<u32>> adj(S); for (auto& e : same) { adj[e.a].push_back(e.b); adj[e.b].push_back(e.a); } for (auto& v : adj) sort(v.begin(), v.end());
    float pitch = 0; {
        vector<float> all; for (auto& h : hit) all.push_back(h.gap); if (!all.empty()) { nth_element(all.begin(), all.begin() + all.size() / 2, all.end()); pitch = all[all.size() / 2]; }
    }
    // --- atoms: join the surest pairs first, never two surfels that see each other as neighbours in the stack, up to `cap` surfels
    vector<u32> ord; for (u32 k = 0; k < same.size(); k++) if (isCore[same[k].a] && isCore[same[k].b]) ord.push_back(k);
    sort(ord.begin(), ord.end(), [&](u32 x, u32 y) { return same[x].w != same[y].w ? same[x].w > same[y].w : x < y; });
    vector<u16> sup(same.size(), 0); for (u32 k : ord) { auto &x = adj[same[k].a], &y = adj[same[k].b]; size_t i = 0, j = 0; int c = 0; while (i < x.size() && j < y.size()) { if (x[i] < y[j]) i++; else if (x[i] > y[j]) j++; else c++, i++, j++; } sup[k] = c; }
    Uf uf(S); vector<u32> sz(S, 1); vector<unordered_set<u32>> mu(S); for (auto& h : hit) if (isCore[h.b]) { mu[h.a].insert(h.b); mu[h.b].insert(h.a); }
    for (int stage = 1; stage <= 2; stage++) for (u32 k : ord) {
        auto& e = same[k]; int pa, pb; u32 a = uf.find(e.a, pa), b = uf.find(e.b, pb); if (a == b || sz[a] + sz[b] > (u32)P.cap) continue;
        if (stage == 1 ? sup[k] < P.sup : min(sz[a], sz[b]) > (u32)P.small) continue; if (mu[a].count(b)) continue;
        int flip = pa ^ pb ^ (dot(fr[e.a].n, fr[e.b].n) < 0); if (mu[a].size() < mu[b].size()) swap(a, b);
        uf.p[b] = a; uf.s[b] = flip; sz[a] += sz[b]; for (u32 m : mu[b]) { mu[m].erase(b); mu[m].insert(a); mu[a].insert(m); } unordered_set<u32>().swap(mu[b]);
    }
    vector<unordered_set<u32>>().swap(mu);
    // --- number atoms in order of first surfel, store surfels grouped by atom
    vector<int> aid(S, -1); vector<u8> par(S, 0); vector<Atom> at; vector<int> no(S, -1); vector<vector<u32>> mem;
    for (u32 i = 0; i < S; i++) { if (!isCore[i] || !fr[i].good) continue; int p; u32 r = uf.find(i, p); par[i] = p; if (no[r] < 0) { no[r] = mem.size(); mem.emplace_back(); } aid[i] = no[r]; mem[no[r]].push_back(i); }
    const float off[3] = {(float)TILE, (float)TILE, (float)TILE}; vector<SurfelQ> sq; sq.reserve(S);
    for (auto& v : mem) {
        Atom A; memset(&A, 0, sizeof A); A.first = sq.size(); A.count = v.size(); double c[3] = {}, n[3] = {}, w = 0;
        for (u32 i : v) {
            auto& f = fr[i]; float ar = f.cnt / max(f.th * 3.4641f, 1.5f), s = par[i] ? -1 : 1; w += ar; SurfelQ q; q.cnt = min<u32>(f.cnt, 65535);
            for (int k = 0; k < 3; k++) { c[k] += ar * f.c[k]; n[k] += ar * s * f.n[k]; q.c[k] = lrintf((f.c[k] - off[k]) * POS_Q); q.n[k] = lrintf(s * f.n[k] * 32767); } sq.push_back(q);
        }
        A.area = w; for (int k = 0; k < 3; k++) { A.c[k] = c[k] / w - off[k] + origin[k]; A.n[k] = n[k] / w; } at.push_back(A);
    }
    // --- evidence between atoms
    vector<AtomEdge> ed; vector<CrossRel> cr; vector<AtomEdge> raw;
    auto sgn = [&](u32 a, u32 b) { return (dot(fr[a].n, fr[b].n) < 0) ^ par[a] ^ par[b] ? -1.f : 1.f; };
    auto add = [&](u32 a, u32 b, int kind, float w, float gap) {   // kind: 0 same, +-1 b on that side of surfel a
        if (isCore[a] && isCore[b]) {
            int x = aid[a], y = aid[b]; if (x == y || x < 0 || y < 0) return; float s = sgn(a, b); int k = par[a] ? -kind : kind; if (x > y) { swap(x, y); if (k) k = s > 0 ? -k : k; }
            raw.push_back({(u32)x, (u32)y, k == 0 ? w : 0, k > 0 ? w : 0, k < 0 ? w : 0, s * w, k > 0 ? w * gap : 0, k < 0 ? w * gap : 0});
        } else if (isCore[a]) {
            if (aid[a] < 0) return; CrossRel r; r.a = aid[a]; r.kind = par[a] ? -kind : kind; r.w = w; r.gap = gap; float t = sgn(a, b) * (par[b] ? -1 : 1);
            for (int k = 0; k < 3; k++) { r.c[k] = lrintf((fr[b].c[k] - TILE) * CROSS_Q); r.n[k] = lrintf(t * fr[b].n[k] * 127); } cr.push_back(r);
        }
    };
    for (auto& e : same) {   // a pair that crosses a face is seen by both blocks: each reports half of it
        float w = min(1.2f, max(0.05f, e.w)); if (isCore[e.a] && isCore[e.b]) add(e.a, e.b, 0, w, 0); else { add(e.a, e.b, 0, w / 2, 0); add(e.b, e.a, 0, w / 2, 0); }
    }
    for (auto& h : hit) add(h.a, h.b, h.side, h.w, h.gap);
    sort(raw.begin(), raw.end(), [](const AtomEdge& x, const AtomEdge& y) { return x.a != y.a ? x.a < y.a : x.b < y.b; });
    for (auto& e : raw) { if (!ed.empty() && ed.back().a == e.a && ed.back().b == e.b) { auto& l = ed.back(); l.same += e.same; l.up += e.up; l.down += e.down; l.align += e.align; l.gup += e.gup; l.gdown += e.gdown; } else ed.push_back(e); }
    BlockHead H; memset(&H, 0, sizeof H); memcpy(H.magic, "SHB4", 4); for (int k = 0; k < 3; k++) { H.origin[k] = origin[k]; H.tiles[k] = tiles[k] - 2; }
    H.surfels = sq.size(); H.atoms = at.size(); H.edges = ed.size(); H.cross = cr.size(); H.pitch = pitch; H.voxels = coreVox;
    string tmp = out + ".tmp"; { File f(tmp, "wb"); f.write(&H, 1); f.vec(at); f.vec(ed); f.vec(cr); f.vec(sq); f.close(); }
    if (rename(tmp.c_str(), out.c_str())) throw runtime_error("rename failed");
}
}  // namespace

extern "C" int sheets_block(const u64* bits, const i32* tiles, const i32* origin, const double* p, const char* out, char* err, int nerr) {
    try { Params P{(int)p[0], (int)p[1], (int)p[2], (int)p[3], (float)p[4], (float)p[5], (float)p[6], (float)p[7]}; run_block(bits, tiles, origin, P, out); return 0; }
    catch (const exception& e) { snprintf(err, nerr, "%s", e.what()); return 1; }
}
