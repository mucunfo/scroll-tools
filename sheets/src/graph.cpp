// Stages 2 and 3. The whole scroll at once: every atom gets a winding number, and sheets are read off it.
//
// Each contact between two atoms is a vote for the integer winding offset between them: "they touch and line up" votes
// for 0, "b is the next surface along a's normal" votes for +-1 (corrected by the turn around the scroll axis). The
// answer is the set of winding numbers that contradicts the fewest votes (weighted L1), so a decision about two large
// pieces rests on their whole common area and not on one bridge between two windings.
//
// To fit a whole scroll in memory the solve walks up the scroll, one layer of blocks at a time: each step solves a layer
// together with the one above it, with everything below already decided and held as one rigid piece, and keeps the lower layer.
//
// The answer is then checked by solving again with disturbed evidence. A contact that does not hold in every rerun hinges on
// a few votes, and the sheet is cut there. Nothing depends on the number of threads.
#include "graph.h"
#include "mincut.h"
#include <array>
#include <atomic>
#include <functional>
#include <map>
#include <mutex>
#include <numeric>
#include <queue>
#include <thread>
using namespace std;

static void parallel(size_t n, int threads, const function<void(size_t)>& f) {
    atomic<size_t> next{0}; string err; mutex m; vector<thread> t;
    auto run = [&] { for (size_t i; (i = next++) < n;) try { f(i); } catch (const exception& e) { lock_guard<mutex> l(m); err = e.what(); next = n; } };
    for (int k = 1; k < threads; k++) t.emplace_back(run); run(); for (auto& x : t) x.join(); if (!err.empty()) throw runtime_error(err);
}
static vector<string> lines(const char* p) { vector<string> f; string l; for (; *p; p++) if (*p == '\n') { if (!l.empty()) f.push_back(l); l.clear(); } else l += *p; if (!l.empty()) f.push_back(l); return f; }

void BlockSet::open(const vector<string>& paths) {
    file = paths; head.resize(file.size()); base.assign(file.size() + 1, 0); vector<double> pt;
    for (size_t b = 0; b < file.size(); b++) { File f(file[b], "rb"); f.read(&head[b], 1); if (memcmp(head[b].magic, "SHB4", 4)) throw runtime_error("bad block file " + file[b]); base[b + 1] = base[b] + head[b].atoms; if (head[b].atoms > 50) pt.push_back(head[b].pitch); }
    if (pt.size()) { nth_element(pt.begin(), pt.begin() + pt.size() / 2, pt.end()); pitch = pt[pt.size() / 2]; }
}
void BlockSet::atoms(size_t b, vector<Atom>& a) const { File f(file[b], "rb"); f.seek(sizeof(BlockHead)); f.rvec(a, head[b].atoms); }

// ---------------------------------------------------------------------------------------------------------------------
// Stage 2: evidence that crosses block faces is matched to the atoms of the neighbour blocks. One file per block.
namespace {
struct Neighbour {   // surfels of one block in a hash grid, to answer "which atom of yours is at this place?"
    static constexpr int C = 16; int n[3]; vector<u32> head, atom; vector<SurfelQ> s; vector<Atom> at;
    Neighbour(const string& path, const BlockHead& h) {
        File f(path, "rb"); f.seek(sizeof(BlockHead)); f.rvec(at, h.atoms); f.seek(sizeof(BlockHead) + (long long)h.atoms * sizeof(Atom) + (long long)h.edges * sizeof(AtomEdge) + (long long)h.cross * sizeof(CrossRel)); vector<SurfelQ> q; f.rvec(q, h.surfels);
        for (int k = 0; k < 3; k++) n[k] = h.tiles[k] * TILE / C; vector<u32> own(q.size()); for (u32 a = 0; a < at.size(); a++) for (u32 i = 0; i < at[a].count; i++) own[at[a].first + i] = a;
        head.assign((size_t)n[0] * n[1] * n[2] + 1, 0); auto cell = [&](const SurfelQ& p) { int c[3]; for (int k = 0; k < 3; k++) c[k] = min(n[k] - 1, (int)(p.c[k] / POS_Q) / C); return ((size_t)c[0] * n[1] + c[1]) * n[2] + c[2]; };
        for (auto& p : q) head[cell(p) + 1]++; for (size_t i = 1; i < head.size(); i++) head[i] += head[i - 1]; auto o = head; s.resize(q.size()); atom.resize(q.size()); for (size_t i = 0; i < q.size(); i++) { u32 k = o[cell(q[i])]++; s[k] = q[i]; atom[k] = own[i]; }
    }
    // the surfel that lies in the same plane and closest; sign says if its atom looks the same way as `m`
    int find(const float* c, const float* m, float& sign) const {
        int lo[3], hi[3]; for (int k = 0; k < 3; k++) { lo[k] = max(0, (int)floorf((c[k] - 12) / C)); hi[k] = min(n[k] - 1, (int)floorf((c[k] + 12) / C)); }
        int best = -1; float cost = 14; for (int a = lo[0]; a <= hi[0]; a++) for (int b = lo[1]; b <= hi[1]; b++) for (int d = lo[2]; d <= hi[2]; d++) { size_t g = ((size_t)a * n[1] + b) * n[2] + d; for (u32 i = head[g]; i < head[g + 1]; i++) {
            float h = 0, r = 0, e = 0; for (int k = 0; k < 3; k++) { float v = s[i].c[k] / POS_Q - c[k]; h += v * m[k]; r += v * v; e += s[i].n[k] / 32767.f * m[k]; } if (fabsf(h) > 2.5f || fabsf(e) < 0.7f) continue;
            float q = sqrtf(max(0.f, r - h * h)) + 2 * fabsf(h); if (q < cost) { cost = q; best = atom[i]; sign = e < 0 ? -1 : 1; } } }
        return best;
    }
};
bool by_ends(const Edge& p, const Edge& q) { return p.a != q.a ? p.a < q.a : p.b < q.b; }
}  // namespace

static void link_block(const BlockSet& S, size_t b, const string& out) {
    auto& h = S.head[b]; map<array<int, 3>, u32> grid; for (size_t i = 0; i < S.file.size(); i++) grid[{S.head[i].origin[0], S.head[i].origin[1], S.head[i].origin[2]}] = i;
    vector<Edge> edge; vector<CrossRel> cr; { File f(S.file[b], "rb"); f.seek(sizeof(BlockHead) + (long long)h.atoms * sizeof(Atom)); f.rvec(edge, h.edges); f.rvec(cr, h.cross); } for (auto& e : edge) { e.a += S.base[b]; e.b += S.base[b]; }
    const int size[3] = {h.tiles[0] * TILE, h.tiles[1] * TILE, h.tiles[2] * TILE}; auto side = [&](const CrossRel& r) { int k = 0; for (int d = 0; d < 3; d++) { float c = r.c[d] / CROSS_Q; k = k * 3 + (c < 0 ? 0 : c >= size[d] ? 2 : 1); } return k; };
    stable_sort(cr.begin(), cr.end(), [&](const CrossRel& x, const CrossRel& y) { return side(x) < side(y); });   // one neighbour at a time
    for (size_t i = 0; i < cr.size();) {
        int k = side(cr[i]); size_t e = i; while (e < cr.size() && side(cr[e]) == k) e++; int d[3] = {k / 9 - 1, k / 3 % 3 - 1, k % 3 - 1}; auto it = grid.find({h.origin[0] + d[0] * size[0], h.origin[1] + d[1] * size[1], h.origin[2] + d[2] * size[2]}); if (it == grid.end()) { i = e; continue; }
        u32 n = it->second; Neighbour N(S.file[n], S.head[n]);
        for (; i < e; i++) { auto& r = cr[i]; float c[3], m[3], s = 1; for (int q = 0; q < 3; q++) { c[q] = r.c[q] / CROSS_Q - d[q] * size[q]; m[q] = r.n[q] / 127.f; } int j = N.find(c, m, s); if (j < 0) continue;
            u32 A = S.base[b] + r.a, C = S.base[n] + j; if (A == C) continue; int kd = r.kind; if (A > C) { swap(A, C); if (kd) kd = s > 0 ? -kd : kd; } edge.push_back({A, C, kd == 0 ? r.w : 0, kd > 0 ? r.w : 0, kd < 0 ? r.w : 0, s * r.w, kd > 0 ? r.w * r.gap : 0, kd < 0 ? r.w * r.gap : 0}); }
    }
    stable_sort(edge.begin(), edge.end(), by_ends); size_t n = 0; for (auto& e : edge) { if (n && edge[n - 1].a == e.a && edge[n - 1].b == e.b) { auto& l = edge[n - 1]; l.same += e.same; l.up += e.up; l.down += e.down; l.align += e.align; l.gup += e.gup; l.gdown += e.gdown; } else edge[n++] = e; } edge.resize(n);
    string tmp = out + ".tmp"; { File f(tmp, "wb"); f.write("SHL1", 4); u32 c = n; f.write(&c, 1); f.vec(edge); f.close(); } if (rename(tmp.c_str(), out.c_str())) throw runtime_error("rename failed");
}

static vector<Edge> read_links(const string& p) { File f(p, "rb"); char m[4]; u32 n; f.read(m, 4); if (memcmp(m, "SHL1", 4)) throw runtime_error("bad link file " + p); f.read(&n, 1); vector<Edge> e; f.rvec(e, n); return e; }

// ---------------------------------------------------------------------------------------------------------------------
// The axis: the line that the sheet normals point at. Robust least squares in windows of z, then smoothed.
struct Probe { float z, y, x, ny, nx, w; };
static Axis find_axis(vector<Probe>& P, double step) {
    Axis A; if (P.empty()) return A; sort(P.begin(), P.end(), [](const Probe& a, const Probe& b) { return a.z != b.z ? a.z < b.z : a.y != b.y ? a.y < b.y : a.x < b.x; }); double z0 = P[0].z, z1 = P.back().z; int n = max(1, (int)ceil((z1 - z0) / step)); double h = (z1 - z0) / n + 1e-3;
    for (size_t i = 0, b = 0; b < (size_t)n; b++) {
        size_t e = i; while (e < P.size() && P[e].z < z0 + (b + 1) * h) e++; if (e - i < 200) { i = e; continue; } double cy = 0, cx = 0, W = 0; for (size_t k = i; k < e; k++) { cy += P[k].y * P[k].w; cx += P[k].x * P[k].w; W += P[k].w; } cy /= W; cx /= W;
        for (int it = 0; it < 60; it++) {
            double M[3] = {1e-9, 0, 1e-9}, r[2] = {0, 0}, sc = max(40., 600 * pow(0.9, it)); for (size_t k = i; k < e; k++) {
                auto& a = P[k]; double dy = cy - a.y, dx = cx - a.x, q = dy * a.nx - dx * a.ny, w = a.w / (1 + q * q / sc / sc) / (100 + sqrt(dy * dy + dx * dx)), gy = a.nx, gx = -a.ny;   // q: distance from the axis to the normal line
                M[0] += w * gy * gy; M[1] += w * gy * gx; M[2] += w * gx * gx; r[0] -= w * gy * q; r[1] -= w * gx * q; }
            double D = M[0] * M[2] - M[1] * M[1]; if (!(fabs(D) > 1e-12 * M[0] * M[2])) break; cy += (M[2] * r[0] - M[1] * r[1]) / D; cx += (M[0] * r[1] - M[1] * r[0]) / D;
        }
        A.z.push_back(z0 + (b + .5) * h); A.y.push_back(cy); A.x.push_back(cx); i = e;
    }
    for (auto* v : {&A.y, &A.x}) { auto o = *v; for (size_t i = 0; i < o.size(); i++) { double t[3] = {o[i ? i - 1 : i], o[i], o[min(i + 1, o.size() - 1)]}; sort(t, t + 3); (*v)[i] = t[1]; } }
    return A;
}

// ---------------------------------------------------------------------------------------------------------------------
struct Rel { u32 a, b; i32 d, w; };                       // one vote: W[b] - W[a] = d, with weight w (1/64 units); sorted by a, b, d
static bool by_rel(const Rel& p, const Rel& q) { return p.a != q.a ? p.a < q.a : p.b != q.b ? p.b < q.b : p.d < q.d; }
static void tidy(vector<Rel>& r) { sort(r.begin(), r.end(), by_rel); size_t n = 0; for (auto& e : r) { if (n && r[n - 1].a == e.a && r[n - 1].b == e.b && r[n - 1].d == e.d) r[n - 1].w = min<long long>(1 << 24, (long long)r[n - 1].w + e.w); else r[n++] = e; } r.resize(n); }

struct Vote { i32 d[4]; float w[4]; float rest; };   // votes for the winding offset hi - lo

struct PairTable {   // open addressing, keys are (lo, hi) group numbers
    struct Slot { u32 a, b; Vote v; }; vector<Slot> t; size_t mask = 0, used = 0;
    static u64 hash(u32 a, u32 b) { u64 h = ((u64)a << 32 | b) * 0x9E3779B97F4A7C15ull; return h ^ h >> 29; }
    void init(size_t n) { size_t c = 64; while (c * 0.7 < n) c *= 2; t.assign(c, Slot{0xffffffffu, 0, {}}); mask = c - 1; used = 0; }
    Slot* find(u32 a, u32 b) { for (size_t i = hash(a, b) & mask;; i = (i + 1) & mask) { if (t[i].a == 0xffffffffu) return nullptr; if (t[i].a == a && t[i].b == b) return &t[i]; } }
    Slot* get(u32 a, u32 b) {
        for (size_t i = hash(a, b) & mask;; i = (i + 1) & mask) { if (t[i].a == 0xffffffffu) { used++; t[i].a = a; t[i].b = b; memset(&t[i].v, 0, sizeof(Vote)); return &t[i]; } if (t[i].a == a && t[i].b == b) return &t[i]; }
    }
    void erase(Slot* s) {   // backward shift, so that no tombstones pile up
        size_t i = s - t.data(); used--; for (size_t j = i;;) { t[i].a = 0xffffffffu; for (;;) { j = (j + 1) & mask; if (t[j].a == 0xffffffffu) return; size_t h = hash(t[j].a, t[j].b) & mask; if (i <= j ? (i < h && h <= j) : (i < h || h <= j)) continue; break; } t[i] = t[j]; i = j; }
    }
};
static void vote(Vote& v, int d, float w) {
    if (w <= 0) return; int e = -1; for (int i = 0; i < 4; i++) { if (v.w[i] > 0 && v.d[i] == d) { v.w[i] += w; return; } if (v.w[i] <= 0) e = i; }
    if (e < 0) { e = 0; for (int i = 1; i < 4; i++) if (v.w[i] < v.w[e]) e = i; if (w <= v.w[e]) { v.rest += w; return; } v.rest += v.w[e]; } v.d[e] = d; v.w[e] = w;
}
static float best(const Vote& v, int& d, float& others) { int b = 0; float s = v.rest; for (int i = 0; i < 4; i++) { s += v.w[i]; if (v.w[i] > v.w[b] || (v.w[i] == v.w[b] && v.w[i] > 0 && v.d[i] < v.d[b])) b = i; } d = v.d[b]; others = s - v.w[b]; return v.w[b]; }


// Greedy start: always join the two groups whose offset is surest; votes of joined groups add up
static vector<i32> greedy(u32 n, const vector<Rel>& rel, float mu, float rho) {
    PairTable T; size_t pairs = 0; for (size_t i = 0; i < rel.size(); i++) pairs += !i || rel[i].a != rel[i - 1].a || rel[i].b != rel[i - 1].b; T.init(pairs + 16); vector<vector<u32>> adj(n);
    struct Q { float m; u32 a, b; bool operator<(const Q& o) const { return m != o.m ? m < o.m : a != o.a ? a > o.a : b > o.b; } }; priority_queue<Q> pq;
    auto score = [&](const Vote& v) { int d; float o, b = best(v, d, o); return b >= rho * (b + o) && b > mu * o ? b - mu * o : b / (b + o) - 2; };   // contradictory pairs wait until everything else is done
    for (size_t i = 0; i < rel.size();) { auto* p = T.get(rel[i].a, rel[i].b); u32 a = rel[i].a, b = rel[i].b; for (; i < rel.size() && rel[i].a == a && rel[i].b == b; i++) vote(p->v, rel[i].d, rel[i].w / 64.f); adj[a].push_back(b); adj[b].push_back(a); pq.push({score(p->v), a, b}); }
    vector<u32> pa(n); vector<i32> pot(n, 0); iota(pa.begin(), pa.end(), 0);
    auto find = [&](u32 x, i32& p) { u32 r = x; i32 q = 0; while (pa[r] != r) { q += pot[r]; r = pa[r]; } p = q; while (pa[x] != r && x != r) { u32 nx = pa[x]; i32 k = q - pot[x]; pa[x] = r; pot[x] = q; q = k; x = nx; } return r; };
    vector<u32> mark(n, 0xffffffffu);
    while (!pq.empty()) {
        Q q = pq.top(); pq.pop(); if (pa[q.a] != q.a || pa[q.b] != q.b) continue; auto* p = T.find(q.a, q.b); if (!p || score(p->v) != q.m) continue;
        int d; float o; best(p->v, d, o); u32 A = q.a, B = q.b; T.erase(p);   // W[b] - W[a] = d
        if (adj[A].size() < adj[B].size()) { swap(A, B); d = -d; }
        pa[B] = A; pot[B] = d; i32 dummy; vector<u32> lst; lst.swap(adj[B]); mark[A] = B; mark[B] = B;
        for (u32 c0 : lst) {
            u32 C = find(c0, dummy); if (mark[C] == B) continue; mark[C] = B; auto* e = B < C ? T.find(B, C) : T.find(C, B); if (!e) continue; Vote v = e->v; if (B > C) for (auto& x : v.d) x = -x; T.erase(e);   // now W[c] - W[b]
            auto* g = A < C ? T.get(A, C) : T.get(C, A); int f = A < C ? 1 : -1; for (int i = 0; i < 4; i++) vote(g->v, f * (v.d[i] + d), v.w[i]); g->v.rest += v.rest; adj[A].push_back(C); adj[C].push_back(A); pq.push({score(g->v), min(A, C), max(A, C)});
        }
        mark[A] = 0xffffffffu;
    }
    vector<i32> W(n); for (u32 i = 0; i < n; i++) find(i, W[i]); return W;
}

// Exact descent. The misfit sum w |W[b] - W[a] - d| is convex, so when no set of nodes can be moved by one winding with a
// gain, no better answer exists. The best set to move is a minimum cut.
static void descend(u32 n, const vector<Rel>& rel, vector<i32>& W, int rounds) {
    vector<u32> st; for (u32 i = 0; i < rel.size(); i++) if (!i || rel[i].a != rel[i - 1].a || rel[i].b != rel[i - 1].b) st.push_back(i); st.push_back(rel.size()); vector<MinCut::Pair> P(st.size() - 1); vector<MinCut::Big> t; MinCut M; int idle = 0;
    for (int r = 0; r < rounds && idle < 2; r++) {
        int step = r & 1 ? -1 : 1; t.assign(n, 0); bool any = false;
        for (size_t i = 0; i < P.size(); i++) {
            u32 a = rel[st[i]].a, b = rel[st[i]].b; i32 D = W[b] - W[a]; long long ma = 0, mb = 0;   // change of misfit if only a moves, if only b moves (ma + mb >= 0)
            for (u32 k = st[i]; k < st[i + 1]; k++) { ma += (long long)rel[k].w * (abs(D - step - rel[k].d) - abs(D - rel[k].d)); mb += (long long)rel[k].w * (abs(D + step - rel[k].d) - abs(D - rel[k].d)); }
            auto cap = [](long long v) { return (i32)min<long long>(v, 0x3fffffff); }; if (ma < 0) { t[a] -= ma; t[b] += ma; any = true; P[i] = {a, b, 0, cap(ma + mb)}; } else if (mb < 0) { t[b] -= mb; t[a] += mb; any = true; P[i] = {a, b, cap(ma + mb), 0}; } else P[i] = {a, b, cap(ma), cap(mb)};
        }
        u32 c = 0; if (any) { M.build(n, P); M.run(t); for (u32 i = 0; i < n; i++) if (M.side(i)) { W[i] += step; c++; } } if (c) idle = 0; else idle++;
        if (getenv("SHEETS_VERBOSE") && n > 100000) fprintf(stderr, "  move %+d: %u of %u\n", step, c, n);
    }
}

struct Param { int spin; float same, stack, mu, rho; int rounds; float soft, power, conf, touch; int threads, runs; float sigma; int wave; float join; };

static float trust(float gap, float pitch, const Param& P) { float r = gap / (pitch * P.soft); return r <= 1 ? 1 : powf(r, -P.power); }   // a gap much wider than usual may hide a sheet that the prediction missed

// Reruns with disturbed evidence show which contacts the answer hinges on. The disturbance is a log-normal factor per place
// (cubes of `wave` voxels) and per kind of vote, a pure function of its arguments.
static float disturb(const float* c, int kind, int run, const Param& P) {
    if (!run) return 1; u64 h = 0x9E3779B97F4A7C15ull * (run * 4 + kind); for (int k = 0; k < 3; k++) { h ^= (u64)(long long)floorf(c[k] / P.wave + 0.37f * run) + 0x9E3779B97F4A7C15ull + (h << 6) + (h >> 2); h *= 0xBF58476D1CE4E5B9ull; h ^= h >> 29; }
    double a = ((h >> 12) + 0.5) / 4503599627370496., b = ((h * 0x94D049BB133111EBull >> 12) + 0.5) / 4503599627370496.; return exp(P.sigma * sqrt(-2 * log(a)) * cos(6.283185307179586 * b));
}

struct Weights { i32 w[3], d[3]; };   // same, up, down
static Weights weigh(const Edge& e, float ta, float tb, int siga, int spin, float pitch, const Param& P) {
    int k = spin * (int)lrintf((ta - tb) / 6.2831853f); return {{(i32)lrintf(64 * P.same * e.same), (i32)lrintf(64 * P.stack * e.up * trust(e.gup / max(e.up, 1e-6f), pitch, P)), (i32)lrintf(64 * P.stack * e.down * trust(e.gdown / max(e.down, 1e-6f), pitch, P))}, {k, k + siga, k - siga}};
}

struct Uf { vector<u32> p; vector<u8> s; Uf(size_t n) : p(n), s(n, 0) { iota(p.begin(), p.end(), 0); }
    u32 find(u32 x, int& par) { u32 r = x; int q = 0; while (p[r] != r) { q ^= s[r]; r = p[r]; } par = q; while (p[x] != r && x != r) { u32 n = p[x]; int k = q ^ s[x]; p[x] = r; s[x] = q; q = k; x = n; } return r; }
    u32 root(u32 x) { while (p[x] != x) x = p[x] = p[p[x]]; return x; } };

struct Scroll {
    BlockSet S; vector<string> link; Axis axis; Param P; u32 n = 0; vector<float> th, area; vector<i8> sig; vector<u32> node; vector<i32> off; vector<i32> W; vector<u8> conf; double kept = 0, lost = 0;
    struct Layer { size_t lo, hi; }; vector<Layer> layer; vector<u32> level;   // blocks that start at the same z; level of every block

    void read_atoms(bool own_axis) {
        n = S.base.back(); th.resize(n); area.resize(n); size_t B = S.file.size(); if (own_axis) { u32 every = 1 + n / 1500000; vector<vector<Probe>> pb(B); parallel(B, P.threads, [&](size_t b) { vector<Atom> a; S.atoms(b, a); for (u32 i = 0; i < a.size(); i++) { if ((i * 2654435761u >> 8) % every || a[i].area < 300) continue; float q = hypotf(a[i].n[1], a[i].n[2]); if (q > 0.5f) pb[b].push_back({a[i].c[0], a[i].c[1], a[i].c[2], a[i].n[1] / q, a[i].n[2] / q, a[i].area}); } }); vector<Probe> all; for (auto& v : pb) all.insert(all.end(), v.begin(), v.end()); axis = find_axis(all, 400); }
        sig.assign(n, 1); vector<float> out(n); parallel(B, P.threads, [&](size_t b) { vector<Atom> a; S.atoms(b, a); for (u32 i = 0; i < a.size(); i++) { double cy, cx; axis.at(a[i].c[0], cy, cx); double dy = a[i].c[1] - cy, dx = a[i].c[2] - cx; u32 g = S.base[b] + i; th[g] = atan2(dy, dx); area[g] = a[i].area; out[g] = a[i].area * (dy * a[i].n[1] + dx * a[i].n[2]) / (sqrt(dy * dy + dx * dx) + 1e-6); } }); orient(out);
    }
    // normals of the whole scroll made consistent, surest pairs first; + is the side that looks away from the axis
    void orient(const vector<float>& out) {
        size_t B = S.file.size(); vector<u32> comp(n); vector<u8> par(n); vector<vector<Edge>> rest(B); struct Al { float w; u32 a, b; }; auto surest = [](const Al& x, const Al& y) { return fabsf(x.w) != fabsf(y.w) ? fabsf(x.w) > fabsf(y.w) : x.a != y.a ? x.a < y.a : x.b < y.b; };
        parallel(B, P.threads, [&](size_t b) { auto e = read_links(link[b]); u32 o = S.base[b], m = S.base[b + 1] - o; vector<Al> v; for (auto& x : e) if (x.align != 0 && x.a >= o && x.b < o + m) v.push_back({x.align, x.a - o, x.b - o}); sort(v.begin(), v.end(), surest); Uf uf(m); for (auto& x : v) { int p, q; u32 a = uf.find(x.a, p), c = uf.find(x.b, q); if (a != c) { uf.p[c] = a; uf.s[c] = p ^ q ^ (x.w < 0); } }
            for (u32 i = 0; i < m; i++) { int p; comp[o + i] = o + uf.find(i, p); par[o + i] = p; } for (auto& x : e) if (x.align != 0 && !(x.a >= o && x.b < o + m)) rest[b].push_back(x); });
        map<pair<u32, u32>, double> agg; for (auto& v : rest) for (auto& x : v) { u32 a = comp[x.a], b = comp[x.b]; float w = par[x.a] ^ par[x.b] ? -x.align : x.align; if (a > b) swap(a, b); agg[{a, b}] += w; } vector<Al> v; for (auto& x : agg) v.push_back({(float)x.second, x.first.first, x.first.second}); sort(v.begin(), v.end(), surest);
        Uf uf(n); for (auto& x : v) { int p, q; u32 a = uf.find(x.a, p), c = uf.find(x.b, q); if (a != c) { uf.p[c] = a; uf.s[c] = p ^ q ^ (x.w < 0); } } vector<double> sum(n, 0); for (u32 i = 0; i < n; i++) { int p; u32 r = uf.find(comp[i], p); sum[r] += p ^ par[i] ? -out[i] : out[i]; } for (u32 i = 0; i < n; i++) { int p; u32 r = uf.find(comp[i], p); sig[i] = (sum[r] < 0) ^ p ^ par[i] ? -1 : 1; }
    }
    // votes among the nodes of the window [lo, hi) of blocks; run > 0: disturbed
    void relations(int spin, size_t lo, size_t hi, int run, vector<Rel>& r) const {
        const u32 from = S.base[lo], to = S.base[hi]; vector<vector<Rel>> part(hi - lo); auto one = [&](size_t i) {
            size_t b = lo + i; auto e = read_links(link[b]); auto& v = part[i]; vector<Atom> at; if (run) S.atoms(b, at); v.reserve(e.size() * 3 / 2);
            for (auto& x : e) { if (x.a < from || x.b >= to || x.b < from || x.a >= to || node[x.a] == node[x.b]) continue; auto q = weigh(x, th[x.a], th[x.b], sig[x.a], spin, S.pitch, P); u32 a = node[x.a], c = node[x.b];
                if (run) { u32 l = x.a >= S.base[b] && x.a < S.base[b + 1] ? x.a : x.b; const float* p = at[l - S.base[b]].c; float f = disturb(p, 0, run, P), g = disturb(p, 1, run, P); q.w[0] = min(1e7f, q.w[0] * f); q.w[1] = min(1e7f, q.w[1] * g); q.w[2] = min(1e7f, q.w[2] * g); }
                for (int k = 0; k < 3; k++) if (q.w[k] > 0) { i32 d = q.d[k] + off[x.a] - off[x.b]; if (a < c) v.push_back({a, c, d, q.w[k]}); else v.push_back({c, a, -d, q.w[k]}); } } tidy(v); };
        if (run) for (size_t i = 0; i < hi - lo; i++) one(i); else parallel(hi - lo, P.threads, one);   // reruns are spread over the threads as a whole
        size_t t = 0; for (auto& v : part) t += v.size(); r.clear(); r.reserve(t); for (auto& v : part) { r.insert(r.end(), v.begin(), v.end()); vector<Rel>().swap(v); } tidy(r);
    }
    void find_layers() { level.clear(); for (size_t b = 0; b < S.file.size(); b++) { if (!b || S.head[b].origin[0] != S.head[b - 1].origin[0]) layer.push_back({b, b}); layer.back().hi = b + 1; level.push_back(layer.size() - 1); } }
    u32 level_of(u32 atom) const { return level[upper_bound(S.base.begin(), S.base.end(), atom) - S.base.begin() - 1]; }

    // Solve the layers l .. top, with layer l - 1 held if `hold`. Every rerun with disturbed evidence then leaves its mark on each
    // atom: by how many windings it moved. Atoms with the same marks move together whatever the disturbance.
    vector<i8> mark; u32 group(u32 atom) const { return min<u32>(level_of(atom), layer.size() > 1 ? layer.size() - 2 : 0); }   // the last two layers are solved together
    void window(int spin, u32 l, u32 top, u32 done, bool hold, int runs) {
        const size_t lo = layer[hold ? l - 1 : l].lo, mid = layer[l].lo, hi = layer[top].hi; const u32 A = S.base[mid], E = S.base[hi], D = S.base[layer[done].hi]; u32 N = 1; for (u32 i = S.base[lo]; i < A; i++) { node[i] = 0; off[i] = W[i]; } for (u32 i = A; i < E; i++) { node[i] = N++; off[i] = 0; }
        vector<Rel> r; relations(spin, lo, hi, 0, r); auto w = greedy(N, r, P.mu, P.rho); descend(N, r, w, P.rounds); for (u32 i = A; i < E; i++) W[i] = w[node[i]] - w[0]; if (getenv("SHEETS_VERBOSE")) fprintf(stderr, "layers %u-%u: %u atoms, %zu votes\n", l, top, N - 1, r.size()); vector<Rel>().swap(r); if (!runs) return;
        parallel(runs, min(P.threads, 3), [&](size_t k) { vector<Rel> q; relations(spin, lo, hi, k + 1, q); auto v = w; descend(N, q, v, P.rounds); for (u32 i = A; i < D; i++) mark[(size_t)i * runs + k] = max(-127, min(127, v[node[i]] - v[0] - w[node[i]] + w[0])); });
    }
    bool together(u32 a, u32 b) const {
        const int R = P.runs; if (!R) return true; const u32 p = group(a), q = group(b); if (p == q) return !memcmp(&mark[(size_t)a * R], &mark[(size_t)b * R], R);
        const i8* m = &mark[(size_t)(p > q ? a : b) * R]; for (int k = 0; k < R; k++) if (m[k]) return false; return true;   // the lower one was held
    }
    void solve() {
        const u32 L = layer.size(); W.assign(n, 0); node.resize(n); off.resize(n); if (!P.spin) P.spin = handedness(); mark.assign((size_t)n * P.runs, 0);
        for (u32 l = 0; l < L; l++) { u32 top = min(l + 1, L - 1); bool last = top == L - 1; window(P.spin, l, top, last ? top : l, l > 0, P.runs); if (last) break; }
        balance(P.spin, 0, S.file.size());
    }
    void balance(int spin, size_t lo, size_t hi) {   // how much of the evidence agrees with the answer
        const u32 from = S.base[lo], to = S.base[hi]; vector<array<double, 2>> kl(hi - lo, {0, 0}); parallel(hi - lo, P.threads, [&](size_t i) { auto e = read_links(link[lo + i]); for (auto& x : e) { if (x.a < from || x.b >= to || x.b < from || x.a >= to) continue; auto q = weigh(x, th[x.a], th[x.b], sig[x.a], spin, S.pitch, P); for (int k = 0; k < 3; k++) kl[i][W[x.b] - W[x.a] != q.d[k]] += q.w[k]; } }); kept = lost = 0; for (auto& x : kl) { kept += x[0]; lost += x[1]; }
    }
    int handedness() {   // which way the scroll is wound: solve the fullest layer of blocks both ways
        u32 m = 0; auto size = [&](u32 l) { return S.base[layer[l].hi] - S.base[layer[l].lo]; }; for (u32 l = 1; l < layer.size(); l++) if (size(l) > size(m)) m = l; double q[2];
        for (int k = 0; k < 2; k++) { int s = k ? -1 : 1; window(s, m, m, m, false, 0); balance(s, layer[m].lo, layer[m].hi); q[k] = kept / (kept + lost); } if (getenv("SHEETS_VERBOSE")) fprintf(stderr, "handedness: + keeps %.4f of the evidence, - keeps %.4f\n", q[0], q[1]); return q[0] >= q[1] ? 1 : -1;
    }
    // Pieces of one sheet that do not touch, because the prediction has a hole there: same winding, same marks in every rerun, and
    // one lies where the other one points to.
    void join(Uf& uf, int cm) {
        const float R = P.join; vector<vector<array<u32, 2>>> found(layer.size()); vector<u32> root(n); for (u32 i = 0; i < n; i++) root[i] = uf.root(i); vector<double> size(n, 0); for (u32 i = 0; i < n; i++) if (conf[i] >= cm) size[root[i]] += area[i];
        parallel(layer.size(), P.threads, [&](size_t l) {
            const size_t lo = layer[l].lo, hi = layer[min(l + 1, layer.size() - 1)].hi; const u32 from = S.base[lo], to = S.base[hi]; vector<Atom> at, v; for (size_t b = lo; b < hi; b++) { S.atoms(b, v); at.insert(at.end(), v.begin(), v.end()); }
            auto cell = [&](const float* c, int k) { return (u64)(long long)(c[k] / R + 8); }; vector<pair<u64, u32>> key; for (u32 i = 0; i < to - from; i++) if (conf[from + i] >= cm && at[i].area >= 1000 && size[root[from + i]] >= 20000) key.push_back({cell(at[i].c, 0) << 42 | cell(at[i].c, 1) << 21 | cell(at[i].c, 2), i}); sort(key.begin(), key.end()); auto& out = found[l];
            for (auto& q : key) for (int a = -1; a <= 1; a++) for (int b = -1; b <= 1; b++) {
                u64 k = q.first + ((u64)(long long)a << 42) + ((u64)(long long)b << 21) - 1; for (auto it = lower_bound(key.begin(), key.end(), make_pair(k, 0u)); it != key.end() && it->first <= k + 2; ++it) {
                    u32 i = q.second, j = it->second, x = from + i, y = from + j; if (j <= i || root[x] == root[y] || !together(x, y) || W[y] - W[x] != P.spin * (int)lrintf((th[x] - th[y]) / 6.2831853f)) continue;
                    float d[3], m[3], r = 0, h = 0, c = 0, l2 = 0; for (int t = 0; t < 3; t++) { d[t] = at[j].c[t] - at[i].c[t]; m[t] = sig[x] * at[i].n[t] + sig[y] * at[j].n[t]; r += d[t] * d[t]; h += d[t] * m[t]; l2 += m[t] * m[t]; c += sig[x] * sig[y] * at[i].n[t] * at[j].n[t]; }
                    if (r > R * R || c < 0.5f || fabsf(h) / sqrtf(l2) > 0.25f * S.pitch + 0.03f * sqrtf(r)) continue; out.push_back({root[x], root[y]});
                } } });
        for (auto& f : found) for (auto& e : f) { u32 a = uf.root(e[0]), c = uf.root(e[1]); if (a != c) uf.p[max(a, c)] = min(a, c); }
    }
    // atoms -> sheets: consistent contacts between atoms that agree with their surroundings
    void sheets(const string& out, double* info) {
        vector<float> ok(n, 0), all(n, 0); const int spin = P.spin; size_t B = S.file.size(); Uf uf(n);
        for (size_t b = 0; b < B; b++) for (auto& x : read_links(link[b])) { auto q = weigh(x, th[x.a], th[x.b], sig[x.a], spin, S.pitch, P); for (int k = 0; k < 3; k++) { bool g = W[x.b] - W[x.a] == q.d[k]; for (u32 j : {x.a, x.b}) { all[j] += q.w[k]; if (g) ok[j] += q.w[k]; } } }
        conf.resize(n); for (u32 i = 0; i < n; i++) conf[i] = all[i] > 0 ? (u8)lrintf(255 * ok[i] / all[i]) : 0; const int cm = lrintf(255 * P.conf), tm = lrintf(64 * P.touch);
        for (size_t b = 0; b < B; b++) { for (auto& x : read_links(link[b])) { if (conf[x.a] < cm || conf[x.b] < cm) continue; auto q = weigh(x, th[x.a], th[x.b], sig[x.a], spin, S.pitch, P); if (q.w[0] < tm || W[x.b] - W[x.a] != q.d[0] || !together(x.a, x.b)) continue; u32 a = uf.root(x.a), c = uf.root(x.b); if (a != c) uf.p[max(a, c)] = min(a, c); } }
        if (P.join > 0) join(uf, cm);
        vector<double> ar(n, 0); for (u32 i = 0; i < n; i++) if (conf[i] >= cm) ar[uf.root(i)] += area[i]; vector<u32> id; for (u32 i = 0; i < n; i++) if (ar[i] >= 2000) id.push_back(i); sort(id.begin(), id.end(), [&](u32 a, u32 b) { return ar[a] != ar[b] ? ar[a] > ar[b] : a < b; }); vector<u32> no(n, 0xffffffffu); for (u32 i = 0; i < id.size(); i++) no[id[i]] = i;
        vector<u32> sh(n, 0xffffffffu), start(id.size() + 1, 0); for (u32 i = 0; i < n; i++) if (conf[i] >= cm) { sh[i] = no[uf.root(i)]; if (sh[i] != 0xffffffffu) start[sh[i] + 1]++; } for (size_t i = 0; i < id.size(); i++) start[i + 1] += start[i]; auto o = start; vector<u32> at(start.back()); for (u32 i = 0; i < n; i++) if (sh[i] != 0xffffffffu) at[o[sh[i]]++] = i;
        // which sheet lies on which: votes between their atoms
        map<pair<u32, u32>, array<double, 2>> st; for (size_t b = 0; b < B; b++) for (auto& x : read_links(link[b])) { u32 a = sh[x.a], c = sh[x.b]; if (a == 0xffffffffu || c == 0xffffffffu || a == c) continue; double up = sig[x.a] > 0 ? x.up : x.down, dn = sig[x.a] > 0 ? x.down : x.up; if (a > c) { swap(a, c); swap(up, dn); } if (up + dn > 0) { auto& s = st[{a, c}]; s[0] += up; s[1] += dn; } }
        struct Stack { u32 a, b; float up, down; }; vector<Stack> sk; for (auto& x : st) sk.push_back({x.first.first, x.first.second, (float)x.second[0], (float)x.second[1]});
        File f(out, "wb"); u32 h[5] = {(u32)id.size(), (u32)at.size(), (u32)axis.z.size(), (u32)P.spin, (u32)sk.size()}; f.write(h, 5); f.vec(axis.z); f.vec(axis.y); f.vec(axis.x); f.vec(start); f.vec(at); vector<i32> w; vector<u8> c; vector<i8> s; for (u32 i : at) { w.push_back(W[i]); c.push_back(conf[i]); s.push_back(sig[i]); } f.vec(w); f.vec(c); f.vec(s); f.vec(sk); f.close(); info[4] = id.size();
    }
};

extern "C" int sheets_link(const char* blocks, u32 b, const char* out, char* err, int nerr) {
    try { BlockSet S; S.open(lines(blocks)); link_block(S, b, out); return 0; } catch (const exception& e) { snprintf(err, nerr, "%s", e.what()); return 1; }
}

// p: handedness (0 = find out), same, stack, mu, rho, rounds, soft, power, conf, touch, threads, runs, sigma, wave, join. dump: optional file with the solution of every atom
extern "C" int sheets_solve(const char* blocks, const char* links, const double* p, int naxis, const double* ax, const char* out, const char* dump, double* info, char* err, int nerr) {
    try {
        Scroll X; X.S.open(lines(blocks)); X.link = lines(links); X.P = {(int)p[0], (float)p[1], (float)p[2], (float)p[3], (float)p[4], (int)p[5], (float)p[6], (float)p[7], (float)p[8], (float)p[9], (int)p[10], (int)p[11], (float)p[12], (int)p[13], (float)p[14]}; if (X.link.size() != X.S.file.size()) throw runtime_error("block and link lists differ");
        for (int i = 0; i < naxis; i++) { X.axis.z.push_back(ax[3 * i]); X.axis.y.push_back(ax[3 * i + 1]); X.axis.x.push_back(ax[3 * i + 2]); } X.find_layers(); X.read_atoms(naxis == 0); X.solve(); X.sheets(out, info);
        info[0] = X.n; info[1] = X.P.spin; info[2] = X.kept / max(1., X.kept + X.lost); info[3] = X.S.pitch;
        if (dump && *dump) { File o(dump, "wb"); u32 n = X.n, na = X.axis.z.size(); i32 sp = X.P.spin; o.write(&n, 1); o.write(&na, 1); o.write(&sp, 1); o.vec(X.axis.z); o.vec(X.axis.y); o.vec(X.axis.x); o.vec(X.S.base); o.vec(X.sig); o.vec(X.th); o.vec(X.W); o.vec(X.conf); o.vec(X.node); o.close(); } return 0;
    } catch (const exception& e) { snprintf(err, nerr, "%s", e.what()); return 1; }
}
