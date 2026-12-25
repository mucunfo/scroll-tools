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
// The answer is then checked by solving again with disturbed evidence. A contact that fails in `doubt` reruns or more hinges on
// a few votes, and the sheet is cut there. One rerun alone is no reason: when the way around the scroll does not add up, every
// rerun has to put the break somewhere, and cutting at each of these places cut good papyrus. Nothing depends on the number of threads.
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
#ifdef __GLIBC__
#include <malloc.h>
#endif
using namespace std;

static void parallel(size_t n, int threads, const function<void(size_t)>& f) {
    atomic<size_t> next{0}; string err; mutex m; vector<thread> t;
    auto run = [&] { for (size_t i; (i = next++) < n;) try { f(i); } catch (const exception& e) { lock_guard<mutex> l(m); err = e.what(); next = n; } };
    for (int k = 1; k < threads; k++) t.emplace_back(run); run(); for (auto& x : t) x.join(); if (!err.empty()) throw runtime_error(err);
}
static void give_back() {   // glibc keeps freed memory unless told otherwise
#ifdef __GLIBC__
    malloc_trim(0);
#endif
}
static vector<string> lines(const char* p) { vector<string> f; string l; for (; *p; p++) if (*p == '\n') { if (!l.empty()) f.push_back(l); l.clear(); } else l += *p; if (!l.empty()) f.push_back(l); return f; }

void BlockSet::open(const vector<string>& paths) {
    file = paths; head.resize(file.size()); base.assign(file.size() + 1, 0); vector<double> pt;
    for (size_t b = 0; b < file.size(); b++) { File f(file[b], "rb"); f.read(&head[b], 1); if (memcmp(head[b].magic, "SHB4", 4)) throw runtime_error("bad block file " + file[b]); base[b + 1] = base[b] + head[b].atoms; if (head[b].atoms > 50) pt.push_back(head[b].pitch); }
    if (pt.size()) { nth_element(pt.begin(), pt.begin() + pt.size() / 2, pt.end()); pitch = pt[pt.size() / 2]; }
}
void BlockSet::atoms(size_t b, vector<Atom>& a) const { File f(file[b], "rb"); f.seek(sizeof(BlockHead)); f.rvec(a, head[b].atoms); }

void BlockSet::surfels(size_t b, vector<SurfelQ>& q) const { auto& h = head[b]; File f(file[b], "rb"); f.seek(sizeof(BlockHead) + (long long)h.atoms * sizeof(Atom) + (long long)h.edges * sizeof(AtomEdge) + (long long)h.cross * sizeof(CrossRel)); f.rvec(q, h.surfels); }

// ---------------------------------------------------------------------------------------------------------------------
// Stage 2: evidence that crosses block faces is matched to the atoms of the neighbour blocks. One file per block.
namespace {
struct Neighbour {   // surfels of one block in a hash grid, to answer "which atom of yours is at this place?"
    static constexpr int C = 16; int n[3]; vector<u32> head, atom; vector<SurfelQ> s; vector<Atom> at;
    Neighbour(const BlockSet& S, size_t b) {
        const BlockHead& h = S.head[b]; S.atoms(b, at); vector<SurfelQ> q; S.surfels(b, q);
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
        u32 n = it->second; Neighbour N(S, n);
        for (; i < e; i++) { auto& r = cr[i]; float c[3], m[3], s = 1; for (int q = 0; q < 3; q++) { c[q] = r.c[q] / CROSS_Q - d[q] * size[q]; m[q] = r.n[q] / 127.f; } int j = N.find(c, m, s); if (j < 0) continue;
            u32 A = S.base[b] + r.a, C = S.base[n] + j; if (A == C) continue; int kd = r.kind; if (A > C) { swap(A, C); if (kd) kd = s > 0 ? -kd : kd; } edge.push_back({A, C, kd == 0 ? r.w : 0, kd > 0 ? r.w : 0, kd < 0 ? r.w : 0, s * r.w, kd > 0 ? r.w * r.gap : 0, kd < 0 ? r.w * r.gap : 0}); }
    }
    stable_sort(edge.begin(), edge.end(), by_ends); size_t n = 0; for (auto& e : edge) { if (n && edge[n - 1].a == e.a && edge[n - 1].b == e.b) { auto& l = edge[n - 1]; l.same += e.same; l.up += e.up; l.down += e.down; l.align += e.align; l.gup += e.gup; l.gdown += e.gdown; } else edge[n++] = e; } edge.resize(n);
    string tmp = out + ".tmp"; { File f(tmp, "wb"); f.write("SHL1", 4); u32 c = n; f.write(&c, 1); f.vec(edge); f.close(); } if (rename(tmp.c_str(), out.c_str())) throw runtime_error("rename failed");
}

static vector<Edge> read_links(const string& p) { File f(p, "rb"); char m[4]; u32 n; f.read(m, 4); if (memcmp(m, "SHL1", 4)) throw runtime_error("bad link file " + p); f.read(&n, 1); vector<Edge> e; f.rvec(e, n); return e; }

// ---------------------------------------------------------------------------------------------------------------------
// The axis, first guess: the line that the sheet normals point at. Robust least squares in windows of z, then smoothed.
struct Probe { float z, y, x, ny, nx, w; };
static bool by_place(const Probe& a, const Probe& b) { return a.z != b.z ? a.z < b.z : a.y != b.y ? a.y < b.y : a.x < b.x; }
static Axis find_axis(vector<Probe>& P, double step) {
    Axis A; if (P.empty()) return A; sort(P.begin(), P.end(), by_place); double z0 = P[0].z, z1 = P.back().z; int n = max(1, (int)ceil((z1 - z0) / step)); double h = (z1 - z0) / n + 1e-3;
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

// The axis proper: in a crushed scroll the guess can miss the innermost turns, and then no winding number is right. Once all normals
// look outwards, the core is the place that every sheet turns its back on. One place per window of z, chosen together so that it moves little;
// then moved, at most 90 voxels, to the middle of the space inside the innermost turn.
static void find_core(Axis& A, vector<Probe>& P) {
    sort(P.begin(), P.end(), by_place); struct Spot { float y, x, s; }; const size_t n = A.z.size(); vector<vector<Spot>> C(n); vector<vector<int>> from(n); vector<vector<float>> sum(n); vector<vector<Probe>> win(n); const double h = n > 1 ? (A.z[n - 1] - A.z[0]) / (n - 1) : 1e9;
    // The mean over 16 directions, not over the sheets: a place beside the scroll sees many backs too, but only on one side
    auto score = [](const vector<Probe>& v, size_t step, float y, float x, float reach) {
        double s[16] = {}, w[16] = {}, all = 0, sum = 0; for (size_t i = 0; i < v.size(); i += step) { auto& a = v[i]; float dy = a.y - y, dx = a.x - x, q = a.w / (50 + sqrtf(dy * dy + dx * dx)); int k = (int)((atan2f(dy, dx) + 3.1415927f) * 2.5464791f) & 15; s[k] += q * max(-1.f, min(1.f, (dy * a.ny + dx * a.nx) / reach)); w[k] += q; all += q; }
        for (int k = 0; k < 16; k++) sum += s[k] / max(w[k], all / 160); return (float)(sum / 16);
    };
    for (size_t b = 0; b < n; b++) {
        auto& v = win[b]; for (auto i = lower_bound(P.begin(), P.end(), A.z[b] - h / 2, [](const Probe& p, double z) { return p.z < z; }); i != P.end() && i->z < A.z[b] + h / 2; ++i) v.push_back(*i);
        float lo[2] = {1e9, 1e9}, hi[2] = {-1e9, -1e9}; for (auto& a : v) { lo[0] = min(lo[0], a.y); hi[0] = max(hi[0], a.y); lo[1] = min(lo[1], a.x); hi[1] = max(hi[1], a.x); } for (float y = lo[0]; y <= hi[0]; y += 64) for (float x = lo[1]; x <= hi[1]; x += 64) C[b].push_back({y, x, score(v, 1 + v.size() / 3000, y, x, 80)});
        sort(C[b].begin(), C[b].end(), [](const Spot& p, const Spot& q) { return p.s != q.s ? p.s > q.s : p.y != q.y ? p.y < q.y : p.x < q.x; }); if (C[b].size() > 300) C[b].resize(300); sum[b].resize(C[b].size()); from[b].assign(C[b].size(), 0);
        for (size_t i = 0; i < C[b].size(); i++) { float m = b ? -1e9 : 0; if (b) for (size_t j = 0; j < C[b - 1].size(); j++) { float t = sum[b - 1][j] - 2e-4f * hypotf(C[b][i].y - C[b - 1][j].y, C[b][i].x - C[b - 1][j].x); if (t > m) { m = t; from[b][i] = j; } } sum[b][i] = m + C[b][i].s; }
    }
    int k = max_element(sum[n - 1].begin(), sum[n - 1].end()) - sum[n - 1].begin(); for (size_t b = n; b--;) {
        Spot c = C[b][k]; k = from[b][k]; for (float s = 24; s > 2; s /= 2) { Spot o = c; o.s = -2; for (int i = -2; i <= 2; i++) for (int j = -2; j <= 2; j++) { float t = score(win[b], 1 + win[b].size() / 20000, c.y + i * s, c.x + j * s, 150); if (t > o.s) o = {c.y + i * s, c.x + j * s, t}; } c = o; } A.y[b] = c.y; A.x[b] = c.x;
        if (getenv("SHEETS_VERBOSE")) fprintf(stderr, "axis z %.0f: y %.0f x %.0f, %.3f of the sheets look away from it\n", A.z[b], c.y, c.x, c.s);
    }
}

// A box that does not hold the core: every sheet looks to the same side, and no place inside the box can be right. The core then lies behind the
// sheets, on the side where their normals come together; how fast the normals turn along the sheets gives the distance. One straight axis for the
// whole box, never nearer to it than `gap`, so that no turn closes inside.
static Axis behind(const vector<Probe>& P, double gap) {
    Axis B; if (P.empty()) return B; double lo[2] = {1e9, 1e9}, hi[2] = {-1e9, -1e9}, yy = 0, yx = 0, xx = 0; for (auto& a : P) { lo[0] = min(lo[0], (double)a.y); hi[0] = max(hi[0], (double)a.y); lo[1] = min(lo[1], (double)a.x); hi[1] = max(hi[1], (double)a.x); yy += a.w * a.ny * a.ny; yx += a.w * a.ny * a.nx; xx += a.w * a.nx * a.nx; }
    const double c[2] = {(lo[0] + hi[0]) / 2, (lo[1] + hi[1]) / 2}, t = .5 * atan2(2 * yx, xx - yy), u[2] = {sin(t), cos(t)}, wide = 0.3; double bend = 0, turn = 0;   // u: the direction that most normals share
    for (int it = 0; it < 30; it++) {   // robust line: angle of the normal against the place along the sheet
        double S[5] = {0, 0, 0, 0, 0}; for (auto& a : P) { double p = a.ny * u[0] + a.nx * u[1], q = a.nx * u[0] - a.ny * u[1]; if (p < 0) p = -p, q = -q; double f = atan2(q, p), d = (a.x - c[1]) * u[0] - (a.y - c[0]) * u[1], r = f - bend * d - turn, w = a.w / (1 + r * r / wide / wide); S[0] += w; S[1] += w * d; S[2] += w * d * d; S[3] += w * f; S[4] += w * f * d; }
        double D = S[0] * S[2] - S[1] * S[1]; if (!(D > 1e-9 * S[0] * S[2])) break; bend = (S[0] * S[4] - S[1] * S[3]) / D; turn = (S[3] * S[2] - S[1] * S[4]) / D; }
    const double s = bend < 0 ? -1 : 1, v[2] = {s * (u[0] * cos(turn) - u[1] * sin(turn)), s * (u[1] * cos(turn) + u[0] * sin(turn))}; double R = min(1 / max(1e-5, s * bend), 3 * hypot(hi[0] - lo[0], hi[1] - lo[1])), y, x;
    for (;; R += 32) { y = c[0] - v[0] * R; x = c[1] - v[1] * R; if (hypot(max(0., max(lo[0] - y, y - hi[0])), max(0., max(lo[1] - x, x - hi[1]))) >= gap) break; }
    B.z = {P[P.size() / 2].z}; B.y = {y}; B.x = {x}; return B;
}

// share of the papyrus that looks away from the axis: 1 all of it, 0 as much towards it as away
static double backs(const Axis& A, const vector<Probe>& P) { double s = 0, w = 0; for (auto& a : P) { double y, x; A.at(a.z, y, x); y = a.y - y; x = a.x - x; s += a.w * (y * a.ny + x * a.nx) / (hypot(y, x) + 1e-6); w += a.w; } return s / max(w, 1e-9); }

// A real core has papyrus close by on every side that turns its back on it. Mean of the four worst of 16 directions, within `reach` voxels:
// 0.76 or more in 21 boxes that hold the core of PHerc0139 at least 200 voxels from their rim, 0.14 at most in 171 boxes that do not hold it
static double enclosed(const Axis& A, const vector<Probe>& P, double reach) {
    double s[16] = {}, w[16] = {}, all = 0; for (auto& a : P) { double y, x; A.at(a.z, y, x); y = a.y - y; x = a.x - x; double d = hypot(y, x); if (d >= reach) continue; double q = a.w / (50 + d); int k = (int)((atan2(y, x) + M_PI) * 8 / M_PI) & 15; s[k] += q * max(-1., min(1., (y * a.ny + x * a.nx) / 150)); w[k] += q; all += q; }
    for (int k = 0; k < 16; k++) s[k] /= max(w[k], all / 40 + 1e-9); sort(s, s + 16); return (s[0] + s[1] + s[2] + s[3]) / 4;
}

// Does a side of the box cut through papyrus? Papyrus in the outermost 64 voxels of the worst of the four sides, against the mean of all such slices.
// 0 to 0.13 when the whole outline of a scroll is in the box (three scans), 0.91 or more in 210 boxes cut out of PHerc0139
static double cut(const vector<Probe>& P) {
    double lo[2] = {1e9, 1e9}, hi[2] = {-1e9, -1e9}, s[4] = {}, all = 0; for (auto& a : P) { lo[0] = min(lo[0], (double)a.y); hi[0] = max(hi[0], (double)a.y); lo[1] = min(lo[1], (double)a.x); hi[1] = max(hi[1], (double)a.x); }
    for (auto& a : P) { all += a.w; if (a.y < lo[0] + 64) s[0] += a.w; if (a.y > hi[0] - 64) s[1] += a.w; if (a.x < lo[1] + 64) s[2] += a.w; if (a.x > hi[1] - 64) s[3] += a.w; }
    return max(max(s[0], s[1]) * (hi[0] - lo[0]), max(s[2], s[3]) * (hi[1] - lo[1])) / max(64 * all, 1e-9);
}

// ---------------------------------------------------------------------------------------------------------------------
struct Rel { u32 a, b; i32 d, lo, hi; };   // one vote: W[b] - W[a] = d. It costs lo for every winding below d and hi for every winding above (1/64 units); sorted by a, b, d
static long long cost(const Rel& r, i32 D) { return D < r.d ? (long long)r.lo * (r.d - D) : (long long)r.hi * (D - r.d); }
static Rel vote_of(u32 a, u32 b, i32 d, i32 lo, i32 hi) { return a < b ? Rel{a, b, d, lo, hi} : Rel{b, a, -d, hi, lo}; }
static bool by_rel(const Rel& p, const Rel& q) { return p.a != q.a ? p.a < q.a : p.b != q.b ? p.b < q.b : p.d < q.d; }
static void tidy(vector<Rel>& r) { sort(r.begin(), r.end(), by_rel); size_t n = 0; for (auto& e : r) { if (n && r[n - 1].a == e.a && r[n - 1].b == e.b && r[n - 1].d == e.d) { r[n - 1].lo = min(1 << 24, r[n - 1].lo + e.lo); r[n - 1].hi = min(1 << 24, r[n - 1].hi + e.hi); } else r[n++] = e; } r.resize(n); }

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


// Greedy start: always join the two groups whose offset is surest; votes of joined groups add up. With `parity` offsets count modulo 2.
// It stops at pairs less sure than `least`; `group` receives the group of every node
static vector<i32> greedy(u32 n, const vector<Rel>& rel, float mu, float rho, bool parity = false, float least = -1e9f, vector<u32>* group = nullptr) {
    auto wrap = [&](i32 d) { return parity ? d & 1 : d; };
    PairTable T; size_t pairs = 0; for (size_t i = 0; i < rel.size(); i++) pairs += !i || rel[i].a != rel[i - 1].a || rel[i].b != rel[i - 1].b; T.init(pairs + 16); vector<vector<u32>> adj(n);
    struct Q { float m; u32 a, b; bool operator<(const Q& o) const { return m != o.m ? m < o.m : a != o.a ? a > o.a : b > o.b; } }; priority_queue<Q> pq;
    auto score = [&](const Vote& v) { int d; float o, b = best(v, d, o); return b >= rho * (b + o) && b > mu * o ? b - mu * o : b / (b + o) - 2; };   // contradictory pairs wait until everything else is done
    for (size_t i = 0; i < rel.size();) { auto* p = T.get(rel[i].a, rel[i].b); u32 a = rel[i].a, b = rel[i].b; for (; i < rel.size() && rel[i].a == a && rel[i].b == b; i++) vote(p->v, rel[i].d, (rel[i].lo + rel[i].hi) / 128.f); adj[a].push_back(b); adj[b].push_back(a); pq.push({score(p->v), a, b}); }
    vector<u32> pa(n); vector<i32> pot(n, 0); iota(pa.begin(), pa.end(), 0);
    auto find = [&](u32 x, i32& p) { u32 r = x; i32 q = 0; while (pa[r] != r) { q += pot[r]; r = pa[r]; } p = q; while (pa[x] != r && x != r) { u32 nx = pa[x]; i32 k = q - pot[x]; pa[x] = r; pot[x] = q; q = k; x = nx; } return r; };
    vector<u32> mark(n, 0xffffffffu);
    while (!pq.empty()) {
        Q q = pq.top(); pq.pop(); if (q.m < least) break; if (pa[q.a] != q.a || pa[q.b] != q.b) continue; auto* p = T.find(q.a, q.b); if (!p || score(p->v) != q.m) continue;
        int d; float o; best(p->v, d, o); u32 A = q.a, B = q.b; T.erase(p);   // W[b] - W[a] = d
        if (adj[A].size() < adj[B].size()) { swap(A, B); d = -d; }
        pa[B] = A; pot[B] = d; i32 dummy; vector<u32> lst; lst.swap(adj[B]); mark[A] = B; mark[B] = B;
        for (u32 c0 : lst) {
            u32 C = find(c0, dummy); if (mark[C] == B) continue; mark[C] = B; auto* e = B < C ? T.find(B, C) : T.find(C, B); if (!e) continue; Vote v = e->v; if (B > C) for (auto& x : v.d) x = -x; T.erase(e);   // now W[c] - W[b]
            auto* g = A < C ? T.get(A, C) : T.get(C, A); int f = A < C ? 1 : -1; for (int i = 0; i < 4; i++) vote(g->v, wrap(f * (v.d[i] + d)), v.w[i]); g->v.rest += v.rest; adj[A].push_back(C); adj[C].push_back(A); pq.push({score(g->v), min(A, C), max(A, C)});
        }
        mark[A] = 0xffffffffu;
    }
    vector<i32> W(n); for (u32 i = 0; i < n; i++) { find(i, W[i]); W[i] = wrap(W[i]); } if (group) { group->resize(n); for (u32 i = 0; i < n; i++) { i32 q; (*group)[i] = find(i, q); } } return W;
}

// Exact descent. The misfit is convex in every difference W[b] - W[a], so when no set of nodes can be moved by one winding with a
// gain, no better answer exists. The best set to move is a minimum cut. With `tol` it stops early: after two rounds in a row that
// gain less than this share of the best round.
static void descend(u32 n, const vector<Rel>& rel, vector<i32>& W, int rounds, double tol = 0) {
    vector<u32> st; for (u32 i = 0; i < rel.size(); i++) if (!i || rel[i].a != rel[i - 1].a || rel[i].b != rel[i - 1].b) st.push_back(i); st.push_back(rel.size()); vector<MinCut::Pair> P(st.size() - 1); vector<MinCut::Big> t; MinCut M;
    double most = 0; int idle = 0;
    for (int r = 0; r < rounds; r++) {
        const int step = r & 1 ? -1 : 1; t.assign(n, 0); bool any = false;
        for (size_t i = 0; i < P.size(); i++) {
            u32 a = rel[st[i]].a, b = rel[st[i]].b; i32 D = W[b] - W[a]; long long ma = 0, mb = 0;   // change of misfit if only a moves, if only b moves (ma + mb >= 0)
            for (u32 k = st[i]; k < st[i + 1]; k++) { long long c = cost(rel[k], D); ma += cost(rel[k], D - step) - c; mb += cost(rel[k], D + step) - c; }
            auto cap = [](long long v) { return (i32)min<long long>(v, 0x3fffffff); }; if (ma < 0) { t[a] -= ma; t[b] += ma; any = true; P[i] = {a, b, 0, cap(ma + mb)}; } else if (mb < 0) { t[b] -= mb; t[a] += mb; any = true; P[i] = {a, b, cap(ma + mb), 0}; } else P[i] = {a, b, cap(ma), cap(mb)};
        }
        u32 c = 0; if (any) { M.build(n, P); M.run(t); for (u32 i = 0; i < n; i++) c += M.side(i); }
        if (!c) break;   // to raise a set and to lower the rest is the same: one cut without a gain ends it
        long long last = 0; int k = 1; for (;; k++) {   // the same set may gain from going further: the misfit along k is convex too
            long long e = 0; for (auto& x : rel) { int s = M.side(x.b) - M.side(x.a); if (s) { i32 D = W[x.b] - W[x.a]; e += cost(x, D + s * step * k) - cost(x, D); } } if (e >= last) { k--; break; } last = e;
        }
        for (u32 i = 0; i < n; i++) if (M.side(i)) W[i] += step * k;
        if (getenv("SHEETS_VERBOSE") && n > 1000) fprintf(stderr, "  move %+d: %u of %u, gain %.1f\n", step * k, c, n, -last / 64.);
        most = max(most, (double)-last); idle = -last < tol * most ? idle + 1 : 0; if (idle == 2) break;
    }
}

// The same from coarse to fine: atoms joined by the strongest votes that already hold move as one at first, so that whole regions find
// their winding on a small graph. The last level is always the full graph, so the answer is exact.
static void settle(u32 n, const vector<Rel>& rel, vector<i32>& W, int rounds, bool fine, double tol = 0) {
    vector<u32> ord; ord.reserve(rel.size()); for (u32 i = 0; i < rel.size(); i++) ord.push_back(i); sort(ord.begin(), ord.end(), [&](u32 a, u32 b) { i32 p = min(rel[a].lo, rel[a].hi), q = min(rel[b].lo, rel[b].hi); return p != q ? p > q : a < b; });
    for (u32 cap : {400u, 20u}) {
        if (n < cap * 50) continue; vector<u32> p(n), size(n, 1); iota(p.begin(), p.end(), 0); auto root = [&](u32 x) { while (p[x] != x) x = p[x] = p[p[x]]; return x; };
        for (u32 i : ord) { auto& r = rel[i]; if (min(r.lo, r.hi) < 32 || W[r.b] - W[r.a] != r.d) continue; u32 a = root(r.a), b = root(r.b); if (a == b || size[a] + size[b] > cap) continue; if (a > b) swap(a, b); p[b] = a; size[a] += size[b]; }
        vector<u32> id(n); u32 k = 0; for (u32 i = 0; i < n; i++) if (p[i] == i) id[i] = k++; vector<i32> base(k); for (u32 i = 0; i < n; i++) { u32 r = root(i); if (r == i) base[id[i]] = W[i]; } for (u32 i = 0; i < n; i++) if (p[i] != i) id[i] = id[root(i)];
        vector<Rel> c; for (auto& r : rel) { u32 a = id[r.a], b = id[r.b]; if (a == b) continue; i32 d = r.d - (W[r.b] - base[b]) + (W[r.a] - base[a]); c.push_back(vote_of(a, b, d, r.lo, r.hi)); } tidy(c);
        auto w = base; if (getenv("SHEETS_VERBOSE")) fprintf(stderr, "  %u pieces\n", k); descend(k, c, w, rounds, tol); for (u32 i = 0; i < n; i++) W[i] += w[id[i]] - base[id[i]];
    }
    if (fine) descend(n, rel, W, rounds, tol);
}

struct Param { int spin; float same, stack, mu, rho; int rounds; float soft, power, conf, touch; int threads, runs; float sigma; int wave; float next, face, tol, noise; int doubt; };

static float trust(float gap, float pitch, const Param& P) { float r = gap / (pitch * P.soft); return r <= 1 ? 1 : powf(r, -P.power); }   // a gap much wider than usual may hide a sheet that the prediction missed

// Reruns with disturbed evidence show which contacts the answer hinges on. The disturbance is a log-normal factor per place
// (cubes of `wave` voxels) and per kind of vote, a pure function of its arguments.
static float disturb(const float* c, int kind, int run, const Param& P) {
    if (!run) return 1; u64 h = 0x9E3779B97F4A7C15ull * (run * 4 + kind); for (int k = 0; k < 3; k++) { h ^= (u64)(long long)floorf(c[k] / P.wave + 0.37f * run) + 0x9E3779B97F4A7C15ull + (h << 6) + (h >> 2); h *= 0xBF58476D1CE4E5B9ull; h ^= h >> 29; }
    double a = ((h >> 12) + 0.5) / 4503599627370496., b = ((h * 0x94D049BB133111EBull >> 12) + 0.5) / 4503599627370496.; return exp(P.sigma * sqrt(-2 * log(a)) * cos(6.283185307179586 * b));
}

// What a contact says. "They touch and line up": the same winding. "b is the next surface on that side of a": at least one winding
// further, for certain; exactly one only if the prediction has not missed a sheet in between, and a wide gap makes that less likely.
struct Weights { i32 d[3], lo[3], hi[3]; };   // same, up, down
static Weights weigh(const Edge& e, float ta, float tb, int siga, int spin, float pitch, const Param& P) {
    Weights q; int k = spin * (int)lrintf((ta - tb) / 6.2831853f); q.d[0] = k; q.d[1] = k + siga; q.d[2] = k - siga; q.lo[0] = q.hi[0] = lrintf(64 * P.same * e.same);
    for (int i = 1; i < 3; i++) { float w = i == 1 ? e.up : e.down, g = i == 1 ? e.gup : e.gdown; i32 sure = lrintf(64 * P.stack * w), next = lrintf(64 * P.stack * P.next * w * trust(g / max(w, 1e-6f), pitch, P)); if (q.d[i] > k) { q.lo[i] = sure; q.hi[i] = next; } else { q.hi[i] = sure; q.lo[i] = next; } } return q;
}

// Small files that let a killed run go on: a whole file or none, checked by its size
static void put(const string& path, const void* p, size_t bytes) { { File f(path + ".tmp", "wb"); f.write((const u8*)p, bytes); f.close(); } if (rename((path + ".tmp").c_str(), path.c_str())) throw runtime_error("rename failed"); }
static bool get(const string& path, void* p, size_t bytes) { FILE* f = fopen(path.c_str(), "rb"); if (!f) return false; bool ok = fread(p, 1, bytes, f) == bytes && fgetc(f) == EOF; fclose(f); return ok; }

struct Uf { vector<u32> p; vector<u8> s; Uf(size_t n) : p(n), s(n, 0) { iota(p.begin(), p.end(), 0); }
    u32 find(u32 x, int& par) { u32 r = x; int q = 0; while (p[r] != r) { q ^= s[r]; r = p[r]; } par = q; while (p[x] != r && x != r) { u32 n = p[x]; int k = q ^ s[x]; p[x] = r; s[x] = q; q = k; x = n; } return r; }
    u32 root(u32 x) { while (p[x] != x) x = p[x] = p[p[x]]; return x; } };

struct Scroll {
    BlockSet S; vector<string> link; Axis axis; Param P; u32 n = 0; vector<float> th, area; vector<i8> sig; vector<u32> node; vector<i32> off; vector<i32> W; vector<u8> conf; double kept = 0, lost = 0;
    struct Layer { size_t lo, hi; }; vector<Layer> layer; vector<u32> level; bool outside = false;   // blocks that start at the same z; level of every block

    vector<u8> dead;   // no papyrus: the thick straight walls along x or y which the prediction shows where a masked volume ends, and crumbs that touch nothing
    vector<u32> lead;   // crumbs (two atoms out of three, but little area) go with the piece that they touch most. All others lead themselves
    void probes(vector<Probe>& all) const {
        const u32 every = 1 + n / 1500000; vector<vector<Probe>> pb(S.file.size()); parallel(S.file.size(), P.threads, [&](size_t b) { vector<Atom> a; S.atoms(b, a); for (u32 i = 0; i < a.size(); i++) { u32 g = S.base[b] + i; if ((i * 2654435761u >> 8) % every || a[i].area < 300 || dead[g]) continue; float q = hypotf(a[i].n[1], a[i].n[2]); if (q > 0.5f) pb[b].push_back({a[i].c[0], a[i].c[1], a[i].c[2], sig[g] * a[i].n[1] / q, sig[g] * a[i].n[2] / q, a[i].area}); } }); all.clear(); for (auto& v : pb) all.insert(all.end(), v.begin(), v.end());
    }
    void read_atoms(bool own_axis) {
        n = S.base.back(); th.resize(n); area.resize(n); dead.assign(n, 0); sig.assign(n, 1); vector<Probe> all; parallel(S.file.size(), P.threads, [&](size_t b) { vector<Atom> a; vector<SurfelQ> q; S.atoms(b, a); S.surfels(b, q); for (u32 i = 0; i < a.size(); i++) { area[S.base[b] + i] = a[i].area; float v = 0; for (u32 k = 0; k < a[i].count; k++) v += q[a[i].first + k].cnt; dead[S.base[b] + i] = v > 4.4f * a[i].area && fabsf(a[i].n[0]) < .2f && max(fabsf(a[i].n[1]), fabsf(a[i].n[2])) > .95f; } });
        if (own_axis) { probes(all); axis = find_axis(all, 400); if (axis.z.empty()) throw runtime_error("too little papyrus to find the axis: give one"); } look_out(); if (!own_axis) return; for (int k = 0; k < 2; k++) { probes(all); find_core(axis, all); look_out(); }
        probes(all); sort(all.begin(), all.end(), by_place); Axis in = axis; double q = backs(in, all), ring = enclosed(in, all, 400), side = cut(all); axis = behind(all, 150); look_out(); probes(all); double o = backs(axis, all);
        outside = ring < 0.4 && !(side < 0.5 && q > o);   // the core of a crushed scroll may be flat, but it is in the box if no side of the box cuts papyrus
        if (getenv("SHEETS_VERBOSE")) fprintf(stderr, "core in the box: %.3f look away from it, %.2f on its worst sides; sides of the box cut papyrus: %.2f; core behind the box, y %.0f x %.0f: %.3f. Taken: %s\n", q, ring, side, axis.y[0], axis.x[0], o, outside ? "behind" : "in"); if (getenv("SHEETS_AXIS_ONLY")) throw runtime_error("axis only");
        if (!outside) { axis = in; look_out(); }
    }
    void crumbs(u32 few, float least) {
        lead.resize(n); parallel(S.file.size(), P.threads, [&](size_t b) {
            vector<Atom> a; S.atoms(b, a); const u32 o = S.base[b], m = a.size(); struct Hold { float w; u32 a, b; }; vector<Hold> v; for (auto& x : read_links(link[b])) if (x.same > 0 && x.a >= o && x.b < o + m && !dead[x.a] && !dead[x.b]) v.push_back({x.same, x.a - o, x.b - o});
            sort(v.begin(), v.end(), [](const Hold& x, const Hold& y) { return x.w != y.w ? x.w > y.w : x.a != y.a ? x.a < y.a : x.b < y.b; }); vector<u32> p(m), top(m); vector<float> sum(m); vector<u8> big(m); for (u32 i = 0; i < m; i++) { p[i] = top[i] = i; sum[i] = a[i].area; big[i] = a[i].count > few; } auto root = [&](u32 x) { while (p[x] != x) x = p[x] = p[p[x]]; return x; };
            for (auto& x : v) { u32 i = root(x.a), j = root(x.b); if (i == j || (big[i] && big[j])) continue; if (big[j] > big[i] || (big[i] == big[j] && a[top[j]].area > a[top[i]].area)) swap(i, j); p[j] = i; sum[i] += sum[j]; }   // the root keeps its leader
            for (u32 i = 0; i < m; i++) { u32 r = root(i); lead[o + i] = o + top[r]; if (!big[r] && sum[r] < least) dead[o + i] = 1; } });
    }
    i32 turn(u32 a, u32 b, int spin) const { return spin * (int)lrintf((th[a] - th[b]) / 6.2831853f); }   // W[b] - W[a] if both lie on one sheet
    void look_out() { vector<float> out(n); parallel(S.file.size(), P.threads, [&](size_t b) { vector<Atom> a; S.atoms(b, a); for (u32 i = 0; i < a.size(); i++) { double cy, cx; axis.at(a[i].c[0], cy, cx); double dy = a[i].c[1] - cy, dx = a[i].c[2] - cx; u32 g = S.base[b] + i; th[g] = atan2(dy, dx); out[g] = a[i].area * (dy * a[i].n[1] + dx * a[i].n[2]) / (sqrt(dy * dy + dx * dx) + 1e-6); } }); orient(out); }
    // Normals of the whole scroll made consistent; + is the side that looks away from the axis. First along the papyrus: contacts that line up keep
    // the side, and carry it around folds. Then from sheet to sheet: neighbours look the same way, except where a scroll was pressed flat and faces
    // itself along its core or a fold. All votes there fail together, so any two sheets have one voice, however large the place where they meet.
    // One layer of blocks at a time, then the layers with each other by the same rule, so that the memory does not grow with the length of the scroll.
    void orient(const vector<float>& out) {
        const size_t B = S.file.size(); struct Al { float same, stack; u32 a, b; }; vector<u32> comp(n), first(B + 1, 0); vector<u8> par(n);
        auto sided = [&](size_t b) { vector<Al> v; for (auto& x : read_links(link[b])) if (x.align != 0 && !dead[x.a] && !dead[x.b]) { float t = x.align / (x.same + x.up + x.down); v.push_back({x.same * t, (x.up + x.down) * t, x.a, x.b}); } return v; };
        parallel(B, P.threads, [&](size_t b) {
            const u32 o = S.base[b], m = S.base[b + 1] - o; vector<Al> v; for (auto& x : sided(b)) if (x.a >= o && x.b < o + m && x.same != 0) v.push_back(x);
            sort(v.begin(), v.end(), [](const Al& x, const Al& y) { return fabsf(x.same) != fabsf(y.same) ? fabsf(x.same) > fabsf(y.same) : x.a != y.a ? x.a < y.a : x.b < y.b; }); Uf uf(m); vector<u32> size(m, 1), id(m); u32 k = 0;
            for (auto& x : v) { int p, q; u32 a = uf.find(x.a - o, p), c = uf.find(x.b - o, q); if (a != c && size[a] + size[c] <= 40) { uf.p[c] = a; uf.s[c] = p ^ q ^ (x.same < 0); size[a] += size[c]; } }
            for (u32 i = 0; i < m; i++) if (uf.p[i] == i) id[i] = k++; first[b + 1] = k; for (u32 i = 0; i < m; i++) { int p; comp[o + i] = id[uf.find(i, p)]; par[o + i] = p; } });
        for (size_t b = 0; b < B; b++) { first[b + 1] += first[b]; for (u32 i = S.base[b]; i < S.base[b + 1]; i++) comp[i] += first[b]; } u32 N = first[B];
        // votes between the groups of the blocks [lo, hi): along the papyrus, and in stage 1 also from sheet to sheet
        auto votes = [&](int stage, size_t lo, size_t hi) {
            const u32 from = S.base[lo], to = S.base[hi]; vector<vector<Rel>> part(hi - lo); parallel(hi - lo, P.threads, [&](size_t i) { auto& v = part[i]; for (auto& x : sided(lo + i)) { if (min(x.a, x.b) < from || max(x.a, x.b) >= to) continue; u32 a = comp[x.a], c = comp[x.b]; if (a != c) for (int k = 0; k <= stage; k++) { float w = k ? x.stack : x.same; if (w == 0) continue; i32 z = lrintf(64 * fabsf(w)); v.push_back(vote_of(a, c, (par[x.a] ^ par[x.b] ^ (w < 0)) + 2 * k, z, z)); v.back().d = ((v.back().d & 1) | 2 * k); } } tidy(v); v.shrink_to_fit(); });
            vector<Rel> r; for (auto& v : part) { r.insert(r.end(), v.begin(), v.end()); vector<Rel>().swap(v); } tidy(r); for (auto& x : r) if (x.d > 1) { x.d &= 1; x.lo = x.hi = min(x.lo, 64 * 30); } if (stage) tidy(r); return r; };
        auto join = [&](int stage, size_t lo, size_t hi, float rho, float least) {   // only groups with a vote take part; a joined group keeps the number of one of its members
            auto r = votes(stage, lo, hi); vector<u32> id; for (auto& x : r) { id.push_back(x.a); id.push_back(x.b); } sort(id.begin(), id.end()); id.erase(unique(id.begin(), id.end()), id.end()); id.shrink_to_fit(); auto at = [&](u32 c) { return (u32)(lower_bound(id.begin(), id.end(), c) - id.begin()); };
            for (auto& x : r) { x.a = at(x.a); x.b = at(x.b); } vector<u32> g; auto s = greedy(id.size(), r, 1, rho, true, least, &g); vector<Rel>().swap(r);
            parallel(hi - lo, P.threads, [&](size_t i) { for (u32 j = S.base[lo + i]; j < S.base[lo + i + 1]; j++) { u32 k = at(comp[j]); if (k < id.size() && id[k] == comp[j]) { par[j] ^= s[k]; comp[j] = id[g[k]]; } } }); };
        for (auto& l : layer) { join(0, l.lo, l.hi, 0.8f, 6); join(1, l.lo, l.hi, 0.6f, -1e9f); give_back(); } if (layer.size() > 1) join(1, 0, B, 0.6f, -1e9f);
        vector<double> sum(N, 0); for (u32 i = 0; i < n; i++) sum[comp[i]] += par[i] ? -out[i] : out[i]; for (u32 i = 0; i < n; i++) sig[i] = (sum[comp[i]] < 0) ^ par[i] ? -1 : 1;
    }
    // votes among the nodes of the window [lo, hi) of blocks; run > 0: disturbed
    void relations(int spin, size_t lo, size_t hi, int run, vector<Rel>& r) const {
        const u32 from = S.base[lo], to = S.base[hi]; vector<vector<Rel>> part(hi - lo); auto one = [&](size_t i) {
            size_t b = lo + i; auto e = read_links(link[b]); auto& v = part[i]; vector<Atom> at; if (run) S.atoms(b, at); v.reserve(e.size() * 3 / 2);
            for (auto& x : e) { if (x.a < from || x.b >= to || x.b < from || x.a >= to || node[x.a] == node[x.b] || dead[x.a] || dead[x.b]) continue; auto q = weigh(x, th[x.a], th[x.b], sig[x.a], spin, S.pitch, P); u32 a = node[x.a], c = node[x.b];
                float f[3] = {1, 1, 1}, z = calm.empty() ? 1 : min(calm[x.a], calm[x.b]) / 255.f; if (run) { u32 l = x.a >= S.base[b] && x.a < S.base[b + 1] ? x.a : x.b; const float* p = at[l - S.base[b]].c; for (int k = 0; k < 3; k++) f[k] = disturb(p, k, run, P); }
                for (int k = 0; k < 3; k++) if (q.lo[k] + q.hi[k] > 0) { bool up = q.d[k] > q.d[0]; i32 lo = min(1e7f, z * q.lo[k] * f[!k ? 0 : up ? 1 : 2]), hi = min(1e7f, z * q.hi[k] * f[!k ? 0 : up ? 2 : 1]); v.push_back(vote_of(a, c, q.d[k] + off[x.a] - off[x.b], lo, hi)); } } tidy(v); };
        if (run) for (size_t i = 0; i < hi - lo; i++) one(i); else parallel(hi - lo, P.threads, one);   // reruns are spread over the threads as a whole
        size_t t = 0; for (auto& v : part) t += v.size(); r.clear(); r.reserve(t); for (auto& v : part) { r.insert(r.end(), v.begin(), v.end()); vector<Rel>().swap(v); } tidy(r);
    }
    // Places where the evidence contradicts itself weigh less. Every block is solved alone, where no turn closes and clean papyrus leaves nothing
    // unexplained; what stays unexplained in a cube of 192 voxels tells how far to trust it. When the way around the scroll does not add up, the
    // break then falls in the mess and not in the clean sheets.
    vector<u8> calm;
    void find_calm(const string& state) {
        if (P.noise <= 0) return; vector<u8> c(n, 255); if (get(state + ".calm", c.data(), n)) { calm.swap(c); return; }
        node.resize(n); off.resize(n); W.assign(n, 0); parallel(S.file.size(), P.threads, [&](size_t b) {
            const u32 A = S.base[b], E = S.base[b + 1]; vector<Atom> at; S.atoms(b, at); auto e = read_links(link[b]); vector<int> cube(E - A); double lost[27], all[27], share[27]; fill(share, share + 27, 1.); for (u32 i = 0; i < E - A; i++) { int q = 0; for (int k = 0; k < 3; k++) q = q * 3 + min(2, max(0, (int)((at[i].c[k] - S.head[b].origin[k]) / 192))); cube[i] = q; }
            for (int spin : {1, -1}) {   // the wrong handedness shows only around the axis
                u32 N = 0; for (u32 i = A; i < E; i++) if (lead[i] == i && !dead[i]) { node[i] = N++; off[i] = 0; } for (u32 i = A; i < E; i++) if (lead[i] != i || dead[i]) { node[i] = dead[i] ? 0 : node[lead[i]]; off[i] = dead[i] ? 0 : turn(lead[i], i, spin); } if (!N) return;
                vector<Rel> r; relations(spin, b, b + 1, 0, r); auto w = greedy(N, r, P.mu, P.rho); settle(N, r, w, P.rounds, true, P.tol); for (int k = 0; k < 27; k++) lost[k] = 0, all[k] = 64 * 40;
                for (auto& x : e) { if (x.a < A || x.b >= E || x.b < A || x.a >= E || dead[x.a] || dead[x.b]) continue; auto q = weigh(x, th[x.a], th[x.b], sig[x.a], spin, S.pitch, P); i32 D = w[node[x.b]] + off[x.b] - w[node[x.a]] - off[x.a]; for (int k = 0; k < 3; k++) for (u32 j : {x.a, x.b}) { all[cube[j - A]] += q.lo[k] + q.hi[k]; lost[cube[j - A]] += D < q.d[k] ? q.lo[k] : D > q.d[k] ? q.hi[k] : 0; } }
                for (int k = 0; k < 27; k++) share[k] = min(share[k], lost[k] / all[k]);
            }
            for (u32 i = 0; i < E - A; i++) { double q = share[cube[i]] / P.noise; c[A + i] = max(1L, lrint(255 / (1 + q * q))); } });
        if (getenv("SHEETS_VERBOSE")) { double s = 0; size_t low = 0; for (u8 x : c) { s += x; low += x < 128; } fprintf(stderr, "calm: mean %.3f, %.3f of the atoms below one half\n", s / 255 / n, (double)low / n); } put(state + ".calm", c.data(), n); calm.swap(c);
    }
    void find_layers() { level.clear(); for (size_t b = 0; b < S.file.size(); b++) { if (!b || S.head[b].origin[0] != S.head[b - 1].origin[0]) layer.push_back({b, b}); layer.back().hi = b + 1; level.push_back(layer.size() - 1); } }
    u32 level_of(u32 atom) const { return level[upper_bound(S.base.begin(), S.base.end(), atom) - S.base.begin() - 1]; }

    // Solve the layers l .. top, with layer l - 1 held if `hold`. Every rerun with disturbed evidence then leaves its mark on each
    // atom: by how many windings it moved. Atoms with the same marks move together whatever the disturbance.
    vector<i8> mark; u32 group(u32 atom) const { return min<u32>(level_of(atom), layer.size() > 1 ? layer.size() - 2 : 0); }   // the last two layers are solved together
    void window(int spin, u32 l, u32 top, u32 done, bool hold, int runs, bool fine = true, const string& state = "") {
        const size_t lo = layer[hold ? l - 1 : l].lo, mid = layer[l].lo, hi = layer[top].hi; const u32 A = S.base[mid], E = S.base[hi], D = S.base[layer[done].hi]; u32 N = 1; for (u32 i = S.base[lo]; i < A; i++) { node[i] = 0; off[i] = W[i]; } for (u32 i = A; i < E; i++) if (lead[i] == i && !dead[i]) { node[i] = N++; off[i] = 0; }
        for (u32 i = A; i < E; i++) if (lead[i] != i || dead[i]) { node[i] = dead[i] ? 0 : node[lead[i]]; off[i] = dead[i] ? 0 : turn(lead[i], i, spin); }
        vector<i32> w(N); if (state.empty() || !get(state + ".base", w.data(), N * 4)) {
            vector<Rel> r; relations(spin, lo, hi, 0, r); w = greedy(N, r, P.mu, P.rho); settle(N, r, w, P.rounds, fine, P.tol / 10); if (!state.empty()) put(state + ".base", w.data(), N * 4); if (getenv("SHEETS_VERBOSE")) fprintf(stderr, "layers %u-%u: %u atoms, %u pieces, %zu votes, %.0f processor s so far\n", l, top, E - A, N - 1, r.size(), clock() / 1e6);
        }
        for (u32 i = A; i < E; i++) W[i] = w[node[i]] - w[0] + off[i]; if (!runs) return;
        parallel(runs, min(P.threads, 3), [&](size_t k) {
            vector<i32> v = w; string f = state + ".run" + to_string(k); if (state.empty() || !get(f, v.data(), N * 4)) { vector<Rel> q; relations(spin, lo, hi, k + 1, q); settle(N, q, v, P.rounds, true, P.tol); if (getenv("SHEETS_VERBOSE")) fprintf(stderr, "rerun %zu done, %.0f processor s so far\n", k, clock() / 1e6); if (!state.empty()) put(f, v.data(), N * 4); }
            for (u32 i = A; i < D; i++) mark[(size_t)i * runs + k] = max(-127, min(127, v[node[i]] - v[0] - w[node[i]] + w[0]));
        });
    }
    bool together(u32 a, u32 b) const {
        const int R = P.runs; const u32 p = group(a), q = group(b); const i8 *x = &mark[(size_t)a * R], *y = &mark[(size_t)b * R]; int c = 0;
        for (int k = 0; k < R; k++) c += p == q ? x[k] != y[k] : (p > q ? x : y)[k] != 0; return c < P.doubt;   // in another group the lower one was held
    }
    // One file per finished step, so that a killed run goes on from there
    void solve(const string& state) {
        const u32 L = layer.size(), R = P.runs; W.assign(n, 0); node.resize(n); off.resize(n); mark.assign((size_t)n * R, 0); u32 l = 0; auto name = [&](u32 l) { char t[16]; snprintf(t, sizeof t, ".step%03u", l); return state + t; };
        auto range = [&](u32 l) { return make_pair(S.base[layer[l].lo], S.base[layer[l + 1 >= L - 1 ? L - 1 : l].hi]); };
        find_calm(state); W.assign(n, 0); i32 key[3]; if (get(state + ".spin", key, 12) && (u32)key[0] == n) { P.spin = key[1]; lead_ = key[2]; } if (!P.spin) P.spin = handedness(); key[0] = n; key[1] = P.spin; key[2] = lead_; put(state + ".spin", key, 12);
        for (bool last = false; !last; l++) {
            u32 top = min(l + 1, L - 1); last = top == L - 1; auto r = range(l); size_t m = r.second - r.first; vector<u8> buf(m * (4 + R)); string f = name(l);
            if (get(f, buf.data(), buf.size())) { memcpy(&W[r.first], buf.data(), 4 * m); memcpy(mark.data() + (size_t)r.first * R, buf.data() + 4 * m, m * R); continue; }
            give_back(); window(P.spin, l, top, last ? top : l, l > 0, R, true, f); memcpy(buf.data(), &W[r.first], 4 * m); memcpy(buf.data() + 4 * m, mark.data() + (size_t)r.first * R, m * R); put(f, buf.data(), buf.size()); remove((f + ".base").c_str()); for (u32 k = 0; k < R; k++) remove((f + ".run" + to_string(k)).c_str());
        }
        balance(P.spin, 0, S.file.size());
    }
    void balance(int spin, size_t lo, size_t hi) {   // how much of the evidence agrees with the answer
        const u32 from = S.base[lo], to = S.base[hi]; vector<array<double, 2>> kl(hi - lo, {0, 0}); parallel(hi - lo, P.threads, [&](size_t i) { auto e = read_links(link[lo + i]); for (auto& x : e) { if (x.a < from || x.b >= to || x.b < from || x.a >= to || dead[x.a] || dead[x.b]) continue; auto q = weigh(x, th[x.a], th[x.b], sig[x.a], spin, S.pitch, P); i32 D = W[x.b] - W[x.a]; for (int k = 0; k < 3; k++) { kl[i][0] += D >= q.d[k] ? q.lo[k] : 0; kl[i][0] += D <= q.d[k] ? q.hi[k] : 0; kl[i][1] += D < q.d[k] ? q.lo[k] : D > q.d[k] ? q.hi[k] : 0; } } }); kept = lost = 0; for (auto& x : kl) { kept += x[0]; lost += x[1]; }
    }
    i32 lead_ = -1;   // millionths of the evidence by which one sense explains more than the other; -1: the sense was given
    int handedness() {   // which way the scroll is wound: solve up to five full layers of blocks both ways, roughly
        auto size = [&](u32 l) { return S.base[layer[l].hi] - S.base[layer[l].lo]; }; vector<u32> pick; const u32 L = layer.size(), k = min(L, 5u); for (u32 g = 0; g < k; g++) { u32 m = g * L / k; for (u32 l = m; l < (g + 1) * L / k; l++) if (size(l) > size(m)) m = l; pick.push_back(m); } double q[2] = {0, 0}, all = 0;
        for (u32 l : pick) for (int k = 0; k < 2; k++) { int s = k ? -1 : 1; window(s, l, l, l, false, 0, false); balance(s, layer[l].lo, layer[l].hi); q[k] += lost; all += (kept + lost) / 2; if (getenv("SHEETS_VERBOSE")) fprintf(stderr, "layer %u, handedness %+d: %.4f of the evidence kept\n", l, s, kept / (kept + lost)); } lead_ = lrint(1e6 * fabs(q[0] - q[1]) / max(all, 1.)); return q[0] <= q[1] ? 1 : -1;
    }
    // atoms -> sheets: consistent contacts between atoms that agree with their surroundings
    void sheets(const string& out, double* info) {
        const int spin = P.spin; const size_t B = S.file.size(); vector<i32>().swap(off); vector<u8>().swap(calm); conf.resize(n); { vector<float> ok(n, 0), all(n, 0);
        for (size_t b = 0; b < B; b++) for (auto& x : read_links(link[b])) { if (dead[x.a] || dead[x.b]) continue; auto q = weigh(x, th[x.a], th[x.b], sig[x.a], spin, S.pitch, P); i32 D = W[x.b] - W[x.a]; for (int k = 0; k < 3; k++) for (u32 j : {x.a, x.b}) { all[j] += q.lo[k] + q.hi[k]; ok[j] += (D >= q.d[k] ? q.lo[k] : 0) + (D <= q.d[k] ? q.hi[k] : 0); } }
        for (u32 i = 0; i < n; i++) conf[i] = all[i] > 0 ? (u8)lrintf(255 * ok[i] / all[i]) : 0; } Uf uf(n); const int cm = lrintf(255 * P.conf), tm = lrintf(64 * P.touch);
        // Strongest contact first. Two atoms that lie face to face although the solution puts them on the same winding, or in the wrong order, never
        // end up in one sheet, so no sheet can pass in front of itself without its winding number having moved on.
        struct Join { float w; u32 a, b; }; vector<Join> jo; vector<pair<u32, u32>> foe;
        for (size_t b = 0; b < B; b++) for (auto& x : read_links(link[b])) {
            if (conf[x.a] < cm || conf[x.b] < cm) continue; auto q = weigh(x, th[x.a], th[x.b], sig[x.a], spin, S.pitch, P); i32 D = W[x.b] - W[x.a] - q.d[0]; if (!D && q.lo[0] >= tm && together(x.a, x.b)) { jo.push_back({x.same, x.a, x.b}); continue; }
            float over = D * sig[x.a] <= 0 ? x.up : 0, under = D * sig[x.a] >= 0 ? x.down : 0; if (P.face > 0 && max(over, under) >= P.face && max(over, under) > x.same) { foe.push_back({x.a, x.b}); foe.push_back({x.b, x.a}); }
        }
        sort(jo.begin(), jo.end(), [](const Join& x, const Join& y) { return x.w != y.w ? x.w > y.w : x.a != y.a ? x.a < y.a : x.b < y.b; }); size_t refused = 0;
        vector<i8>().swap(mark); sort(foe.begin(), foe.end()); foe.erase(unique(foe.begin(), foe.end()), foe.end()); const u32 none = 0xffffffffu; vector<u32> head(n, none), tail(n, none), count(n, 0), next(foe.size(), none);   // the foes of a sheet: a chain through `foe`
        for (u32 i = 0; i < foe.size(); i++) { u32 a = foe[i].first; if (head[a] == none) head[a] = i; else next[tail[a]] = i; tail[a] = i; count[a]++; }
        for (auto& j : jo) {
            u32 a = uf.root(j.a), c = uf.root(j.b); if (a == c) continue; if (count[a] < count[c]) swap(a, c);
            bool face = false; for (u32 i = head[c]; i != none && !face; i = next[i]) face = uf.root(foe[i].second) == a; if (face) { refused++; continue; }
            u32 r = min(a, c), o = max(a, c); uf.p[o] = r; if (head[o] == none) continue; if (head[r] == none) head[r] = head[o]; else next[tail[r]] = head[o]; tail[r] = tail[o]; count[r] += count[o];
        }
        vector<pair<u32, u32>>().swap(foe); for (auto v : {&head, &tail, &count, &next}) vector<u32>().swap(*v);
        if (getenv("SHEETS_VERBOSE")) fprintf(stderr, "%zu contacts, %zu refused\n", jo.size(), refused);
        vector<u32> id, no(n, 0xffffffffu); { vector<double> ar(n, 0); for (u32 i = 0; i < n; i++) if (conf[i] >= cm) ar[uf.root(i)] += area[i]; for (u32 i = 0; i < n; i++) if (ar[i] >= 2000) id.push_back(i); sort(id.begin(), id.end(), [&](u32 a, u32 b) { return ar[a] != ar[b] ? ar[a] > ar[b] : a < b; }); } for (u32 i = 0; i < id.size(); i++) no[id[i]] = i;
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

// p: handedness (0 = find out), same, stack, mu, rho, rounds, soft, power, conf, touch, threads, runs, sigma, wave, next, face, tol, noise, doubt. dump: optional file with the solution of every atom
extern "C" int sheets_solve(const char* blocks, const char* links, const double* p, int naxis, const double* ax, const char* out, const char* dump, double* info, char* err, int nerr) {
    try {
        Scroll X; X.S.open(lines(blocks)); X.link = lines(links); X.P = {(int)p[0], (float)p[1], (float)p[2], (float)p[3], (float)p[4], (int)p[5], (float)p[6], (float)p[7], (float)p[8], (float)p[9], (int)p[10], (int)p[11], (float)p[12], (int)p[13], (float)p[14], (float)p[15], (float)p[16], (float)p[17], (int)p[18]}; if (X.link.size() != X.S.file.size()) throw runtime_error("block and link lists differ");
        for (int i = 0; i < naxis; i++) { X.axis.z.push_back(ax[3 * i]); X.axis.y.push_back(ax[3 * i + 1]); X.axis.x.push_back(ax[3 * i + 2]); } X.find_layers(); X.read_atoms(naxis == 0); X.crumbs(5, 400); give_back(); X.solve(out); give_back(); X.sheets(out, info);
        info[0] = X.n; info[1] = X.P.spin; info[2] = X.kept / max(1., X.kept + X.lost); info[3] = X.S.pitch; info[4] = X.outside; info[5] = X.lead_ / 1e6;
        if (dump && *dump) { File o(dump, "wb"); u32 n = X.n, na = X.axis.z.size(); i32 sp = X.P.spin; o.write(&n, 1); o.write(&na, 1); o.write(&sp, 1); o.vec(X.axis.z); o.vec(X.axis.y); o.vec(X.axis.x); o.vec(X.S.base); o.vec(X.sig); o.vec(X.th); o.vec(X.W); o.vec(X.conf); o.vec(X.node); o.close(); } return 0;
    } catch (const exception& e) { snprintf(err, nerr, "%s", e.what()); return 1; }
}
