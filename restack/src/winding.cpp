// Winding numbers for a whole band of scroll, solved at once.
//
//   min_W  sum_nodes U_i(W_i)  +  sum_edges  lo*max(0, t - (W_b - W_a)) + hi*max(0, (W_b - W_a) - t2)        W integer
//
// U_i is convex (votes of the existing fit).  A "same sheet" edge has t = t2 = 0, a "next sheet" edge t = 1; both are
// shifted by one where they cross the cut of the angle, so the turns close on themselves over 360 degrees.
// The energy is L-natural convex: moving +1/-1 on the best subset (one min-cut each) until nothing improves reaches the
// exact global optimum (Murota 2003).  No threshold, no initial-guess dependence, no local minimum.
//
// The second half indexes the mesh nodes of the fit in space: which windings surround a point, and where on winding W is it.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace {
using i64 = int64_t;

// ---------------------------------------------------------------- min cut (Dinic)
struct MaxFlow {
    int n; std::vector<int> head, to; std::vector<i64> cap; std::vector<int> level, cur, queue, path;
    // edges are given all at once: (u, v, cap u->v, cap v->u); stored as CSR with a pointer to the reverse arc
    std::vector<int> rev;
    void build(int n_, const std::vector<int>& u, const std::vector<int>& v, const std::vector<i64>& c, const std::vector<i64>& r) {
        n = n_; head.assign(n + 1, 0); size_t m = u.size(); for (size_t i = 0; i < m; i++) { head[u[i] + 1]++; head[v[i] + 1]++; } for (int i = 0; i < n; i++) head[i + 1] += head[i];
        to.resize(2 * m); cap.resize(2 * m); rev.resize(2 * m); std::vector<int> p(head.begin(), head.end() - 1);
        for (size_t i = 0; i < m; i++) { int a = p[u[i]]++, b = p[v[i]]++; to[a] = v[i]; cap[a] = c[i]; rev[a] = b; to[b] = u[i]; cap[b] = r[i]; rev[b] = a; }
    }
    bool bfs(int s, int t) {
        level.assign(n, -1); queue.clear(); queue.push_back(t); level[t] = 0;                 // distances to the sink
        for (size_t h = 0; h < queue.size(); h++) { int x = queue[h]; for (int e = head[x]; e < head[x + 1]; e++) { int y = to[e]; if (level[y] < 0 && cap[rev[e]] > 0) { level[y] = level[x] + 1; if (y == s) return true; queue.push_back(y); } } }
        return level[s] >= 0;
    }
    i64 run(int s, int t) {
        i64 flow = 0;
        while (bfs(s, t)) { cur.assign(head.begin(), head.end() - 1); path.clear(); int x = s;
            for (;;) {
                if (x == t) { i64 f = INT64_MAX; for (int e : path) f = std::min(f, cap[e]); size_t k = path.size(); for (size_t i = path.size(); i-- > 0;) { int e = path[i]; cap[e] -= f; cap[rev[e]] += f; if (cap[e] == 0) k = i; } flow += f; x = to[rev[path[k]]]; path.resize(k); continue; }
                bool go = false; for (int& e = cur[x]; e < head[x + 1]; e++) if (cap[e] > 0 && level[to[e]] == level[x] - 1 && level[to[e]] >= 0) { path.push_back(e); x = to[e]; go = true; break; }
                if (go) continue; if (x == s) break; level[x] = -2; x = to[rev[path.back()]]; path.pop_back(); cur[x]++;
            } }
        return flow;
    }
    void source_side(int s, std::vector<char>& in) { in.assign(n, 0); queue.clear(); queue.push_back(s); in[s] = 1; for (size_t h = 0; h < queue.size(); h++) { int x = queue[h]; for (int e = head[x]; e < head[x + 1]; e++) if (cap[e] > 0 && !in[to[e]]) { in[to[e]] = 1; queue.push_back(to[e]); } } }
};

struct Edge { int a, b; float t, t2, lo, hi; };
inline double edge_cost(const Edge& e, int d) { return d < e.t ? e.lo * (e.t - d) : d > e.t2 ? e.hi * (d - e.t2) : 0.0; }

// ---------------------------------------------------------------- spatial index of mesh nodes
struct Index {
    int n; const float *p, *q, *psi; float cell, lo[3]; int dim[3]; std::vector<int> start, item;
    Index(int n_, const float* pos, const float* nor, const float* ps, float c) : n(n_), p(pos), q(nor), psi(ps), cell(c) {
        float hi[3]; for (int k = 0; k < 3; k++) { lo[k] = 1e9; hi[k] = -1e9; } for (int i = 0; i < n; i++) for (int k = 0; k < 3; k++) { lo[k] = std::min(lo[k], p[3*i+k]); hi[k] = std::max(hi[k], p[3*i+k]); }
        for (int k = 0; k < 3; k++) dim[k] = n ? (int)((hi[k] - lo[k]) / cell) + 1 : 1; start.assign((size_t)dim[0] * dim[1] * dim[2] + 1, 0); item.resize(n);
        std::vector<int> c_(n); for (int i = 0; i < n; i++) { c_[i] = key(p + 3 * i); start[c_[i] + 1]++; } for (size_t i = 0; i + 1 < start.size(); i++) start[i + 1] += start[i]; std::vector<int> w(start.begin(), start.end() - 1); for (int i = 0; i < n; i++) item[w[c_[i]]++] = i;
    }
    int key(const float* x) const { int c[3]; for (int k = 0; k < 3; k++) c[k] = std::clamp((int)((x[k] - lo[k]) / cell), 0, dim[k] - 1); return (c[0] * dim[1] + c[1]) * dim[2] + c[2]; }
    template <class F> void near(const float* x, float r, F f) const {
        int a[3], b[3]; for (int k = 0; k < 3; k++) { a[k] = std::max(0, (int)std::floor((x[k] - r - lo[k]) / cell)); b[k] = std::min(dim[k] - 1, (int)std::floor((x[k] + r - lo[k]) / cell)); }
        for (int i = a[0]; i <= b[0]; i++) for (int j = a[1]; j <= b[1]; j++) for (int k = a[2]; k <= b[2]; k++) { int c = (i * dim[1] + j) * dim[2] + k; for (int s = start[c]; s < start[c + 1]; s++) { int m = item[s]; float d2 = 0; for (int u = 0; u < 3; u++) { float v = x[u] - p[3*m+u]; d2 += v * v; } if (d2 <= r * r) f(m, d2); } }
    }
    float signed_dist(const float* x, int m) const { float d = 0; for (int k = 0; k < 3; k++) d += (x[k] - p[3*m+k]) * q[3*m+k]; return d; }
};
}  // namespace

extern "C" {
// ns samples: (node, vote, weight).  ne edges.  W: in = start, out = optimum.  Returns number of cuts; energy[0..1] before/after.
int winding_solve(int n, i64 ns, const int32_t* sn, const float* sv, const float* sw, i64 ne, const int32_t* ea, const int32_t* eb, const float* et, const float* et2, const float* elo, const float* ehi, int32_t* W, double* energy, int max_rounds) {
    std::vector<Edge> E(ne); for (i64 i = 0; i < ne; i++) E[i] = {ea[i], eb[i], et[i], et2[i], elo[i], ehi[i]};
    std::vector<i64> off(n + 1, 0); for (i64 i = 0; i < ns; i++) off[sn[i] + 1]++; for (int i = 0; i < n; i++) off[i + 1] += off[i];
    std::vector<float> v(ns), w(ns); { auto p = off; for (i64 i = 0; i < ns; i++) { i64 k = p[sn[i]]++; v[k] = sv[i]; w[k] = sw[i]; } }
    auto unary = [&](int i, int k) { double c = 0; for (i64 s = off[i]; s < off[i + 1]; s++) c += w[s] * std::fabs(k - v[s]); return c; };
    std::vector<double> u0(n); double en = 0; for (int i = 0; i < n; i++) en += u0[i] = unary(i, W[i]); for (auto& e : E) en += edge_cost(e, W[e.b] - W[e.a]); energy[0] = en;
    int cuts = 0; const double SC = 256; MaxFlow mf; std::vector<char> in; bool active[2] = {true, true};
    for (int round = 0; round < max_rounds; round++) { int s = round & 1 ? -1 : 1; if (!active[round & 1]) { if (!active[0] && !active[1]) break; continue; }
        std::vector<double> un(n); double cur = 0;
        #pragma omp parallel for schedule(static, 1024)
        for (int i = 0; i < n; i++) un[i] = unary(i, W[i] + s) - u0[i];
        std::vector<int> a, b; std::vector<i64> c, r; a.reserve(E.size() + n); b.reserve(E.size() + n); c.reserve(E.size() + n); r.reserve(E.size() + n);
        for (auto& e : E) { int d = W[e.b] - W[e.a]; double c0 = edge_cost(e, d), cb = edge_cost(e, d + s), ca = edge_cost(e, d - s); un[e.a] += ca - c0; un[e.b] += c0 - ca; double k = ca + cb - 2 * c0;      // cost when b moves and a does not
            i64 q = (i64)std::llround(k * SC); if (q > 0) { a.push_back(e.b); b.push_back(e.a); c.push_back(q); r.push_back(0); } }
        for (int i = 0; i < n; i++) { i64 q = (i64)std::llround(un[i] * SC); if (q < 0) { a.push_back(n); b.push_back(i); c.push_back(-q); r.push_back(0); } else if (q > 0) { a.push_back(i); b.push_back(n + 1); c.push_back(q); r.push_back(0); } }
        mf.build(n + 2, a, b, c, r); mf.run(n, n + 1); mf.source_side(n, in); cuts++;
        std::vector<int32_t> W2(W, W + n); for (int i = 0; i < n; i++) if (in[i]) W2[i] += s;
        std::vector<double> u1(u0); for (int i = 0; i < n; i++) if (in[i]) u1[i] = unary(i, W2[i]); for (int i = 0; i < n; i++) cur += u1[i]; for (auto& e : E) cur += edge_cost(e, W2[e.b] - W2[e.a]);
        if (cur < en - 1e-3) { std::copy(W2.begin(), W2.end(), W); u0 = u1; en = cur; active[0] = active[1] = true; } else active[round & 1] = false;
    }
    energy[1] = en; return cuts;
}

// For every point: fractional winding psi in the fit, signed distance to the closest winding, that winding's node.
// fx = angle/2pi of the point; windings around it are told apart by rint(psi_node - fx).
void fit_phase(int n, const float* pos, const float* nor, const float* psi, float cell, i64 m, const float* x, const float* fx, float radius, float lateral, float* phase, float* dist, int32_t* node) {
    Index ix(n, pos, nor, psi, cell);
    #pragma omp parallel for schedule(dynamic, 2048)
    for (i64 i = 0; i < m; i++) { const float* p = x + 3 * i; int K[64], id[64], c = 0; float best[64]; phase[i] = NAN; dist[i] = NAN; node[i] = -1;
        ix.near(p, radius, [&](int j, float d2) { int k = (int)std::lrint(psi[j] - fx[i]), u = 0; while (u < c && K[u] != k) u++; if (u == c) { if (c == 64) return; K[c] = k; best[c] = 1e9; id[c++] = -1; } if (d2 < best[u]) { best[u] = d2; id[u] = j; } });
        int lo = -1, hi = -1, nr = -1; float dl = 1e9, dh = 1e9, dn = 1e9;
        for (int u = 0; u < c; u++) { float d = ix.signed_dist(p, id[u]), lat = best[u] - d * d; if (lat > lateral * lateral) continue; if (d >= 0 && d < dl) { dl = d; lo = u; } if (d < 0 && -d < dh) { dh = -d; hi = u; } if (std::fabs(d) < dn) { dn = std::fabs(d); nr = u; } }
        if (nr < 0) continue; node[i] = id[nr]; dist[i] = ix.signed_dist(p, id[nr]);
        if (lo >= 0 && hi >= 0 && K[hi] > K[lo]) phase[i] = K[lo] + (K[hi] - K[lo]) * dl / std::max(dl + dh, 1e-3f); else phase[i] = K[nr] + std::clamp(dist[i] / 16.f, -0.9f, 0.9f);
        if (lo >= 0 && hi >= 0 && K[hi] <= K[lo]) phase[i] = K[nr]; }
}

// For every point with a known winding: the node of that winding closest to it (search radius doubles up to rmax).
void fit_locate(int n, const float* pos, const float* nor, const float* psi, float cell, i64 m, const float* x, const float* target, float rmax, float* dist, float* lateral, int32_t* node) {
    Index ix(n, pos, nor, psi, cell);
    #pragma omp parallel for schedule(dynamic, 1024)
    for (i64 i = 0; i < m; i++) { const float* p = x + 3 * i; node[i] = -1; dist[i] = lateral[i] = NAN;
        for (float r = 24; r <= rmax * 1.01f; r *= 2) { float b = 1e9; int k = -1; ix.near(p, r, [&](int j, float d2) { if (d2 < b && std::fabs(psi[j] - target[i]) < 0.35f) { b = d2; k = j; } }); if (k >= 0) { float d = ix.signed_dist(p, k); node[i] = k; dist[i] = d; lateral[i] = std::sqrt(std::max(0.f, b - d * d)); break; } } }
}

// For every node: signed gap to the winding `step` turns outward (+1) or inward (-1), measured along the node's normal.
void fit_gap(int n, const float* pos, const float* nor, const float* psi, float cell, float radius, float lateral, int step, i64 m, const int32_t* which, float* gap) {
    Index ix(n, pos, nor, psi, cell);
    #pragma omp parallel for schedule(dynamic, 1024)
    for (i64 i = 0; i < m; i++) { int a = which[i]; float b = lateral * lateral, t = psi[a] + step; gap[i] = NAN;
        ix.near(pos + 3 * a, radius, [&](int j, float d2) { if (std::fabs(psi[j] - t) > 0.35f) return; float s = 0; for (int k = 0; k < 3; k++) s += (pos[3*j+k] - pos[3*a+k]) * nor[3*a+k]; float lat = d2 - s * s; if (lat < b) { b = lat; gap[i] = s * step; } }); }
}
}
