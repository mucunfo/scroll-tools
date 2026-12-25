// Stage 4. One sheet: its surfels are laid flat (nearly isometric) and sampled on a regular grid -> tifxyz.
#include "graph.h"
#include <array>
#include <numeric>
#include <queue>
#include <sys/stat.h>
#include <zlib.h>
using namespace std;

namespace {
struct Node { float p[3], n[3], turn, conf, area; };        // turn: angle around the axis, unrolled along the sheet
struct Link { u32 j; float w; };

float dot(const float* a, const float* b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

void put16(vector<u8>& b, u16 v) { b.push_back(v & 255); b.push_back(v >> 8); }
void put32(vector<u8>& b, u32 v) { put16(b, v & 65535); put16(b, v >> 16); }

void write_tiff(const string& path, const float* a, int h, int w) {   // float32, one channel, deflate, little endian
    const int rows = 64, n = (h + rows - 1) / rows; vector<u8> out = {'I', 'I', 42, 0}; put32(out, 0); vector<u32> off, len; vector<u8> z(compressBound((uLong)rows * w * 4));
    for (int s = 0; s < n; s++) { uLongf k = z.size(); int r = min(rows, h - s * rows); if (compress2(z.data(), &k, (const Bytef*)(a + (size_t)s * rows * w), (uLong)r * w * 4, 4) != Z_OK) throw runtime_error("deflate failed"); if (out.size() & 1) out.push_back(0); off.push_back(out.size()); len.push_back(k); out.insert(out.end(), z.begin(), z.begin() + k); }
    if (out.size() & 1) out.push_back(0); u32 po = out.size(); for (u32 v : off) put32(out, v); u32 pl = out.size(); for (u32 v : len) put32(out, v); u32 ifd = out.size(); memcpy(&out[4], &ifd, 4);
    put16(out, 11); auto tag = [&](int id, int type, u32 count, u32 v) { put16(out, id); put16(out, type); put32(out, count); put32(out, v); };
    tag(256, 4, 1, w); tag(257, 4, 1, h); tag(258, 3, 1, 32); tag(259, 3, 1, 8); tag(262, 3, 1, 1); tag(273, 4, n, n == 1 ? off[0] : po); tag(277, 3, 1, 1); tag(278, 4, 1, rows); tag(279, 4, n, n == 1 ? len[0] : pl); tag(284, 3, 1, 1); tag(339, 3, 1, 3); put32(out, 0);
    File f(path, "wb"); f.vec(out); f.close();
}

struct Flat {
    vector<Node> s; vector<array<float, 3>> U, V; vector<u32> first; vector<Link> nb; vector<float> u, v;

    // pairs (i, j) of every `stride`-th surfel, closer than `reach` and on the same turn; f(i, list of (distance^2, j))
    template <class F> void near(float reach, u32 stride, F f) const {
        float lo[3] = {1e9, 1e9, 1e9}; for (auto& a : s) for (int k = 0; k < 3; k++) lo[k] = min(lo[k], a.p[k]); vector<pair<u64, u32>> o; auto cell = [&](const float* p, int k) { return (u64)((p[k] - lo[k]) / reach) + 1; };
        for (u32 i = 0; i < s.size(); i += stride) o.push_back({cell(s[i].p, 0) << 42 | cell(s[i].p, 1) << 21 | cell(s[i].p, 2), i}); sort(o.begin(), o.end()); vector<pair<u64, u32>> cells; for (u32 i = 0; i < o.size(); i++) if (!i || o[i].first != o[i - 1].first) cells.push_back({o[i].first, i}); cells.push_back({~0ull, (u32)o.size()});
        vector<pair<float, u32>> c; for (auto& q : o) {
            u32 i = q.second; c.clear(); for (int a = -1; a <= 1; a++) for (int b = -1; b <= 1; b++) {   // three cells in a row are contiguous keys
                u64 k = q.first + ((u64)(long long)a << 42) + ((u64)(long long)b << 21) - 1; auto it = lower_bound(cells.begin(), cells.end(), make_pair(k, 0u));
                for (; it->first <= k + 2; ++it) for (u32 e = it->second; e < (it + 1)->second; e++) {
                    u32 j = o[e].second; if (j == i) continue; float d[3], r = 0; for (int t = 0; t < 3; t++) { d[t] = s[j].p[t] - s[i].p[t]; r += d[t] * d[t]; } if (r > reach * reach || dot(s[i].n, s[j].n) < 0.5f || fabsf(s[i].turn - s[j].turn) > 1.5f) continue;
                    if (max(fabsf(dot(d, s[i].n)), fabsf(dot(d, s[j].n))) > 2 + 0.3f * sqrtf(r)) continue; c.push_back({r, j});
                }
            }
            sort(c.begin(), c.end()); f(i, c);
        }
    }
    void neighbours(float reach, float gap) {   // surfels that touch or nearly touch; pieces of the sheet on two sides of a hole are tied by a few long links
        const u32 n = s.size(); vector<vector<Link>> L(n); vector<u32> p(n); iota(p.begin(), p.end(), 0); u32 pieces = n; auto root = [&](u32 x) { while (p[x] != x) x = p[x] = p[p[x]]; return x; };
        auto link = [&](u32 i, u32 j, float r) { float w = 1 / (4 + sqrtf(r)); L[i].push_back({j, w}); L[j].push_back({i, w}); u32 a = root(i), b = root(j); if (a != b) { p[max(a, b)] = min(a, b); pieces--; } };
        near(reach, 1, [&](u32 i, const vector<pair<float, u32>>& c) { for (size_t q = 0; q < min<size_t>(c.size(), 8); q++) link(i, c[q].second, c[q].first); });
        for (u32 stride = 2; pieces > 1 && reach < gap; stride *= 3) { reach = min(gap, 2 * reach); vector<u32> r(n); for (u32 i = 0; i < n; i++) r[i] = root(i); near(reach, stride, [&](u32 i, const vector<pair<float, u32>>& c) { int k = 0; for (auto& q : c) if (r[q.second] != r[i]) { link(i, q.second, q.first); if (++k == 3) break; } }); }
        first.assign(n + 1, 0); nb.clear(); for (u32 i = 0; i < n; i++) { auto& l = L[i]; sort(l.begin(), l.end(), [](const Link& a, const Link& b) { return a.j < b.j; }); for (size_t q = 0; q < l.size(); q++) if (!q || l[q].j != l[q - 1].j) nb.push_back(l[q]); first[i + 1] = nb.size(); vector<Link>().swap(l); }
    }
    void frames(const Axis& A) {   // V up the scroll, U around it
        U.resize(s.size()); V.resize(s.size()); for (size_t i = 0; i < s.size(); i++) {
            auto& a = s[i]; double y0, x0, y1, x1; A.at(a.p[0] - 200, y0, x0); A.at(a.p[0] + 200, y1, x1); float ax[3] = {400, (float)(y1 - y0), (float)(x1 - x0)}, l = 1 / sqrtf(dot(ax, ax)); for (float& q : ax) q *= l;
            float d = dot(ax, a.n), v[3]; for (int k = 0; k < 3; k++) v[k] = ax[k] - d * a.n[k]; l = sqrtf(dot(v, v)); if (l < 0.05f) { float t[3] = {0, a.n[2], -a.n[1]}; memcpy(v, t, sizeof v); l = sqrtf(dot(v, v)) + 1e-9f; }
            for (int k = 0; k < 3; k++) V[i][k] = v[k] / l; auto& n = a.n; auto& W = V[i]; U[i] = {n[1] * W[2] - n[2] * W[1], n[2] * W[0] - n[0] * W[2], n[0] * W[1] - n[1] * W[0]};
        }
    }
    void solve(int cg, int rounds) {
        const u32 n = s.size(); u.assign(n, 0); v.assign(n, 0); vector<u8> seen(n, 0); vector<u32> comp(n, 0); vector<float> tu(nb.size()), tv(nb.size()), w(nb.size()), cs(n, 1), sn(n, 0);
        auto targets = [&] { for (u32 i = 0; i < n; i++) for (u32 e = first[i]; e < first[i + 1]; e++) { u32 j = nb[e].j; float d[3]; for (int k = 0; k < 3; k++) d[k] = s[j].p[k] - s[i].p[k];
            float a = dot(d, U[i].data()), b = dot(d, V[i].data()), c = dot(d, U[j].data()), f = dot(d, V[j].data()); tu[e] = 0.5f * (cs[i] * a - sn[i] * b + cs[j] * c - sn[j] * f); tv[e] = 0.5f * (sn[i] * a + cs[i] * b + sn[j] * c + cs[j] * f); } };
        targets(); for (u32 e = 0; e < nb.size(); e++) w[e] = nb[e].w;
        for (u32 r = 0, k = 0; r < n; r++) if (!seen[r]) {   // start: add up the steps along a breadth-first tree
            vector<u32> q = {r}; seen[r] = 1; for (size_t h = 0; h < q.size(); h++) { u32 i = q[h]; comp[i] = k; for (u32 e = first[i]; e < first[i + 1]; e++) { u32 j = nb[e].j; if (seen[j]) continue; seen[j] = 1; u[j] = u[i] + tu[e]; v[j] = v[i] + tv[e]; q.push_back(j); } }
            k++;
        }
        vector<float> dg(n), ru(n), rv(n), zu(n), zv(n), pu(n), pv(n), qu(n), qv(n);
        for (int it = 0; it < rounds; it++) {
            if (it) for (u32 i = 0; i < n; i++) {   // best rotation of every tangent frame, then robust weights
                double a = 0, b = 0; for (u32 e = first[i]; e < first[i + 1]; e++) { u32 j = nb[e].j; float d[3]; for (int k = 0; k < 3; k++) d[k] = s[j].p[k] - s[i].p[k]; float x = dot(d, U[i].data()), y = dot(d, V[i].data()), du = u[j] - u[i], dv = v[j] - v[i]; a += w[e] * (x * du + y * dv); b += w[e] * (x * dv - y * du); }
                double l = sqrt(a * a + b * b); if (l > 1e-9) { cs[i] = a / l; sn[i] = b / l; } }
            if (it) { targets(); for (u32 i = 0; i < n; i++) for (u32 e = first[i]; e < first[i + 1]; e++) { u32 j = nb[e].j; float a = u[j] - u[i] - tu[e], b = v[j] - v[i] - tv[e]; w[e] = nb[e].w / (1 + (a * a + b * b) / 4); } }
            double rz = 0; for (u32 i = 0; i < n; i++) { double d = 1e-9, a = 0, b = 0; for (u32 e = first[i]; e < first[i + 1]; e++) { u32 j = nb[e].j; d += w[e]; a += w[e] * (u[j] - u[i] - tu[e]); b += w[e] * (v[j] - v[i] - tv[e]); } dg[i] = d; ru[i] = a; rv[i] = b; pu[i] = zu[i] = a / d; pv[i] = zv[i] = b / d; rz += ru[i] * (double)zu[i] + rv[i] * (double)zv[i]; }
            double r0 = rz; for (int c = 0; c < cg && rz > 1e-8 * r0 && rz > 1e-7 * n; c++) {
                double pq = 0; for (u32 i = 0; i < n; i++) { float a = 0, b = 0, x = pu[i], y = pv[i]; for (u32 e = first[i]; e < first[i + 1]; e++) { u32 j = nb[e].j; a += w[e] * (x - pu[j]); b += w[e] * (y - pv[j]); } qu[i] = a; qv[i] = b; pq += (double)a * x + (double)b * y; }
                if (pq <= 0) break; float al = rz / pq; double nz = 0; for (u32 i = 0; i < n; i++) { u[i] += al * pu[i]; v[i] += al * pv[i]; ru[i] -= al * qu[i]; rv[i] -= al * qv[i]; zu[i] = ru[i] / dg[i]; zv[i] = rv[i] / dg[i]; nz += ru[i] * (double)zu[i] + rv[i] * (double)zv[i]; }
                float be = nz / rz; rz = nz; for (u32 i = 0; i < n; i++) { pu[i] = zu[i] + be * pu[i]; pv[i] = zv[i] + be * pv[i]; }
            }
        }
        // turned frames, used for sampling
        for (u32 i = 0; i < n; i++) { auto a = U[i], b = V[i]; for (int k = 0; k < 3; k++) { U[i][k] = cs[i] * a[k] + sn[i] * b[k]; V[i][k] = -sn[i] * a[k] + cs[i] * b[k]; } }
        // a piece that nothing ties to the largest one has no place on the plane
        u32 K = 0; for (u32 c : comp) K = max(K, c + 1); if (K > 1) { vector<u32> m(K, 0); for (u32 c : comp) m[c]++; keep.assign(n, 1); u32 b = max_element(m.begin(), m.end()) - m.begin(); for (u32 i = 0; i < n; i++) keep[i] = comp[i] == b; }
    }
    vector<u8> keep;
};
}  // namespace

// Sessions keep the block list open; every call to sheets_export writes one sheet and may run on its own thread.
struct Session { vector<string> file; vector<BlockHead> head; vector<u32> base; Axis axis; i32 spin; vector<u32> start, atom; vector<i32> wind; vector<u8> conf; vector<i8> sig; };

extern "C" void* sheets_open(const char* list, const char* solved, char* err, int nerr) {
    try {
        auto* S = new Session; { string s = list, l; for (char c : s + "\n") if (c == '\n') { if (!l.empty()) S->file.push_back(l); l.clear(); } else l += c; }
        S->base.push_back(0); for (auto& p : S->file) { File f(p, "rb"); BlockHead h; f.read(&h, 1); S->head.push_back(h); S->base.push_back(S->base.back() + h.atoms); }
        File f(solved, "rb"); u32 h[5]; f.read(h, 5); u32 ns = h[0], na = h[1], nx = h[2]; S->spin = (i32)h[3]; f.rvec(S->axis.z, nx); f.rvec(S->axis.y, nx); f.rvec(S->axis.x, nx); f.rvec(S->start, ns + 1); f.rvec(S->atom, na); f.rvec(S->wind, na); f.rvec(S->conf, na); f.rvec(S->sig, na); return S;
    } catch (const exception& e) { snprintf(err, nerr, "%s", e.what()); return nullptr; }
}
extern "C" void sheets_close(void* s) { delete (Session*)s; }

// par: step, fill, max spread along the normal, cg iterations, rounds, smallest area (voxel^2), box z0 y0 x0 z1 y1 x1 (nothing is written outside), voxel in um, voxels of the volume per voxel
// info: area in voxel^2, rows, cols, stretch median, stretch 95 %, bbox zyx min/max (6), mean confidence, surfels
extern "C" int sheets_export(void* session, u32 id, const double* par, const char* dir, const char* uuid, double* info, char* err, int nerr) {
    try {
        Session& S = *(Session*)session; Flat F; vector<SurfelQ> q; const float step = par[0], fill = par[1], spread = par[2]; i32 y0 = 0x7fffffff; for (u32 k = S.start[id]; k < S.start[id + 1]; k++) y0 = min(y0, S.wind[k] * S.spin);
        for (u32 k = S.start[id], b = 0; k < S.start[id + 1];) {
            while (S.base[b + 1] <= S.atom[k]) b++; File f(S.file[b], "rb"); auto& h = S.head[b]; vector<Atom> at; f.seek(sizeof(BlockHead)); f.rvec(at, h.atoms);
            const long long o = sizeof(BlockHead) + (long long)h.atoms * sizeof(Atom) + (long long)h.edges * sizeof(AtomEdge) + (long long)h.cross * sizeof(CrossRel);
            for (; k < S.start[id + 1] && S.atom[k] < S.base[b + 1]; k++) {
                auto& a = at[S.atom[k] - S.base[b]]; f.seek(o + (long long)a.first * sizeof(SurfelQ)); f.rvec(q, a.count); double cy, cx; S.axis.at(a.c[0], cy, cx); float ta = atan2(a.c[1] - cy, a.c[2] - cx), turns = 6.2831853f * (S.wind[k] * S.spin - y0), cnt = 0; for (auto& e : q) cnt += e.cnt;
                for (auto& e : q) { Node m; for (int j = 0; j < 3; j++) { m.p[j] = e.c[j] / POS_Q + h.origin[j]; m.n[j] = S.sig[k] * e.n[j] / 32767.f; } S.axis.at(m.p[0], cy, cx); float t = atan2(m.p[1] - cy, m.p[2] - cx) - ta; t -= 6.2831853f * lrintf(t / 6.2831853f); m.turn = ta + turns + t; m.conf = S.conf[k] / 255.f; m.area = a.area * e.cnt / cnt; F.s.push_back(m); }
            }
        }
        for (int k = 0; k < 14; k++) info[k] = 0; if (F.s.size() < 12) return 0;
        F.neighbours(18, 72); F.frames(S.axis); F.solve(par[3], par[4]); u32 n = F.s.size();
        if (!F.keep.empty()) { u32 m = 0; for (u32 i = 0; i < n; i++) if (F.keep[i]) { F.s[m] = F.s[i]; F.U[m] = F.U[i]; F.V[m] = F.V[i]; F.u[m] = F.u[i]; F.v[m] = F.v[i]; m++; } n = m; F.s.resize(n); }
        float ul = 1e9, uh = -1e9, vl = 1e9, vh = -1e9; for (u32 i = 0; i < n; i++) { ul = min(ul, F.u[i]); uh = max(uh, F.u[i]); vl = min(vl, F.v[i]); vh = max(vh, F.v[i]); }
        const int w = (uh - ul) / step + 2, h = (vh - vl) / step + 2; if ((size_t)w * h > 400000000u) throw runtime_error("sheet does not lie flat"); size_t N = (size_t)w * h; vector<float> W(N, 0), X(N, 0), Y(N, 0), Zz(N, 0), near(N, 1e9), hh(N, 0), slip(N, 0), cf(N, 0);
        const float rad = max(fill, 1.6f * step), sg = 0.6f * max(step, 9.f);
        for (int pass = 0; pass < 2; pass++) for (u32 i = 0; i < n; i++) {
            float a = (F.u[i] - ul) / step, b = (F.v[i] - vl) / step; auto& s = F.s[i]; int x0 = max(0, (int)ceilf(a - rad / step)), x1 = min(w - 1, (int)floorf(a + rad / step)), r0 = max(0, (int)ceilf(b - rad / step)), r1 = min(h - 1, (int)floorf(b + rad / step));
            for (int r = r0; r <= r1; r++) for (int c = x0; c <= x1; c++) {
                float du = (c - a) * step, dv = (r - b) * step, d2 = du * du + dv * dv; if (d2 > rad * rad) continue; size_t g = (size_t)r * w + c; float k = expf(-d2 / (2 * sg * sg)) + 1e-6f, p[3]; for (int j = 0; j < 3; j++) p[j] = s.p[j] + du * F.U[i][j] + dv * F.V[i][j];
                if (!pass) { W[g] += k; Zz[g] += k * p[0]; Y[g] += k * p[1]; X[g] += k * p[2]; near[g] = min(near[g], d2); cf[g] += k * s.conf; }
                else { float e[3] = {p[0] - Zz[g] / W[g], p[1] - Y[g] / W[g], p[2] - X[g] / W[g]}, h = dot(e, s.n); hh[g] += k * h * h; slip[g] += k * dot(e, e); }
            }
        }
        vector<u8> ok(N, 0); for (size_t g = 0; g < N; g++) { ok[g] = W[g] > 0 && near[g] <= fill * fill && hh[g] / W[g] <= spread * spread && slip[g] / W[g] <= fill * fill;   // off the sheet: two layers in one place. Along the sheet: the flattening slipped, and the mean still lies on the papyrus
            if (ok[g]) { X[g] /= W[g]; Y[g] /= W[g]; Zz[g] /= W[g]; cf[g] /= W[g]; if (Zz[g] < par[6] || Y[g] < par[7] || X[g] < par[8] || Zz[g] > par[9] - 1 || Y[g] > par[10] - 1 || X[g] > par[11] - 1) ok[g] = 0; } }
        auto len = [&](size_t a, size_t b) { float x = X[a] - X[b], y = Y[a] - Y[b], z = Zz[a] - Zz[b]; return sqrtf(x * x + y * y + z * z); };
        for (int k = 0; k < 2; k++) { vector<size_t> bad; for (int r = 0; r < h; r++) for (int c = 0; c < w; c++) { size_t g = (size_t)r * w + c; if (!ok[g]) continue; int m = 0, t = 0; for (auto d : {1, -1, w, -w}) { if ((d == 1 && c == w - 1) || (d == -1 && !c) || (d == w && r == h - 1) || (d == -w && !r) || !ok[g + d]) continue; t++; if (len(g, g + d) > 2 * step || len(g, g + d) < 0.35f * step) m++; } if (!t || m * 2 >= t + (t < 2)) bad.push_back(g); } for (size_t g : bad) ok[g] = 0; if (bad.empty()) break; }
        // area by quads, small islands dropped
        { vector<int> lab(N, 0); int L = 0; vector<size_t> st; for (size_t g = 0; g < N; g++) if (ok[g] && !lab[g]) { L++; st.assign(1, g); lab[g] = L; for (size_t i = 0; i < st.size(); i++) { size_t a = st[i]; int c = a % w, r = a / w; if (c < w - 1 && ok[a + 1] && !lab[a + 1]) { lab[a + 1] = L; st.push_back(a + 1); } if (c && ok[a - 1] && !lab[a - 1]) { lab[a - 1] = L; st.push_back(a - 1); } if (r < h - 1 && ok[a + w] && !lab[a + w]) { lab[a + w] = L; st.push_back(a + w); } if (r && ok[a - w] && !lab[a - w]) { lab[a - w] = L; st.push_back(a - w); } } if (st.size() * step * step < 0.25 * par[5]) for (size_t a : st) ok[a] = 0; } }
        int r0 = h, r1 = -1, c0 = w, c1 = -1; double area = 0, cs = 0, cn = 0, box[6] = {1e9, 1e9, 1e9, -1e9, -1e9, -1e9}; vector<float> str;
        for (int r = 0; r < h; r++) for (int c = 0; c < w; c++) { size_t g = (size_t)r * w + c; if (!ok[g]) continue; r0 = min(r0, r); r1 = max(r1, r); c0 = min(c0, c); c1 = max(c1, c); cs += cf[g]; cn++; double p[3] = {Zz[g], Y[g], X[g]}; for (int k = 0; k < 3; k++) { box[k] = min(box[k], p[k]); box[k + 3] = max(box[k + 3], p[k]); }
            if (c + 1 < w && ok[g + 1]) str.push_back(fabsf(logf(len(g, g + 1) / step))); if (r + 1 < h && ok[g + w]) str.push_back(fabsf(logf(len(g, g + w) / step)));
            if (c + 1 < w && r + 1 < h && ok[g + 1] && ok[g + w] && ok[g + w + 1]) { auto tri = [&](size_t a, size_t b, size_t d) { double e[3] = {X[b] - X[a], Y[b] - Y[a], Zz[b] - Zz[a]}, f[3] = {X[d] - X[a], Y[d] - Y[a], Zz[d] - Zz[a]}; double x = e[1] * f[2] - e[2] * f[1], y = e[2] * f[0] - e[0] * f[2], z = e[0] * f[1] - e[1] * f[0]; return 0.5 * sqrt(x * x + y * y + z * z); }; area += tri(g, g + 1, g + w) + tri(g + w + 1, g + 1, g + w); } }
        for (auto* v : {&X, &Y}) {   // what is left of the walls at the end of a masked volume: a plane along x or y to within a voxel. Papyrus never is
            vector<int> q; for (size_t g = 0; g < N; g++) if (ok[g]) q.push_back(lrintf((*v)[g])); sort(q.begin(), q.end()); size_t best = 0; for (size_t i = 0, j = 0; i < q.size(); i++) { while (q[i] - q[j] > 2) j++; best = max(best, i - j + 1); } if (best > 0.4 * q.size()) area = 0;
        }
        info[0] = area; if (area < par[5]) return 0; int H = r1 - r0 + 1, Wd = c1 - c0 + 1; info[1] = H; info[2] = Wd; sort(str.begin(), str.end()); info[3] = str[str.size() / 2]; info[4] = str[str.size() * 95 / 100]; for (int k = 0; k < 6; k++) info[5 + k] = box[k]; info[11] = cs / cn; info[12] = n;
        string d = dir; mkdir(d.c_str(), 0777); vector<float> o((size_t)H * Wd); const vector<float>* ch[4] = {&X, &Y, &Zz, &cf}; const char* nm[4] = {"/x.tif", "/y.tif", "/z.tif", "/confidence.tif"};
        const float up = par[13]; auto finer = [&](float p) { return up == 1 ? p : (p + .5f) * up - .5f; };   // voxels of the prediction -> of the volume
        for (int k = 0; k < 4; k++) { for (int r = 0; r < H; r++) for (int c = 0; c < Wd; c++) { size_t g = (size_t)(r + r0) * w + c + c0; o[(size_t)r * Wd + c] = ok[g] ? (k < 3 ? finer((*ch[k])[g]) : cf[g]) : k < 3 ? -1.f : 0.f; } write_tiff(d + nm[k], o.data(), H, Wd); }
        char m[900]; snprintf(m, sizeof m, "{\"format\": \"tifxyz\", \"type\": \"seg\", \"uuid\": \"%s\", \"scale\": [%.6g, %.6g], \"area_vx2\": %.1f, \"area_cm2\": %.5f, \"bbox\": [[%.2f, %.2f, %.2f], [%.2f, %.2f, %.2f]]}\n", uuid, 1 / (step * up), 1 / (step * up), area * up * up, area * par[12] * par[12] * 1e-8, finer(box[2]), finer(box[1]), finer(box[0]), finer(box[5]), finer(box[4]), finer(box[3])); File f(d + "/meta.json", "wb"); f.write(m, strlen(m)); f.close(); return 0;
    } catch (const exception& e) { snprintf(err, nerr, "%s", e.what()); return 1; }
}
