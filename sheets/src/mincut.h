// Minimum s-t cut, Boykov-Kolmogorov search trees, integer capacities. Small on purpose: only what the solver needs.
#pragma once
#include "common.h"
#include <deque>

class MinCut {
    static constexpr i32 NONE = -1, TERM = -2, ORPHAN = -3;
    struct Arc { u32 to; i32 cap; };          // the opposite arc of e is mate[e]
    std::vector<u32> first; std::vector<Arc> arc; std::vector<u32> mate;
    std::vector<i32> parent, dist, stamp; std::vector<u8> tree, active; std::vector<long long> tcap; std::deque<u32> queue, orphan; i32 now = 0;
public:
    typedef long long Big; Big flow = 0;
    struct Pair { u32 a, b; i32 ab, ba; };    // capacity a -> b and b -> a
    // unary[i] > 0: cost of being on the sink side (x = 0 here means source side); see `solve`
    void build(u32 n, const std::vector<Pair>& p) {
        first.assign(n + 1, 0); for (auto& e : p) { first[e.a + 1]++; first[e.b + 1]++; } for (u32 i = 0; i < n; i++) first[i + 1] += first[i];
        arc.resize(first[n]); mate.resize(first[n]); auto o = first; for (auto& e : p) { u32 x = o[e.a]++, y = o[e.b]++; arc[x] = {e.b, e.ab}; arc[y] = {e.a, e.ba}; mate[x] = y; mate[y] = x; }
        parent.assign(n, NONE); dist.assign(n, 0); stamp.assign(n, 0); tree.assign(n, 0); active.assign(n, 0); queue.clear(); orphan.clear(); flow = 0; now = 0;
    }
    // t[i] > 0: residual source -> i, t[i] < 0: residual i -> sink. After the call side(i) is true if i is on the source side.
    void run(std::vector<Big>& t) {
        tcap.swap(t); u32 n = tcap.size(); for (u32 i = 0; i < n; i++) if (tcap[i]) { tree[i] = tcap[i] > 0 ? 1 : 2; parent[i] = TERM; dist[i] = 1; push(i); }
        while (!queue.empty()) {
            u32 p = queue.front(); if (!tree[p]) { queue.pop_front(); active[p] = 0; continue; } i32 link = NONE;
            for (u32 e = first[p]; e < first[p + 1]; e++) {
                i32 c = tree[p] == 1 ? arc[e].cap : arc[mate[e]].cap; if (!c) continue; u32 q = arc[e].to;
                if (!tree[q]) { tree[q] = tree[p]; parent[q] = mate[e]; dist[q] = dist[p] + 1; stamp[q] = stamp[p]; push(q); }
                else if (tree[q] != tree[p]) { link = e; break; }
                else if (stamp[q] <= stamp[p] && dist[q] > dist[p] + 1) { parent[q] = mate[e]; stamp[q] = stamp[p]; dist[q] = dist[p] + 1; }
            }
            if (link == NONE) { queue.pop_front(); active[p] = 0; continue; }
            now++; augment(tree[p] == 1 ? link : (i32)mate[link]); adopt();
        }
    }
    bool side(u32 i) const { return tree[i] == 1; }
private:
    void push(u32 i) { if (!active[i]) { active[i] = 1; queue.push_back(i); } }
    void augment(i32 e) {   // e goes from the source tree to the sink tree; parent[x] is the arc x -> its parent
        Big f = arc[e].cap; u32 a = arc[mate[e]].to, b = arc[e].to, x;
        for (x = a; parent[x] != TERM; x = arc[parent[x]].to) f = std::min<Big>(f, arc[mate[parent[x]]].cap); f = std::min(f, tcap[x]);
        for (x = b; parent[x] != TERM; x = arc[parent[x]].to) f = std::min<Big>(f, arc[parent[x]].cap); f = std::min(f, -tcap[x]);
        arc[e].cap -= f; arc[mate[e]].cap += f; flow += f;
        for (x = a; parent[x] != TERM;) { u32 k = parent[x], y = arc[k].to; arc[mate[k]].cap -= f; arc[k].cap += f; if (!arc[mate[k]].cap) { parent[x] = ORPHAN; orphan.push_front(x); } x = y; } if (!(tcap[x] -= f)) { parent[x] = ORPHAN; orphan.push_front(x); }
        for (x = b; parent[x] != TERM;) { u32 k = parent[x], y = arc[k].to; arc[k].cap -= f; arc[mate[k]].cap += f; if (!arc[k].cap) { parent[x] = ORPHAN; orphan.push_front(x); } x = y; } if (!(tcap[x] += f)) { parent[x] = ORPHAN; orphan.push_front(x); }
    }
    void adopt() {
        while (!orphan.empty()) {
            u32 p = orphan.front(); orphan.pop_front(); i32 best = NONE, bd = 0x7fffffff;
            for (u32 e = first[p]; e < first[p + 1]; e++) {
                if (!(tree[p] == 1 ? arc[mate[e]].cap : arc[e].cap)) continue; u32 q = arc[e].to; if (tree[q] != tree[p] || parent[q] == NONE) continue;
                i32 d = 0; u32 j = q; for (;;) { if (stamp[j] == now) { d += dist[j]; break; } if (parent[j] == TERM) { d++; stamp[j] = now; dist[j] = 1; break; } if (parent[j] == ORPHAN || parent[j] == NONE) { d = 0x7fffffff; break; } d++; j = arc[parent[j]].to; }
                if (d == 0x7fffffff) continue; if (d < bd) { bd = d; best = e; } for (j = q; stamp[j] != now; j = arc[parent[j]].to) { stamp[j] = now; dist[j] = d--; }
            }
            if (best != NONE) { parent[p] = best; stamp[p] = now; dist[p] = bd + 1; continue; }
            for (u32 e = first[p]; e < first[p + 1]; e++) { u32 q = arc[e].to; if (tree[q] != tree[p] || parent[q] == NONE) continue; if (tree[p] == 1 ? arc[mate[e]].cap : arc[e].cap) push(q); if (parent[q] >= 0 && arc[parent[q]].to == p) { parent[q] = ORPHAN; orphan.push_back(q); } }
            tree[p] = 0; parent[p] = NONE;
        }
    }
};
