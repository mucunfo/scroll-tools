// The scroll-wide graph: atoms of every block and the evidence between them.
#pragma once
#include "common.h"

typedef AtomEdge Edge;   // a < b, scroll-wide atom numbers

struct Axis {   // scroll axis (umbilicus): y, x as a function of z
    std::vector<double> z, y, x;
    void at(double q, double& cy, double& cx) const {
        size_t n = z.size(); if (!n) { cy = cx = 0; return; }
        if (q <= z[0]) { cy = y[0]; cx = x[0]; return; }
        if (q >= z[n - 1]) { cy = y[n - 1]; cx = x[n - 1]; return; }
        size_t i = std::upper_bound(z.begin(), z.end(), q) - z.begin(); double f = (q - z[i - 1]) / (z[i] - z[i - 1]);
        cy = y[i - 1] + f * (y[i] - y[i - 1]); cx = x[i - 1] + f * (x[i] - x[i - 1]);
    }
};

struct BlockSet {
    std::vector<std::string> file; std::vector<BlockHead> head; std::vector<u32> base; float pitch = 16;   // base[b]: scroll-wide number of the first atom of block b
    void open(const std::vector<std::string>& paths);
    void atoms(size_t b, std::vector<Atom>& a) const;
    void surfels(size_t b, std::vector<SurfelQ>& q) const;
};
