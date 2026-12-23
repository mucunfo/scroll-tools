// sheets: shared types. Coordinates are always (z, y, x) in voxels of the prediction, unless a name says xyz.
#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <stdexcept>
#include <string>
#include <vector>

typedef uint8_t u8;
typedef uint16_t u16;
typedef uint32_t u32;
typedef uint64_t u64;
typedef int8_t i8;
typedef int16_t i16;
typedef int32_t i32;

constexpr int TILE = 64;        // working window; also the width of the halo around a block
constexpr float POS_Q = 64.f;   // surfel positions are stored in 1/64 voxel, relative to the block

// one small flat piece of sheet, as stored on disk (14 bytes)
#pragma pack(push, 1)
struct SurfelQ { u16 c[3]; i16 n[3]; u16 cnt; };
#pragma pack(pop)

// a group of about a hundred surfels that surely share a sheet; the unit of the global solve
struct Atom {
    float c[3];      // centroid, global voxels
    float n[3];      // mean normal; its length tells how flat the atom is (1 = flat)
    float area;      // voxels^2
    u32 first, count;  // its surfels in the block file
};

// evidence between two atoms. same > 0: they touch and line up. up/down: b lies on the + / - side of a's normal
struct AtomEdge { u32 a, b; float same, up, down, align; /* > 0: the normals agree */ float gup, gdown; /* gap to b, times the weight */ };

// evidence that leaves the block. The other end is given as a place and a normal (turned to agree with atom a) and is
// matched later to the surfel that the neighbour block has there
constexpr float CROSS_Q = 32.f;
struct CrossRel { u32 a; float w, gap; i16 c[3]; /* 1/32 voxel, from the block origin */ i8 n[3]; i8 kind; /* 0 same, +1 up, -1 down */ i16 pad = 0; };

struct BlockHead {
    char magic[4]; i32 origin[3]; i32 tiles[3];
    u32 surfels, atoms, edges, cross; float pitch; u32 voxels;
};

struct File {   // tiny RAII wrapper that throws instead of failing silently
    FILE* f;
    File(const std::string& p, const char* m) : f(fopen(p.c_str(), m)) { if (!f) throw std::runtime_error("cannot open " + p); }
    ~File() { if (f) fclose(f); }
    void close() { if (fclose(f)) { f = nullptr; throw std::runtime_error("write failed (disk full?)"); } f = nullptr; }
    template <class V> void write(const V* p, size_t n) { if (n && fwrite(p, sizeof(V), n, f) != n) throw std::runtime_error("write failed (disk full?)"); }
    template <class V> void read(V* p, size_t n) { if (n && fread(p, sizeof(V), n, f) != n) throw std::runtime_error("short read"); }
    template <class V> void vec(const std::vector<V>& v) { write(v.data(), v.size()); }
    template <class V> void rvec(std::vector<V>& v, size_t n) { v.resize(n); read(v.data(), n); }
    void seek(long long o) { if (fseeko(f, o, SEEK_SET)) throw std::runtime_error("seek failed"); }
};
