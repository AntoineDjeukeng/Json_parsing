#pragma once

#include <cstdint>
#include <string>
#include <vector>

namespace simio {

struct Vec3f {
    float x;
    float y;
    float z;
};

inline std::string trim_copy(std::string s) {
    size_t start = 0;
    while (start < s.size() && (s[start] == ' ' || s[start] == '\t')) {
        ++start;
    }
    size_t end = s.size();
    while (end > start && (s[end - 1] == ' ' || s[end - 1] == '\t')) {
        --end;
    }
    return s.substr(start, end - start);
}

struct GroAtom {
    int32_t atom_number;     // file-local (1-based)
    int32_t atom_number_posposces;     // file-local (1-based)
    int32_t residue_number;  // file-local (1-based)
    std::string residue_name;
    std::string atom_name;
    Vec3f r;                 // wrapped coordinates
};


// Mlecules types
//  molecules
//    atoms
struct GroBox {
    Vec3f a;
    Vec3f b;
    Vec3f c;
};

struct GroSnapshot {
    std::vector<GroAtom> atoms;  // size = N_top
    GroBox box;
};

struct Residue {
    int32_t residue_number;
    std::string residue_name;
    int32_t atom_begin;
    int32_t atom_end;  // [begin, end)
};

struct Molecule {
    std::string name;
    int32_t residue_begin;
    int32_t residue_end;  // [begin, end)
};

struct LocalBox {
    Vec3f min;
    Vec3f max;
};

enum class Axis { X, Y, Z };

struct Channel {
    Axis axis;
    float min;
    float max;
    Vec3f center;
};

}  // namespace simio
