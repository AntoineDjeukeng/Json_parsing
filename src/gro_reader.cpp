#include "simio/gro_reader.hpp"

#include <algorithm>
#include <cctype>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace simio {

// Fixed-width field parsers (GRO atom lines).
static int32_t parse_int_field(const std::string& s, size_t pos, size_t len) {
    if (pos + len > s.size()) {
        throw std::runtime_error("GRO parse error: line too short for int field");
    }
    // std::stoi tolerates leading spaces, which is what we want for fixed-width.
    return std::stoi(s.substr(pos, len));
}

static float parse_float_field(const std::string& s, size_t pos, size_t len) {
    if (pos + len > s.size()) {
        throw std::runtime_error("GRO parse error: line too short for float field");
    }
    return std::stof(s.substr(pos, len));
}

static std::string parse_str_field(const std::string& s, size_t pos, size_t len) {
    if (pos + len > s.size()) {
        throw std::runtime_error("GRO parse error: line too short for string field");
    }
    return s.substr(pos, len);
}

// Parse box line as 3 or 9 floats.
// 3 floats => orthorhombic box: a=(v1,0,0), b=(0,v2,0), c=(0,0,v3)
// 9 floats => triclinic GRO matrix:
//   M = [ v1 v4 v5
//         v6 v2 v7
//         v8 v9 v3 ]
// box vectors are columns: a=(v1,v6,v8), b=(v4,v2,v9), c=(v5,v7,v3)
static GroBox parse_gro_box_line(const std::string& line) {
    std::istringstream iss(line);
    std::vector<float> v;
    v.reserve(9);

    float x;
    while (iss >> x) v.push_back(x);

    if (v.size() != 3 && v.size() != 9) {
        throw std::runtime_error("GRO parse error: box line must have 3 or 9 floats");
    }

    GroBox box{};
    if (v.size() == 3) {
        box.a = {v[0], 0.0f, 0.0f};
        box.b = {0.0f, v[1], 0.0f};
        box.c = {0.0f, 0.0f, v[2]};
    } else {
        const float v1 = v[0], v2 = v[1], v3 = v[2];
        const float v4 = v[3], v5 = v[4], v6 = v[5];
        const float v7 = v[6], v8 = v[7], v9 = v[8];

        box.a = {v1, v6, v8};
        box.b = {v4, v2, v9};
        box.c = {v5, v7, v3};
    }
    return box;
}

GroSnapshot read_gro_snapshot(const std::string& path) {
    std::ifstream infile(path);
    if (!infile.is_open()) {
        throw std::runtime_error("Failed to open GRO file: " + path);
    }

    std::string line;

    // Title line (ignored here; read to advance).
    if (!std::getline(infile, line)) {
        throw std::runtime_error("GRO parse error: missing title line");
    }

    // Atom count line.
    if (!std::getline(infile, line)) {
        throw std::runtime_error("GRO parse error: missing atom count line");
    }

    int32_t n_atoms = 0;
    try {
        n_atoms = std::stoi(line);
    } catch (...) {
        throw std::runtime_error("GRO parse error: invalid atom count line");
    }

    if (n_atoms < 0) {
        throw std::runtime_error("GRO parse error: negative atom count");
    }

    GroSnapshot gro;
    gro.atoms.reserve(static_cast<size_t>(n_atoms));

    // Reconstruct "real" residue_number / atom_number beyond the 5-digit GRO field.
    // GRO stores these as width-5, so they can wrap modulo 100000. For typical
    // sequential numbering, we can detect wrap when the parsed value decreases.
    int32_t prev_res_mod = -1;
    int32_t prev_atom_mod = -1;
    int64_t res_offset = 0;
    int64_t atom_offset = 0;

    bool saw_res_wrap = false;
    bool saw_atom_wrap = false;

    for (int32_t i = 0; i < n_atoms; ++i) {
        if (!std::getline(infile, line)) {
            throw std::runtime_error("GRO parse error: unexpected EOF in atom block");
        }
        if (line.size() < 44) {
            throw std::runtime_error("GRO parse error: atom line too short");
        }

        const int32_t res_mod  = parse_int_field(line, 0, 5);
        const int32_t atom_mod = parse_int_field(line, 15, 5);

        // Detect wrap-around for residue_number (mod 100000).
        if (prev_res_mod >= 0 && res_mod < prev_res_mod) {
            res_offset += 100000;
            saw_res_wrap = true;
        }

        // Detect wrap-around for atom_number (mod 100000).
        if (prev_atom_mod >= 0 && atom_mod < prev_atom_mod) {
            atom_offset += 100000;
            saw_atom_wrap = true;
        }

        GroAtom atom{};

        // Store reconstructed "real" numbers if GroAtom fields are wide enough.
        // If your GroAtom uses int32_t, this still works for moderate sizes; if you
        // want fully safe behavior for huge systems, change GroAtom atom_number/
        // residue_number to int64_t in gro_types.hpp.
        atom.residue_number = static_cast<decltype(atom.residue_number)>(static_cast<int64_t>(res_mod) + res_offset);
        atom.residue_name   = trim_copy(parse_str_field(line, 5, 5));
        atom.atom_name      = trim_copy(parse_str_field(line, 10, 5));
        atom.atom_number    = static_cast<decltype(atom.atom_number)>(static_cast<int64_t>(atom_mod) + atom_offset);

        atom.r.x = parse_float_field(line, 20, 8);
        atom.r.y = parse_float_field(line, 28, 8);
        atom.r.z = parse_float_field(line, 36, 8);

        // Optional velocities (vx, vy, vz) if present.
        // Standard GRO has them in columns 44..67 (3 floats, width 8 each).
        if (line.size() >= 68) {
            // Only parse if GroAtom supports it; if not, remove this block.
            // atom.v.x = parse_float_field(line, 44, 8);
            // atom.v.y = parse_float_field(line, 52, 8);
            // atom.v.z = parse_float_field(line, 60, 8);
            // atom.has_v = true;
        }

        gro.atoms.push_back(atom);

        prev_res_mod = res_mod;
        prev_atom_mod = atom_mod;
    }

    if (!std::getline(infile, line)) {
        throw std::runtime_error("GRO parse error: missing box line");
    }

    gro.box = parse_gro_box_line(line);

    // If you want diagnostics without changing signatures/logging infra,
    // you can leave these flags unused. They are here for easy breakpointing:
    (void)saw_res_wrap;
    (void)saw_atom_wrap;

    return gro;
}

}  // namespace simio
