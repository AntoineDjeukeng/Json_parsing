#pragma once

#include <cmath>

namespace simio {

// ----------------------------
// Basic 3D vector (double)
// ----------------------------
struct Vec3d { double v[3]; };

// ----------------------------
// Periodic Boundary Conditions
// Orthorhombic box, lengths in nm
// ----------------------------
struct Pbc3D {
    double L[3] = {0.0, 0.0, 0.0}; // nm

    Pbc3D() = default;
    Pbc3D(double Lx, double Ly, double Lz) { L[0] = Lx; L[1] = Ly; L[2] = Lz; }

    bool valid_axis(int a) const { return (0 <= a && a < 3 && L[a] > 0.0); }

    // Wrap position into [0, L)
    double wrap_pos(int a, double x) const {
        const double La = L[a];
        // assumes La > 0 (caller should ensure valid_axis)
        x -= La * std::floor(x / La);
        if (x >= La) x -= La;
        if (x < 0.0) x += La;
        return x;
    }

    // Map delta into (-L/2, L/2]
    double wrap_delta(int a, double d) const {
        const double La = L[a];
        // assumes La > 0 (caller should ensure valid_axis)
        d -= La * std::round(d / La);
        return d;
    }

    // Signed minimum-image distance from x to center
    double dist_to(int a, double x, double center) const {
        return wrap_delta(a, x - center);
    }

    // Closest periodic image of x0 to xref: returns x0 + kL nearest to xref
    double closest_image(int a, double xref, double x0) const {
        const double La = L[a];
        double rel = xref - x0;
        rel -= La * std::round(rel / La);
        return xref - rel;
    }

    void wrap_pos3(double& x, double& y, double& z) const {
        x = wrap_pos(0, x);
        y = wrap_pos(1, y);
        z = wrap_pos(2, z);
    }

    void wrap_delta3(double& dx, double& dy, double& dz) const {
        dx = wrap_delta(0, dx);
        dy = wrap_delta(1, dy);
        dz = wrap_delta(2, dz);
    }
};

// ----------------------------
// Helpers built on top of Pbc3D
// ----------------------------

// Unwrap point x to the closest image around ref (component-wise)
inline Vec3d pbc_unwrap_to_ref(const Pbc3D& pbc, const Vec3d& ref, const Vec3d& x)
{
    Vec3d out = x;
    out.v[0] = ref.v[0] + pbc.wrap_delta(0, x.v[0] - ref.v[0]);
    out.v[1] = ref.v[1] + pbc.wrap_delta(1, x.v[1] - ref.v[1]);
    out.v[2] = ref.v[2] + pbc.wrap_delta(2, x.v[2] - ref.v[2]);
    return out;
}

// Mass-weighted COM for water (O=16, H=1) with PBC-consistent unwrapping around O.
// Inputs are positions already in nm.
inline Vec3d water_com_pbc(const Pbc3D& pbc,
                           const Vec3d& O,
                           const Vec3d& H1,
                           const Vec3d& H2,
                           bool wrap_back_into_box = true)
{
    const Vec3d H1u = pbc_unwrap_to_ref(pbc, O, H1);
    const Vec3d H2u = pbc_unwrap_to_ref(pbc, O, H2);

    constexpr double mO  = 16.0;
    constexpr double mH  = 1.0;
    constexpr double inv = 1.0 / (mO + 2.0 * mH);

    Vec3d com;
    com.v[0] = (mO * O.v[0] + mH * H1u.v[0] + mH * H2u.v[0]) * inv;
    com.v[1] = (mO * O.v[1] + mH * H1u.v[1] + mH * H2u.v[1]) * inv;
    com.v[2] = (mO * O.v[2] + mH * H1u.v[2] + mH * H2u.v[2]) * inv;

    if (wrap_back_into_box) {
        com.v[0] = pbc.wrap_pos(0, com.v[0]);
        com.v[1] = pbc.wrap_pos(1, com.v[1]);
        com.v[2] = pbc.wrap_pos(2, com.v[2]);
    }
    return com;
}

} // namespace simio
