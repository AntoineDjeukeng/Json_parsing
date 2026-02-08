#include "simio/modules/density_x_in_z_gate.hpp"

#include "simio/gro_analysis.hpp"
#include "simio/traj_window.hpp"

#include <cmath>
#include <fstream>
#include <iostream>

namespace simio {

DensityXInZGateProperty::DensityXInZGateProperty(int nbins, std::string out_path,
                                                 double xmin, double xmax,
                                                 double zmin, double zmax,
                                                 bool use_na, bool use_cl, bool use_sol)
    : nbins_(nbins),
      xmin_(xmin),
      xmax_(xmax),
      zmin_(zmin),
      zmax_(zmax),
      out_path_(std::move(out_path)),
      use_na_(use_na),
      use_cl_(use_cl),
      use_sol_(use_sol) {
    if (nbins_ <= 0) {
        throw std::invalid_argument("DensityXInZGateProperty: bad params");
    }
}

void DensityXInZGateProperty::init(const PropertyRunContext& ctx) {
    enabled_ = (ctx.sys != nullptr);
    if (!enabled_) {
        std::cout << "density_x_in_z_gate disabled: sys==nullptr\n";
        return;
    }
    const auto& sys = *ctx.sys;
    if (zmax_ <= zmin_) {
        std::cout << "density_x_in_z_gate disabled: zmax<=zmin\n";
        enabled_ = false;
        return;
    }
    if (xmax_ <= xmin_) {
        std::cout << "density_x_in_z_gate disabled: xmax<=xmin\n";
        enabled_ = false;
        return;
    }
    inv_dx_ = static_cast<double>(nbins_) / (xmax_ - xmin_);

    nsol_ = ctx.nsol;
    species_id_.assign(nsol_, 0);

    auto mark_residue = [&](const std::string& name, uint8_t sid) -> size_t {
        size_t marked = 0;
        const std::string key = normalize_resname(name);
        for (const auto& kv : sys.sel.residues_by_type) {
            if (normalize_resname(kv.first) != key) continue;
            for (int32_t rid : kv.second) {
                const auto& res = sys.residues[static_cast<size_t>(rid)];
                for (int32_t top = res.atom_begin; top < res.atom_end; ++top) {
                    int32_t sol = sys.map.top_to_sol[static_cast<size_t>(top)];
                    if (sol < 0 || static_cast<size_t>(sol) >= species_id_.size()) continue;
                    if (sid == 3) {
                        const auto& atom = sys.gro.atoms[static_cast<size_t>(top)];
                        std::string an = normalize_resname(atom.atom_name);
                        if (an != "OW" && an != "O") continue;
                    }
                    if (species_id_[static_cast<size_t>(sol)] == 0) {
                        species_id_[static_cast<size_t>(sol)] = sid;
                        marked += 1;
                    }
                }
            }
        }
        return marked;
    };

    if (use_na_) selected_counts_[0] = mark_residue("NA", 1);
    if (use_cl_) selected_counts_[1] = mark_residue("CL", 2);
    if (use_sol_) selected_counts_[2] = mark_residue("SOL", 3);

    const size_t nthreads = static_cast<size_t>(ctx.nthreads);
    partial_.assign(nthreads, std::vector<uint32_t>(static_cast<size_t>(nbins_) * 3, 0));
    global_.assign(static_cast<size_t>(nbins_) * 3, 0);
    accum_.assign(static_cast<size_t>(nbins_) * 3, 0);
    frames_seen_ = 0;
}

void DensityXInZGateProperty::begin_frame(const FrameWindow<TrajFrame>& win, uint64_t id) {
    if (!enabled_) return;
    const auto& fr = win.by_id(id);
    Ly_ = static_cast<double>(fr.box[1][1]);
}

void DensityXInZGateProperty::map(int tid,
                                  const FrameWindow<TrajFrame>& win,
                                  uint64_t id,
                                  SolRange range) {
    if (!enabled_) return;
    const auto& fr = win.by_id(id);
    std::vector<uint32_t>& bins = partial_[static_cast<size_t>(tid)];
    std::fill(bins.begin(), bins.end(), 0);
    for (size_t i = range.begin; i < range.end; ++i) {
        if (i >= species_id_.size()) continue;
        uint8_t sid = species_id_[i];
        if (sid == 0) continue;
        double z = static_cast<double>(fr.x[i * 3 + 2]);
        if (z < zmin_ || z >= zmax_) continue;
        double x = static_cast<double>(fr.x[i * 3 + 0]);
        int xb = static_cast<int>(std::floor((x - xmin_) * inv_dx_));
        if (xb >= 0 && xb < nbins_) {
            size_t idx = (static_cast<size_t>(sid - 1) * static_cast<size_t>(nbins_)) +
                         static_cast<size_t>(xb);
            bins[idx] += 1;
        }
    }
}

void DensityXInZGateProperty::reduce(const FrameWindow<TrajFrame>&, uint64_t) {
    if (!enabled_) return;
    std::fill(global_.begin(), global_.end(), 0);
    for (const auto& bins : partial_) {
        for (size_t i = 0; i < global_.size(); ++i) {
            global_[i] += bins[i];
        }
    }
    for (size_t i = 0; i < global_.size(); ++i) {
        accum_[i] += global_[i];
    }
    frames_seen_ += 1;
}

void DensityXInZGateProperty::finalize() {
    if (!enabled_) return;
    const size_t nx = static_cast<size_t>(nbins_);
    const size_t stride = nx;
    double dx = (xmax_ - xmin_) / static_cast<double>(nbins_);
    double inv_frames = (frames_seen_ > 0) ? (1.0 / static_cast<double>(frames_seen_)) : 0.0;
    double dz = (zmax_ - zmin_);
    double Vbin = dx * Ly_ * dz;

    std::ofstream out(out_path_);
    if (out) {
        out << "# x dens_O dens_NA dens_CL\n";
        for (size_t b = 0; b < nx; ++b) {
            double x_center = xmin_ + (static_cast<double>(b) + 0.5) * dx;
            double n_na = accum_[0 * stride + b] * inv_frames;
            double n_cl = accum_[1 * stride + b] * inv_frames;
            double n_o = accum_[2 * stride + b] * inv_frames;
            double rho_na = n_na / Vbin;
            double rho_cl = n_cl / Vbin;
            double rho_o = n_o / Vbin;
            out << x_center << " " << rho_o << " " << rho_na << " " << rho_cl << "\n";
        }
    }
}

} // namespace simio
