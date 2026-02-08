#include "simio/modules/gate_lr.hpp"

#include "simio/gro_analysis.hpp"
#include "simio/traj_window.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <unordered_map>
#include <unordered_set>

namespace simio {

GateLRProperty::GateLRProperty(int axis,
                               double plane_pos,
                               bool gate_enabled, int gate_axis,
                               double gate_center, double gate_delta,
                               std::string out_path)
    : axis_(axis),
      plane_pos_(plane_pos),
      gate_enabled_(gate_enabled),
      gate_axis_(gate_axis),
      gate_center_(gate_center),
      gate_delta_(gate_delta),
      out_path_(std::move(out_path)) {}

void GateLRProperty::init(const PropertyRunContext& ctx) {
    enabled_ = (ctx.sys != nullptr);
    if (!enabled_) {
        std::cout << "gate_lr disabled: sys==nullptr\n";
        return;
    }
    if (axis_ < 0 || axis_ > 2) {
        std::cout << "gate_lr disabled: axis must be 0..2\n";
        enabled_ = false;
        return;
    }
    const auto& sys = *ctx.sys;
    pbc_.L[0] = static_cast<double>(sys.gro.box.a.x);
    pbc_.L[1] = static_cast<double>(sys.gro.box.b.y);
    pbc_.L[2] = static_cast<double>(sys.gro.box.c.z);
    if (pbc_.L[axis_] <= 0.0) {
        std::cout << "gate_lr disabled: invalid box length on axis\n";
        enabled_ = false;
        return;
    }
    plane_pos_ = pbc_.wrap_pos(axis_, plane_pos_);

    if (gate_enabled_) {
        if (gate_axis_ < 0 || gate_axis_ > 2) {
            std::cout << "gate_lr disabled: gate_axis must be 0..2\n";
            enabled_ = false;
            return;
        }
        if (pbc_.L[gate_axis_] <= 0.0) {
            std::cout << "gate_lr disabled: invalid box length on gate axis\n";
            enabled_ = false;
            return;
        }
        if (gate_delta_ < 0.0) {
            std::cout << "gate_lr disabled: gate_delta must be >= 0\n";
            enabled_ = false;
            return;
        }
        gate_center_ = pbc_.wrap_pos(gate_axis_, gate_center_);
    }

    nsol_ = ctx.nsol;
    build_reps_(sys, nsol_);
    partial_.assign(static_cast<size_t>(ctx.nthreads) * type_names_.size(), 0);
    net_.assign(type_names_.size(), 0);
    cum_.assign(type_names_.size(), 0);

    out_.open(out_path_);
    if (out_) {
        out_ << "# time";
        for (const auto& name : type_names_) {
            out_ << " cum_net_" << name;
        }
        out_ << "\n";
    }
}

void GateLRProperty::map(int tid,
                          const FrameWindow<TrajFrame>& win,
                          uint64_t id,
                          SolRange) {
    if (!enabled_ || id == 0) return;
    if (type_names_.empty()) return;

    const auto& fr   = win.by_id(id);
    const auto& prev = win.by_id(id - 1);

    const size_t nt  = static_cast<size_t>(partial_.size() / type_names_.size());
    const size_t n   = reps_.size();
    const size_t beg = (n * static_cast<size_t>(tid)) / nt;
    const size_t end = (n * (static_cast<size_t>(tid) + 1)) / nt;

    int64_t* local = &partial_[static_cast<size_t>(tid) * type_names_.size()];
    for (size_t i = 0; i < type_names_.size(); ++i) {
        local[i] = 0;
    }
    const size_t ax = static_cast<size_t>(axis_);

    for (size_t i = beg; i < end; ++i) {
        const Rep& r = reps_[i];
        const Vec3d p0 = rep_pos_(prev, r);
        const Vec3d p1 = rep_pos_(fr,   r);

        const Crossing c = crossing_event_(p0.v[ax], p1.v[ax]);
        if (!c.crossed) continue;

        if (gate_enabled_) {
            const size_t gax = static_cast<size_t>(gate_axis_);
            if (!inside_gate_at_(p0.v[gax], p1.v[gax], c.t)) continue;
        }

        local[r.type_id] += c.sign;
    }
}

void GateLRProperty::reduce(const FrameWindow<TrajFrame>& win, uint64_t id) {
    if (!enabled_) return;
    if (type_names_.empty()) return;
    const size_t ntypes = type_names_.size();
    for (size_t k = 0; k < ntypes; ++k) {
        net_[k] = 0;
    }
    for (size_t t = 0; t < partial_.size(); t += ntypes) {
        for (size_t k = 0; k < ntypes; ++k) {
            net_[k] += partial_[t + k];
        }
    }
    for (size_t k = 0; k < ntypes; ++k) {
        cum_[k] += net_[k];
    }
    if (out_) {
        const auto& fr = win.by_id(id);
        out_ << fr.time;
        for (size_t k = 0; k < ntypes; ++k) {
            out_ << " " << cum_[k];
        }
        out_ << "\n";
    }
}

void GateLRProperty::finalize() {
    if (out_) out_.close();
}

GateLRProperty::Vec3d GateLRProperty::rep_pos_(const TrajFrame& fr, const Rep& r) const {
    if (r.kind == RepKind::Single) {
        const size_t i = static_cast<size_t>(r.sol0);
        return Vec3d{{ static_cast<double>(fr.x[i*3 + 0]),
                       static_cast<double>(fr.x[i*3 + 1]),
                       static_cast<double>(fr.x[i*3 + 2]) }};
    }

    const size_t io  = static_cast<size_t>(r.sol0);
    const size_t ih1 = static_cast<size_t>(r.sol1);
    const size_t ih2 = static_cast<size_t>(r.sol2);

    Vec3d O {{ static_cast<double>(fr.x[io*3 + 0]),
               static_cast<double>(fr.x[io*3 + 1]),
               static_cast<double>(fr.x[io*3 + 2]) }};
    Vec3d H1{{ static_cast<double>(fr.x[ih1*3 + 0]),
               static_cast<double>(fr.x[ih1*3 + 1]),
               static_cast<double>(fr.x[ih1*3 + 2]) }};
    Vec3d H2{{ static_cast<double>(fr.x[ih2*3 + 0]),
               static_cast<double>(fr.x[ih2*3 + 1]),
               static_cast<double>(fr.x[ih2*3 + 2]) }};

    for (int a = 0; a < 3; ++a) {
        H1.v[a] = O.v[a] + pbc_.wrap_delta(a, H1.v[a] - O.v[a]);
        H2.v[a] = O.v[a] + pbc_.wrap_delta(a, H2.v[a] - O.v[a]);
    }
    const double mO = 16.0;
    const double mH = 1.0;
    const double inv = 1.0 / (mO + 2.0 * mH);
    return Vec3d{{ (mO * O.v[0] + mH * H1.v[0] + mH * H2.v[0]) * inv,
                   (mO * O.v[1] + mH * H1.v[1] + mH * H2.v[1]) * inv,
                   (mO * O.v[2] + mH * H1.v[2] + mH * H2.v[2]) * inv }};
}

void GateLRProperty::build_reps_(const SystemContext& sys, size_t nsol) {
    reps_.clear();
    reps_.reserve(sys.residues.size());
    type_names_.clear();

    std::unordered_set<std::string> type_set;
    type_set.reserve(sys.residues.size());
    for (const auto& res : sys.residues) {
        if (classify_residue(sys.config, res.residue_name) != ResidueClass::Solution) continue;
        type_set.insert(normalize_resname(res.residue_name));
    }
    type_names_.assign(type_set.begin(), type_set.end());
    std::sort(type_names_.begin(), type_names_.end());
	std::reverse(type_names_.begin(), type_names_.end());

    std::unordered_map<std::string, uint16_t> type_id;
    type_id.reserve(type_names_.size());
    for (size_t i = 0; i < type_names_.size(); ++i) {
        type_id[type_names_[i]] = static_cast<uint16_t>(i);
    }

    for (const auto& res : sys.residues) {
        if (classify_residue(sys.config, res.residue_name) != ResidueClass::Solution) continue;
        const std::string key = normalize_resname(res.residue_name);
        auto it = type_id.find(key);
        if (it == type_id.end()) continue;

        std::vector<int32_t> sol_atoms;
        sol_atoms.reserve(static_cast<size_t>(res.atom_end - res.atom_begin));

        int32_t o_sol = -1;
        for (int32_t top = res.atom_begin; top < res.atom_end; ++top) {
            const int32_t sol = sys.map.top_to_sol[static_cast<size_t>(top)];
            if (sol < 0 || static_cast<size_t>(sol) >= nsol) continue;
            sol_atoms.push_back(sol);

            const auto& atom = sys.gro.atoms[static_cast<size_t>(top)];
            const std::string an = normalize_resname(atom.atom_name);
            if ((an == "OW" || an == "O") && o_sol < 0) {
                o_sol = sol;
            }
        }
        if (sol_atoms.empty()) continue;

        if (sol_atoms.size() == 3) {
            Rep r;
            r.kind = RepKind::Water3;
            r.type_id = it->second;
            if (o_sol < 0) {
                r.sol0 = sol_atoms[0];
                r.sol1 = sol_atoms[1];
                r.sol2 = sol_atoms[2];
            } else {
                r.sol0 = o_sol;
                int idx = 0;
                for (int32_t s : sol_atoms) {
                    if (s == o_sol) continue;
                    if (idx == 0) r.sol1 = s;
                    else r.sol2 = s;
                    idx++;
                }
                if (idx < 2) {
                    r.sol1 = (o_sol != sol_atoms[0]) ? sol_atoms[0] : sol_atoms[1];
                    r.sol2 = (o_sol != sol_atoms[2]) ? sol_atoms[2] : sol_atoms[1];
                }
            }
            reps_.push_back(r);
        } else {
            Rep r;
            r.kind = RepKind::Single;
            r.type_id = it->second;
            r.sol0 = sol_atoms[0];
            reps_.push_back(r);
        }
    }
}

GateLRProperty::Crossing GateLRProperty::crossing_event_(double x_prev, double x_curr) const {
    Crossing c;
    const double dx = pbc_.wrap_delta(axis_, x_curr - x_prev);
    if (dx == 0.0) return c;
    const double plane_img = pbc_.closest_image(axis_, x_prev, plane_pos_);
    const double d0 = x_prev - plane_img;
    const double d1 = (x_prev + dx) - plane_img;
    if (d0 < 0.0 && d1 >= 0.0) c.sign = +1;
    else if (d0 >= 0.0 && d1 < 0.0) c.sign = -1;
    else return c;
    const double denom = (d1 - d0);
    if (denom == 0.0) return Crossing{};
    const double t = (-d0) / denom;
    if (t < 0.0 || t > 1.0) return Crossing{};
    c.crossed = true;
    c.t = t;
    return c;
}

bool GateLRProperty::inside_gate_at_(double g_prev, double g_curr, double t) const {
    const double dg = pbc_.wrap_delta(gate_axis_, g_curr - g_prev);
    const double g_at = g_prev + t * dg;
    const double dist = pbc_.wrap_delta(gate_axis_, g_at - gate_center_);
    return std::abs(dist) <= gate_delta_;
}

} // namespace simio
