#include "simio/modules/density_z.hpp"
#include "simio/traj_window.hpp"

#include <cmath>
#include <fstream>
#include <stdexcept>

namespace simio {

DensityZModule::DensityZModule(int nbins, double zmin, double zmax, std::string out_path, int axis)
    : nbins_(nbins),
      zmin_(zmin),
      zmax_(zmax),
      inv_dz_(0.0),
      out_path_(std::move(out_path)),
      axis_(axis) {
    if (nbins_ <= 0) {
        throw std::invalid_argument("DensityZModule: nbins must be > 0");
    }
    if (zmax_ <= zmin_) {
        throw std::invalid_argument("DensityZModule: zmax must be > zmin");
    }
    if (axis_ < 0 || axis_ > 2) {
        throw std::invalid_argument("DensityZModule: axis must be 0,1,2");
    }
    inv_dz_ = static_cast<double>(nbins_) / (zmax_ - zmin_);
}

void DensityZModule::init(const ModuleContext& ctx) 
{
    int nt = (ctx.nthreads > 0) ? ctx.nthreads : 1;
    partial_.assign(static_cast<size_t>(nt), std::vector<double>(static_cast<size_t>(nbins_), 0.0));
    global_.assign(static_cast<size_t>(nbins_), 0.0);
    accum_.assign(static_cast<size_t>(nbins_), 0.0);
    frames_seen_ = 0;
}

void DensityZModule::map(int tid, const TrajFrame& frame, AtomRange range) 
{
    std::vector<double>& bins = partial_[static_cast<size_t>(tid)];
    std::fill(bins.begin(), bins.end(), 0.0);
    for (size_t i = range.begin; i < range.end; ++i) 
    {
        double v = static_cast<double>(frame.x[i * 3 + static_cast<size_t>(axis_)]);
        int bin = static_cast<int>(std::floor((v - zmin_) * inv_dz_));
        if (bin >= 0 && bin < nbins_) {
            bins[static_cast<size_t>(bin)] += 1.0;
        }
    }
}

void DensityZModule::reduce(const TrajFrame&) 
{
    std::fill(global_.begin(), global_.end(), 0.0);
    for (const auto& bins : partial_) {
        for (int b = 0; b < nbins_; ++b) 
        {
            global_[static_cast<size_t>(b)] += bins[static_cast<size_t>(b)];
        }
    }
    for (int b = 0; b < nbins_; ++b) 
    {
        accum_[static_cast<size_t>(b)] += global_[static_cast<size_t>(b)];
    }
    frames_seen_ += 1;
}

void DensityZModule::finalize() 
{
    if (frames_seen_ == 0) {
        return;
    }
    std::ofstream out(out_path_);
    if (!out) {
        throw std::runtime_error("DensityZModule: failed to open output file");
    }
    double dz = (zmax_ - zmin_) / static_cast<double>(nbins_);
    for (int b = 0; b < nbins_; ++b) {
        double zc = zmin_ + (static_cast<double>(b) + 0.5) * dz;
        double avg = accum_[static_cast<size_t>(b)] / static_cast<double>(frames_seen_);
        out << zc << " " << avg << "\n";
    }
}

}  // namespace simio
