#pragma once

#include "simio/property.hpp"

#include <cstdint>
#include <string>
#include <vector>

namespace simio {

class DensityXInZGateProperty final : public AProperty {
public:
    DensityXInZGateProperty(int nbins, std::string out_path,
                            double xmin, double xmax,
                            double zmin, double zmax,
                            bool use_na, bool use_cl, bool use_sol);

    const char* name() const override { return "density_x_in_z_gate"; }
    void init(const PropertyRunContext& ctx) override;
    size_t history() const override { return 0; }
    bool should_run(uint64_t) const override { return enabled_; }
    void begin_frame(const FrameWindow<TrajFrame>& win, uint64_t id) override;
    void map(int tid,
             const FrameWindow<TrajFrame>& win,
             uint64_t id,
             SolRange range) override;
    void reduce(const FrameWindow<TrajFrame>&, uint64_t) override;
    void finalize() override;

private:
    int nbins_;
    double xmin_ = 0.0;
    double xmax_ = 0.0;
    double zmin_ = 0.0;
    double zmax_ = 0.0;
    double inv_dx_ = 0.0;
    double Ly_ = 0.0;
    bool enabled_ = false;
    size_t nsol_ = 0;
    std::vector<uint8_t> species_id_;
    std::vector<std::vector<uint32_t>> partial_;
    std::vector<uint64_t> global_;
    std::vector<uint64_t> accum_;
    uint64_t frames_seen_ = 0;
    uint64_t selected_counts_[3] = {0, 0, 0};
    std::string out_path_;
    bool use_na_ = true;
    bool use_cl_ = true;
    bool use_sol_ = true;
};

} // namespace simio
