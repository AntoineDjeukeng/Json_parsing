#pragma once

#include "simio/analysis_module.hpp"

#include <string>
#include <vector>

namespace simio {

class DensityZModule final : public AnalysisModule {
public:
    DensityZModule(int nbins, double zmin, double zmax, std::string out_path, int axis = 2);

    const char* name() const override { return "density_z"; }
    void init(const ModuleContext& ctx) override;
    void map(int tid, const TrajFrame& frame, AtomRange range) override;
    void reduce(const TrajFrame& frame) override;
    void finalize() override;

private:
    int nbins_;
    double zmin_;
    double zmax_;
    double inv_dz_;
    std::string out_path_;
    int axis_;

    std::vector<std::vector<double>> partial_;
    std::vector<double> global_;
    std::vector<double> accum_;
    uint64_t frames_seen_ = 0;
};

}  // namespace simio
