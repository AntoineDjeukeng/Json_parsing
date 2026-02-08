#pragma once

#include "simio/pbc.hpp"
#include "simio/property.hpp"

#include <cstdint>
#include <string>
#include <fstream>
#include <vector>

namespace simio {

class GateLRProperty final : public AProperty {
public:
    GateLRProperty(int axis,
                   double plane_pos,
                   bool gate_enabled, int gate_axis,
                   double gate_center, double gate_delta,
                   std::string out_path);

    const char* name() const override { return "gate_lr"; }
    void init(const PropertyRunContext& ctx) override;
    size_t history() const override { return 1; }
    bool should_run(uint64_t) const override { return enabled_; }
    void map(int tid,
             const FrameWindow<TrajFrame>& win,
             uint64_t id,
             SolRange range) override;
    void reduce(const FrameWindow<TrajFrame>&, uint64_t id) override;
    void finalize() override;

private:
    struct Crossing { bool crossed = false; int sign = 0; double t = 0.0; };
    enum class RepKind : uint8_t { Single, Water3 };
    struct Rep {
        RepKind kind = RepKind::Single;
        int32_t sol0 = -1;
        int32_t sol1 = -1;
        int32_t sol2 = -1;
        uint16_t type_id = 0;
    };
    struct Vec3d { double v[3]; };

    Vec3d rep_pos_(const TrajFrame& fr, const Rep& r) const;
    void build_reps_(const SystemContext& sys, size_t nsol);
    Crossing crossing_event_(double x_prev, double x_curr) const;
    bool inside_gate_at_(double g_prev, double g_curr, double t) const;

private:
    int axis_ = 0;
    bool enabled_ = false;

    double plane_pos_ = 0.0;
    bool   gate_enabled_ = false;
    int    gate_axis_ = 2;
    double gate_center_ = 0.0;
    double gate_delta_  = 0.0;

    simio::Pbc3D pbc_;

    size_t nsol_ = 0;
    std::vector<std::string> type_names_;
    std::vector<Rep> reps_;
    std::vector<int64_t> partial_;
    std::vector<int64_t> net_;

    std::vector<int64_t> cum_;

    std::ofstream out_;
    std::string out_path_;
};

} // namespace simio
