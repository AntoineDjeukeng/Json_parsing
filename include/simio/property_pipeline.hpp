#pragma once

#include "simio/property.hpp"

#include <memory>
#include <vector>

namespace simio {

class PropertyPipeline {
public:
    void add(std::unique_ptr<AProperty> prop);
    void init_all(const PropertyRunContext& ctx);
    void begin_frame_all(const FrameWindow<TrajFrame>& win, uint64_t id);
    void map_all(int tid, const FrameWindow<TrajFrame>& win, uint64_t id, SolRange r);
    void reduce_all(const FrameWindow<TrajFrame>& win, uint64_t id);
    void finalize_all();

    static bool can_run(const AProperty& prop, const FrameWindow<TrajFrame>& win, uint64_t id);

private:
    std::vector<std::unique_ptr<AProperty>> props_;
    bool inited_ = false;
};

}  // namespace simio
