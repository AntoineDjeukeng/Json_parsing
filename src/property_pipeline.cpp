#include "simio/property_pipeline.hpp"

#include <stdexcept>

namespace simio {

void PropertyPipeline::add(std::unique_ptr<AProperty> prop) {
    if (!prop) {
        throw std::invalid_argument("PropertyPipeline::add: null prop");
    }
    props_.push_back(std::move(prop));
}

void PropertyPipeline::init_all(const PropertyRunContext& ctx) {
    if (inited_) {
        return;
    }
    for (auto& p : props_) {
        p->init(ctx);
    }
    inited_ = true;
}

void PropertyPipeline::begin_frame_all(const FrameWindow<TrajFrame>& win, uint64_t id) {
    for (auto& p : props_) {
        if (can_run(*p, win, id)) {
            p->begin_frame(win, id);
        }
    }
}

void PropertyPipeline::map_all(int tid, const FrameWindow<TrajFrame>& win, uint64_t id, SolRange r) {
    for (auto& p : props_) {
        if (can_run(*p, win, id)) {
            p->map(tid, win, id, r);
        }
    }
}

void PropertyPipeline::reduce_all(const FrameWindow<TrajFrame>& win, uint64_t id) {
    for (auto& p : props_) {
        if (can_run(*p, win, id)) {
            p->reduce(win, id);
        }
    }
}

void PropertyPipeline::finalize_all() {
    for (auto& p : props_) {
        p->finalize();
    }
}

bool PropertyPipeline::can_run(const AProperty& prop, const FrameWindow<TrajFrame>& win, uint64_t id) {
    if (!prop.should_run(id)) {
        return false;
    }
    size_t h = prop.history();
    if (id < h || win.empty()) {
        return false;
    }
    uint64_t oldest = win.oldest_id();
    uint64_t newest = win.newest_id();
    return oldest <= (id - static_cast<uint64_t>(h)) && newest >= id;
}

}  // namespace simio
