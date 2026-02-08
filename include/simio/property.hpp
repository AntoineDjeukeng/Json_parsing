#pragma once

#include "simio/frame_window.hpp"

#include <cstddef>
#include <cstdint>

namespace simio {

struct TrajFrame;
struct SystemContext;

struct SolRange {
    size_t begin = 0;
    size_t end = 0;
};

struct PropertyRunContext {
    size_t nsol = 0;
    int nthreads = 0;
    const SystemContext* sys = nullptr;
};

class AProperty {
public:
    virtual ~AProperty() = default;
    virtual const char* name() const = 0;
    virtual void init(const PropertyRunContext& ctx) = 0;
    virtual size_t history() const = 0;
    virtual bool should_run(uint64_t) const { return true; }
    virtual void begin_frame(const FrameWindow<TrajFrame>&, uint64_t) {}
    virtual void map(int tid, const FrameWindow<TrajFrame>& win, uint64_t id, SolRange r) = 0;
    virtual void reduce(const FrameWindow<TrajFrame>& win, uint64_t id) = 0;
    virtual void finalize() = 0;
};

}  // namespace simio
