#pragma once

#include <cstddef>
#include <cstdint>

namespace simio {

struct TrajFrame;

struct AtomRange {
    size_t begin = 0;
    size_t end = 0;
};

struct ModuleContext {
    size_t natoms = 0;
    int nthreads = 0;
};

class AnalysisModule {
public:
    virtual ~AnalysisModule() = default;

    virtual const char* name() const = 0;
    virtual void init(const ModuleContext& ctx) = 0;
    virtual void map(int tid, const TrajFrame& frame, AtomRange range) = 0;
    virtual void reduce(const TrajFrame& frame) = 0;
    virtual void finalize() = 0;
};

}  // namespace simio
