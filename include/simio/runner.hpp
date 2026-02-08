#pragma once

#include "simio/property_pipeline.hpp"

#include <cstddef>
#include <string>

namespace simio {

class Runner {
public:
    Runner(const std::string& traj_path, size_t window_cap, int nthreads);

    void run(int nframes, PropertyPipeline& pipeline, PropertyRunContext ctx);
    void run(int nframes, PropertyPipeline& pipeline, PropertyRunContext ctx,
             int begin_frame, int end_frame);

private:
    std::string traj_path_;
    size_t window_cap_;
    int nthreads_;
};

}  // namespace simio
