#pragma once

#include "simio/analysis_module.hpp"
#include "simio/traj_window.hpp"

#include <memory>
#include <string>
#include <vector>

namespace simio {

class AnalysisRunner 
{
    public:
        AnalysisRunner(const std::string& traj_path, size_t window_cap, int nthreads);

        void add_module(std::unique_ptr<AnalysisModule> module);
        void run(int nframes);

    private:
        std::string traj_path_;
        size_t window_cap_;
        int nthreads_;
        std::vector<std::unique_ptr<AnalysisModule>> modules_;
};

}  // namespace simio
