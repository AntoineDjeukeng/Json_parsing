#include "simio/gro_analysis.hpp"
#include "simio/property_pipeline.hpp"
#include "simio/runner.hpp"

#include <cstdlib>
#include <iostream>
#include <string>

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "Usage: simio_analyze <config.json>\n";
        return 1;
    }

    std::string json_path = argv[1];

    try {
        std::vector<std::string> tags = simio::load_run_tags(json_path);

        for (const auto& tag : tags) {
            if (!tag.empty()) {
                setenv("SIMIO_TAG", tag.c_str(), 1);
            }

            simio::ProjectConfig cfg = simio::load_project_config(json_path);
            if (cfg.traj_path.empty()) {
                throw std::runtime_error("Config missing required key: paths.traj");
            }

            simio::SystemContext sys = simio::load_system_context_from_json(json_path);
            if (cfg.write_update == 1) {
                return 0;
            }

            simio::RunPlan plan = simio::build_run_plan(cfg, sys);
            plan.tags = tags;

            if (plan.verbose > 0) {
                std::cout << "run_plan nthreads=" << plan.nthreads
                          << " window_capacity=" << plan.window_capacity
                          << " nframes=" << plan.nframes
                          << " begin=" << plan.begin_frame
                          << " end=" << plan.end_frame
                          << " tag=" << cfg.tag << "\n";
                for (const auto& mod : plan.modules) {
                    std::cout << "module type=" << mod.type << "\n";
                }
            }

            simio::PropertyPipeline pipeline;
            auto props = simio::build_properties_from_plan(plan, cfg);
            for (auto& p : props) {
                pipeline.add(std::move(p));
            }

            simio::PropertyRunContext ctx;
            ctx.nsol = static_cast<size_t>(sys.N_sol());
            ctx.nthreads = plan.nthreads;
            ctx.sys = &sys;

            simio::Runner runner(cfg.traj_path, static_cast<size_t>(plan.window_capacity), plan.nthreads);
            runner.run(plan.nframes, pipeline, ctx, plan.begin_frame, plan.end_frame);
        }

        return 0;
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }
}
