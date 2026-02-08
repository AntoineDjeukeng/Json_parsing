#include "simio/thread_work.hpp"

#include <cctype>
#include <stdexcept>
#include <unordered_map>

namespace simio {

static std::string to_upper_copy(const std::string& s) {
    std::string out = s;
    for (char& c : out) {
        c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
    }
    return out;
}

static bool is_solution_residue(const SystemConfig& cfg, const std::string& residue_name) {
    if (cfg.solution_res.empty()) {
        return false;
    }
    std::string key = to_upper_copy(residue_name);
    return cfg.solution_res.find(key) != cfg.solution_res.end();
}

std::vector<ThreadData>
build_thread_work_solution_stratified(const SystemContext& ctx, int32_t nthreads) {
    int32_t T = (nthreads <= 0) ? 1 : nthreads;
    std::vector<ThreadData> threads(static_cast<size_t>(T));
    std::vector<std::unordered_map<std::string, size_t>> idx(static_cast<size_t>(T));
    for (int32_t t = 0; t < T; ++t) {
        threads[static_cast<size_t>(t)].ctx = &ctx;
        threads[static_cast<size_t>(t)].tid = t;
    }

    for (const auto& kv : ctx.sel.residues_by_type) {
        std::string type = to_upper_copy(kv.first);
        if (!is_solution_residue(ctx.config, type)) {
            continue;
        }
        const auto& rids = kv.second;
        for (int32_t i = 0; i < static_cast<int32_t>(rids.size()); ++i) {
            int32_t t = i % T;
            auto& td = threads[static_cast<size_t>(t)];
            auto& map = idx[static_cast<size_t>(t)];
            auto it = map.find(type);
            if (it == map.end()) {
                size_t pos = td.own_by_type.size();
                td.own_by_type.push_back(TypeBucket{type, {}});
                map[type] = pos;
                it = map.find(type);
            }

            int32_t rid = rids[static_cast<size_t>(i)];
            MolView mv{};
            mv.rid = rid;
            const auto& rr = ctx.residues[static_cast<size_t>(rid)];
            for (int32_t top = rr.atom_begin; top < rr.atom_end; ++top) {
                int32_t sol = ctx.map.top_to_sol[static_cast<size_t>(top)];
                if (sol >= 0) {
                    mv.sol_atoms.push_back(sol);
                }
            }
            if (mv.sol_atoms.empty()) {
                throw std::runtime_error("Solution residue has no solution-space atoms");
            }
            td.own_by_type[it->second].mols.push_back(std::move(mv));
        }
    }

    return threads;
}

}  // namespace simio
