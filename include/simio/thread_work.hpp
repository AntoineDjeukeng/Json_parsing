#pragma once

#include "simio/gro_analysis.hpp"

#include <cstdint>
#include <string>
#include <vector>

namespace simio {

struct MolView {
    int32_t rid;
    std::vector<int32_t> sol_atoms;
};

struct TypeBucket {
    std::string type;
    std::vector<MolView> mols;
};

struct ThreadData {
    const SystemContext* ctx = nullptr;
    int32_t tid = 0;
    std::vector<TypeBucket> own_by_type;
};

std::vector<ThreadData>
build_thread_work_solution_stratified(const SystemContext& ctx, int32_t nthreads);

}  // namespace simio
