#pragma once

#include "simio/gro_types.hpp"

#include <string>

namespace simio {

GroSnapshot read_gro_snapshot(const std::string& path);

}  // namespace simio
