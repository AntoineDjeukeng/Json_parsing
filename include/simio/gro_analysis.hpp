#pragma once

#include "simio/gro_types.hpp"
#include "simio/property.hpp"

#include <cstdint>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>
#include <memory>

namespace simio {

std::vector<Residue> derive_residues(const GroSnapshot& gro);
std::vector<Molecule> derive_molecules(const std::vector<Residue>& residues);
std::unordered_map<std::string, int32_t>
count_residues_by_name(const std::vector<Residue>& residues);

std::string normalize_resname(std::string s);

struct SystemConfig {
    std::unordered_set<std::string> wall_res;
    std::unordered_set<std::string> solution_res;
};

enum class ResidueClass { Wall, Solution };

struct ChannelConfig {
    bool present = false;
    int axis = 2;  // 0=X,1=Y,2=Z
    int dir = 0;   // 0=X,1=Y,2=Z (transport axis)
    int pbc = 1;   // 0=X,1=Y,2=Z
    Vec3f min_nm{0.0f, 0.0f, 0.0f};
    Vec3f max_nm{0.0f, 0.0f, 0.0f};
    bool has_minmax = false;
};

struct ProjectConfig {
    SystemConfig sys;
    ChannelConfig channel;
    std::string gro_path;
    std::string traj_path;
    std::string gro_path_raw;
    std::string traj_path_raw;
    std::string tag;
    int verbose = 1;
    int write_update = 0;
    std::string run_json;
    struct RunModule {
        std::string type;
        std::string obj_json;
    };
    struct RunConfig {
        int nthreads = 0;
        int window_capacity = 5;
        int nframes = 0;
        int begin_frame = 0;
        int end_frame = 0;
        int verbose = 1;
        std::vector<RunModule> modules;
    } run;
};

struct RunModulePlan {
    std::string type;
    std::string out_template;
    int nbins = 200;
    double xmin = 0.0;
    double xmax = 0.0;
    double zmin = 0.0;
    double zmax = 0.0;
    int axis = 0;
    bool gate_enabled = false;
    int gate_axis = 2;
    double gate_center = 0.0;
    double gate_delta = 0.0;
    double plane_pos = 0.0;
};

struct RunPlan {
    int nthreads = 0;
    int window_capacity = 5;
    int nframes = 0;
    int begin_frame = 0;
    int end_frame = 0;
    int verbose = 1;
    std::vector<std::string> tags;
    std::vector<RunModulePlan> modules;
};

struct IndexMap {
    std::vector<int32_t> top_to_sol;  // size N_top, -1 for wall atoms
    std::vector<int32_t> sol_to_top;  // size N_sol
};

struct ResidueRange {
    int32_t atom_begin;
    int32_t atom_end;  // [begin,end) in topology atom indices
    std::string residue_name;
    decltype(GroAtom::residue_number) residue_number_file;
};

struct ChannelGeom {
    bool present = false;
    int axis = 2;  // 0=X,1=Y,2=Z
    int dir = 0;   // 0=X,1=Y,2=Z (transport axis)
    int pbc = 1;   // 0=X,1=Y,2=Z
    Vec3f min_nm{0.0f, 0.0f, 0.0f};
    Vec3f max_nm{0.0f, 0.0f, 0.0f};
    bool has_minmax = false;
};

struct Selections {
    std::vector<int32_t> wall_top;  // topology atom ids
    std::vector<int32_t> sol_top;   // topology atom ids
    std::vector<int32_t> sol_sol;   // solution ids 0..N_sol-1
    std::unordered_map<std::string, std::vector<int32_t>> residues_by_type;
};

struct SystemContext {
    GroSnapshot gro;
    SystemConfig config;
    std::vector<ResidueRange> residues;
    IndexMap map;
    Selections sel;
    ChannelGeom channel;

    int32_t N_top() const;
    int32_t N_sol() const;
};

ProjectConfig load_project_config(const std::string& path);
void write_project_config(const std::string& path, const ProjectConfig& cfg);
std::vector<std::string> load_run_tags(const std::string& json_path);
RunPlan build_run_plan(const ProjectConfig& cfg, const SystemContext& sys);
std::string substitute_tag(const std::string& s, const std::string& tag);
std::vector<std::unique_ptr<AProperty>>
build_properties_from_plan(const RunPlan& plan, const ProjectConfig& cfg);

ResidueClass classify_residue(const SystemConfig& cfg, const std::string& residue_name);

LocalBox compute_local_box(const GroSnapshot& gro,
                           const std::vector<int32_t>& atom_ids);
LocalBox compute_local_box_from_mask(const GroSnapshot& gro,
                                     const std::vector<uint8_t>& mask);
std::vector<int32_t> atom_ids_from_mask(const std::vector<uint8_t>& mask);
std::vector<uint8_t> invert_mask(const std::vector<uint8_t>& m);

std::vector<uint8_t> build_wall_atom_mask(const GroSnapshot& gro,
                                          const std::vector<Residue>& residues,
                                          const SystemConfig& cfg);

ChannelConfig compute_channel_from_wall(const GroSnapshot& gro,
                                        const std::vector<Residue>& residues,
                                        const SystemConfig& sys,
                                        Axis default_axis);

float project_axis(const Vec3f& v, Axis axis);

std::vector<uint8_t> channel_mask_by_resname(const GroSnapshot& gro,
                                             const std::string& residue_name);

std::vector<uint8_t> channel_mask_by_range(int32_t n_atoms,
                                           int32_t begin_inclusive,
                                           int32_t end_exclusive);

std::unordered_map<std::string, int32_t>
count_molecules_by_name(const std::vector<Molecule>& molecules);

bool is_atom_name(const GroAtom& atom, const std::string& name);
bool is_residue_name(const GroAtom& atom, const std::string& name);

SystemContext build_system_context(const std::string& gro_path,
                                   const std::string& config_path);

SystemContext load_system_context_from_json(const std::string& json_path);

}  // namespace simio
