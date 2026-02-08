#include "simio/gro_analysis.hpp"
#include "simio/property.hpp"
#include "simio/modules/density_x_in_z_gate.hpp"
#include "simio/modules/gate_lr.hpp"
#include "simio/gro_reader.hpp"

#include <algorithm>
#include <cctype>
#include <fstream>
#include <sstream>
#include <iomanip>
#include <memory>
#include <stdexcept>
#include <unordered_set>

namespace simio {

int32_t SystemContext::N_top() const {
    return static_cast<int32_t>(gro.atoms.size());
}

int32_t SystemContext::N_sol() const {
    return static_cast<int32_t>(map.sol_to_top.size());
}

std::vector<Residue> derive_residues(const GroSnapshot& gro) {
    std::vector<Residue> residues;
    if (gro.atoms.empty()) {
        return residues;
    }

    int32_t current_resnum = gro.atoms[0].residue_number;
    std::string current_resname = gro.atoms[0].residue_name;
    int32_t begin = 0;

    for (int32_t i = 1; i < static_cast<int32_t>(gro.atoms.size()); ++i) {
        const auto& atom = gro.atoms[static_cast<size_t>(i)];
        if (atom.residue_number != current_resnum) {
            residues.push_back(Residue{current_resnum, current_resname, begin, i});
            current_resnum = atom.residue_number;
            current_resname = atom.residue_name;
            begin = i;
        }
    }
    residues.push_back(Residue{current_resnum, current_resname, begin,
                               static_cast<int32_t>(gro.atoms.size())});
    return residues;
}

std::vector<Molecule> derive_molecules(const std::vector<Residue>& residues) {
    std::vector<Molecule> molecules;
    molecules.reserve(residues.size());
    for (int32_t i = 0; i < static_cast<int32_t>(residues.size()); ++i) {
        const auto& res = residues[static_cast<size_t>(i)];
        molecules.push_back(Molecule{res.residue_name, i, i + 1});
    }
    return molecules;
}

std::unordered_map<std::string, int32_t>
count_residues_by_name(const std::vector<Residue>& residues) {
    std::unordered_map<std::string, int32_t> counts;
    for (const auto& res : residues) {
        ++counts[res.residue_name];
    }
    return counts;
}

std::string normalize_resname(std::string s) {
    s = trim_copy(s);
    for (char& c : s) {
        c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
    }
    return s;
}

static std::string read_file_to_string(const std::string& path) {
    std::ifstream infile(path);
    if (!infile.is_open()) {
        throw std::runtime_error("Failed to open config: " + path);
    }
    std::ostringstream oss;
    oss << infile.rdbuf();
    return oss.str();
}

static std::vector<std::string> parse_string_array(const std::string& json,
                                                   const std::string& key,
                                                   bool required) {
    std::string needle = "\"" + key + "\"";
    size_t pos = json.find(needle);
    if (pos == std::string::npos) {
        if (required) {
            throw std::runtime_error("Config missing required key: " + key);
        }
        return {};
    }
    pos = json.find(':', pos + needle.size());
    if (pos == std::string::npos) {
        throw std::runtime_error("Config parse error after key: " + key);
    }
    pos = json.find('[', pos);
    if (pos == std::string::npos) {
        throw std::runtime_error("Config parse error: expected array for key: " + key);
    }
    size_t end = json.find(']', pos);
    if (end == std::string::npos) {
        throw std::runtime_error("Config parse error: unterminated array for key: " + key);
    }

    std::vector<std::string> values;
    size_t i = pos + 1;
    while (i < end) {
        while (i < end && std::isspace(static_cast<unsigned char>(json[i]))) {
            ++i;
        }
        if (i >= end) {
            break;
        }
        if (json[i] == '"') {
            size_t j = i + 1;
            while (j < end && json[j] != '"') {
                if (json[j] == '\\' && j + 1 < end) {
                    j += 2;
                } else {
                    ++j;
                }
            }
            if (j >= end) {
                throw std::runtime_error("Config parse error: unterminated string");
            }
            std::string raw = json.substr(i + 1, j - (i + 1));
            values.push_back(raw);
            i = j + 1;
        } else {
            ++i;
        }
    }
    return values;
}

static int axis_int_from_string(const std::string& s, int def_axis) {
    std::string v = normalize_resname(s);
    if (v == "X") return 0;
    if (v == "Y") return 1;
    if (v == "Z") return 2;
    return def_axis;
}

static int axis_int_from_axis(Axis axis) {
    return (axis == Axis::X) ? 0 : (axis == Axis::Y) ? 1 : 2;
}

static float axis_value(const Vec3f& v, int axis) {
    return (axis == 0) ? v.x : (axis == 1) ? v.y : v.z;
}

static void apply_gap_on_axis(const GroSnapshot& gro,
                              const std::vector<int32_t>& wall_ids,
                              int axis,
                              Vec3f& minv,
                              Vec3f& maxv) {
    std::vector<float> axis_vals;
    axis_vals.reserve(wall_ids.size());
    for (int32_t id : wall_ids) {
        const auto& r = gro.atoms[static_cast<size_t>(id)].r;
        axis_vals.push_back(axis_value(r, axis));
    }
    std::sort(axis_vals.begin(), axis_vals.end());
    std::vector<float> uniq;
    uniq.reserve(axis_vals.size());
    const float eps = 1e-4f;
    for (float v : axis_vals) {
        if (uniq.empty() || std::abs(v - uniq.back()) > eps) {
            uniq.push_back(v);
        }
    }

    float axis_min = axis_value(minv, axis);
    float axis_max = axis_value(maxv, axis);
    float center = 0.5f * (axis_min + axis_max);

    float lower = axis_min;
    float upper = axis_max;
    for (float v : uniq) {
        if (v <= center) {
            lower = v;
        } else {
            upper = v;
            break;
        }
    }

    if (axis == 0) {
        minv.x = lower;
        maxv.x = upper;
    } else if (axis == 1) {
        minv.y = lower;
        maxv.y = upper;
    } else {
        minv.z = lower;
        maxv.z = upper;
    }
}


static bool extract_string_value(const std::string& json,
                                 const std::string& key,
                                 std::string& out) {
    std::string needle = "\"" + key + "\"";
    size_t pos = json.find(needle);
    if (pos == std::string::npos) {
        return false;
    }
    pos = json.find(':', pos + needle.size());
    if (pos == std::string::npos) {
        return false;
    }
    pos = json.find('"', pos);
    if (pos == std::string::npos) {
        return false;
    }
    size_t end = json.find('"', pos + 1);
    if (end == std::string::npos) {
        return false;
    }
    out = json.substr(pos + 1, end - pos - 1);
    return true;
}

static bool extract_int_value(const std::string& json,
                              const std::string& key,
                              int& out) {
    std::string needle = "\"" + key + "\"";
    size_t pos = json.find(needle);
    if (pos == std::string::npos) {
        return false;
    }
    pos = json.find(':', pos + needle.size());
    if (pos == std::string::npos) {
        return false;
    }
    size_t start = pos + 1;
    while (start < json.size() && std::isspace(static_cast<unsigned char>(json[start]))) {
        ++start;
    }
    size_t end = start;
    if (end < json.size() && (json[end] == '-' || json[end] == '+')) {
        ++end;
    }
    size_t digits_start = end;
    while (end < json.size() && std::isdigit(static_cast<unsigned char>(json[end]))) {
        ++end;
    }
    if (digits_start == end) {
        return false;
    }
    for (size_t i = end; i < json.size() && !std::isspace(static_cast<unsigned char>(json[i])); ++i) {
        if (json[i] == ',' || json[i] == '}' || json[i] == ']') {
            break;
        }
        return false;
    }
    out = std::stoi(json.substr(start, end - start));
    return true;
}

static bool extract_double_value(const std::string& json,
                                 const std::string& key,
                                 double& out) {
    const std::string needle = "\"" + key + "\"";
    size_t pos = json.find(needle);
    if (pos == std::string::npos) return false;
    pos = json.find(':', pos + needle.size());
    if (pos == std::string::npos) return false;
    size_t start = pos + 1;
    while (start < json.size() && std::isspace(static_cast<unsigned char>(json[start]))) start++;
    size_t end = start;
    while (end < json.size() &&
           (std::isdigit(static_cast<unsigned char>(json[end])) || json[end] == '.' ||
            json[end] == '-' || json[end] == '+')) end++;
    out = std::stod(json.substr(start, end - start));
    return true;
}

static bool json_has_key(const std::string& json, const std::string& key) {
    std::string needle = "\"" + key + "\"";
    return json.find(needle) != std::string::npos;
}

static bool extract_number_array3(const std::string& json,
                                  const std::string& key,
                                  Vec3f& out) {
    std::string needle = "\"" + key + "\"";
    size_t pos = json.find(needle);
    if (pos == std::string::npos) {
        return false;
    }
    pos = json.find(':', pos + needle.size());
    if (pos == std::string::npos) {
        return false;
    }
    pos = json.find('[', pos);
    if (pos == std::string::npos) {
        return false;
    }
    size_t end = json.find(']', pos);
    if (end == std::string::npos) {
        return false;
    }
    std::string arr = json.substr(pos + 1, end - pos - 1);
    std::stringstream ss(arr);
    float v[3] = {0.0f, 0.0f, 0.0f};
    for (int i = 0; i < 3; ++i) {
        if (!(ss >> v[i])) {
            return false;
        }
        if (ss.peek() == ',') {
            ss.ignore();
        }
    }
    out = {v[0], v[1], v[2]};
    return true;
}

static bool extract_object(const std::string& json,
                           const std::string& key,
                           std::string& out) {
    std::string needle = "\"" + key + "\"";
    size_t pos = json.find(needle);
    if (pos == std::string::npos) {
        return false;
    }
    pos = json.find('{', pos + needle.size());
    if (pos == std::string::npos) {
        return false;
    }
    int depth = 0;
    size_t i = pos;
    for (; i < json.size(); ++i) {
        if (json[i] == '{') {
            ++depth;
        } else if (json[i] == '}') {
            --depth;
            if (depth == 0) {
                out = json.substr(pos, i - pos + 1);
                return true;
            }
        }
    }
    return false;
}

static bool extract_object_array(const std::string& json,
                                 const std::string& key,
                                 std::vector<std::string>& out) {
    out.clear();
    const std::string needle = "\"" + key + "\"";
    size_t pos = json.find(needle);
    if (pos == std::string::npos) {
        return false;
    }
    pos = json.find(':', pos + needle.size());
    if (pos == std::string::npos) {
        throw std::runtime_error("Config parse error after key: " + key);
    }
    pos = json.find('[', pos);
    if (pos == std::string::npos) {
        throw std::runtime_error("Config parse error: expected array for key: " + key);
    }
    size_t i = pos + 1;
    int depth = 0;
    size_t obj_start = std::string::npos;
    for (; i < json.size(); ++i) {
        char c = json[i];
        if (c == '{') {
            if (depth == 0) {
                obj_start = i;
            }
            depth++;
        } else if (c == '}') {
            depth--;
            if (depth == 0 && obj_start != std::string::npos) {
                out.push_back(json.substr(obj_start, i - obj_start + 1));
                obj_start = std::string::npos;
            }
        } else if (c == ']' && depth == 0) {
            break;
        }
    }
    return true;
}

std::string substitute_tag(const std::string& path, const std::string& tag) {
    if (tag.empty()) {
        return path;
    }
    std::string out = path;
    const std::string k1 = "${tag}";
    const std::string k2 = "{tag}";
    size_t pos = 0;
    while ((pos = out.find(k1, pos)) != std::string::npos) {
        out.replace(pos, k1.size(), tag);
        pos += tag.size();
    }
    pos = 0;
    while ((pos = out.find(k2, pos)) != std::string::npos) {
        out.replace(pos, k2.size(), tag);
        pos += tag.size();
    }
    return out;
}

static bool extract_string_array(const std::string& json,
                                 const std::string& key,
                                 std::vector<std::string>& out) {
    out.clear();
    const std::string needle = "\"" + key + "\"";
    size_t pos = json.find(needle);
    if (pos == std::string::npos) return false;
    pos = json.find('[', pos + needle.size());
    if (pos == std::string::npos) return false;
    size_t i = pos + 1;
    while (i < json.size()) {
        while (i < json.size() && std::isspace(static_cast<unsigned char>(json[i]))) i++;
        if (i >= json.size() || json[i] == ']') break;
        if (json[i] != '"') {
            return false;
        }
        size_t start = i + 1;
        size_t end = json.find('"', start);
        if (end == std::string::npos) return false;
        out.push_back(json.substr(start, end - start));
        i = end + 1;
        while (i < json.size() && json[i] != ',' && json[i] != ']') i++;
        if (i < json.size() && json[i] == ',') i++;
    }
    return true;
}

static std::vector<std::string> make_tag_range(int start, int end, int pad) {
    std::vector<std::string> tags;
    if (start <= 0 || end <= 0 || end < start) return tags;
    for (int v = start; v <= end; ++v) {
        std::ostringstream oss;
        if (pad > 0) {
            oss << std::setw(pad) << std::setfill('0') << v;
        } else {
            oss << v;
        }
        tags.push_back(oss.str());
    }
    return tags;
}

std::vector<std::string> load_run_tags(const std::string& json_path) {
    std::string json = read_file_to_string(json_path);
    std::vector<std::string> tags;
    std::string run_obj;
    if (extract_object(json, "run", run_obj)) {
        extract_string_array(run_obj, "tags", tags);
        if (tags.empty()) {
            int tag_start = 0;
            int tag_end = 0;
            int tag_pad = 2;
            bool has_start = extract_int_value(run_obj, "tag_start", tag_start);
            bool has_end = extract_int_value(run_obj, "tag_end", tag_end);
            extract_int_value(run_obj, "tag_pad", tag_pad);
            if (has_start && has_end) {
                tags = make_tag_range(tag_start, tag_end, tag_pad);
            }
        }
    }
    if (tags.empty()) {
        tags.push_back("");
    }
    return tags;
}

RunPlan build_run_plan(const ProjectConfig& cfg, const SystemContext& sys) {
    RunPlan plan;
    plan.nthreads = cfg.run.nthreads;
    plan.window_capacity = cfg.run.window_capacity;
    plan.begin_frame = cfg.run.begin_frame;
    plan.end_frame = cfg.run.end_frame;
    plan.nframes = cfg.run.nframes;
    if (plan.end_frame > 0) {
        int span = plan.end_frame - plan.begin_frame;
        plan.nframes = (span > 0) ? span : 0;
    }
    plan.verbose = cfg.run.verbose;
    for (const auto& mod : cfg.run.modules) {
        RunModulePlan m;
        m.type = mod.type;
        if (mod.type == "density_1d") {
            m.out_template = "density_x_num_nm3.dat";
            extract_string_value(mod.obj_json, "out", m.out_template);
            m.nbins = 200;
            extract_int_value(mod.obj_json, "nbins", m.nbins);
            m.xmin = 0.0;
            m.xmax = sys.gro.box.a.x;
            std::string x_range_obj;
            if (extract_object(mod.obj_json, "x_range", x_range_obj)) {
                std::string source;
                extract_string_value(x_range_obj, "source", source);
                if (source == "explicit") {
                    extract_double_value(x_range_obj, "min", m.xmin);
                    extract_double_value(x_range_obj, "max", m.xmax);
                }
            }
            m.zmin = sys.channel.min_nm.z;
            m.zmax = sys.channel.max_nm.z;
            std::string gate_obj, gate_range_obj;
            if (extract_object(mod.obj_json, "gate", gate_obj) &&
                extract_object(gate_obj, "range", gate_range_obj)) {
                std::string source;
                extract_string_value(gate_range_obj, "source", source);
                if (source == "explicit") {
                    extract_double_value(gate_range_obj, "min", m.zmin);
                    extract_double_value(gate_range_obj, "max", m.zmax);
                }
            }
        } else if (mod.type == "gate_lr") {
            m.out_template = "gate_lr.dat";
            extract_string_value(mod.obj_json, "out", m.out_template);
            m.axis = 0;
            extract_int_value(mod.obj_json, "axis", m.axis);
            int gate_axis = 2;
            double gate_min = sys.channel.min_nm.z;
            double gate_max = sys.channel.max_nm.z;
            std::string gate_obj, gate_range_obj;
            if (extract_object(mod.obj_json, "gate", gate_obj)) {
                if (extract_object(gate_obj, "range", gate_range_obj)) {
                    m.gate_enabled = true;
                    extract_int_value(gate_range_obj, "axis", gate_axis);
                    std::string source;
                    extract_string_value(gate_range_obj, "source", source);
                    if (source == "explicit") {
                        extract_double_value(gate_range_obj, "min", gate_min);
                        extract_double_value(gate_range_obj, "max", gate_max);
                    }
                }
            }
            m.gate_axis = gate_axis;
            const double ch_min_axis = (m.axis == 0) ? sys.channel.min_nm.x :
                                       (m.axis == 1) ? sys.channel.min_nm.y :
                                                      sys.channel.min_nm.z;
            const double ch_max_axis = (m.axis == 0) ? sys.channel.max_nm.x :
                                       (m.axis == 1) ? sys.channel.max_nm.y :
                                                      sys.channel.max_nm.z;
            m.plane_pos = 0.5 * (ch_min_axis + ch_max_axis);
            const double ch_min_gate = (gate_axis == 0) ? sys.channel.min_nm.x :
                                       (gate_axis == 1) ? sys.channel.min_nm.y :
                                                          sys.channel.min_nm.z;
            const double ch_max_gate = (gate_axis == 0) ? sys.channel.max_nm.x :
                                       (gate_axis == 1) ? sys.channel.max_nm.y :
                                                          sys.channel.max_nm.z;
            if (!m.gate_enabled) {
                gate_min = ch_min_gate;
                gate_max = ch_max_gate;
            }
            m.gate_center = 0.5 * (gate_min + gate_max);
            m.gate_delta = 0.5 * (gate_max - gate_min);
            if (!gate_obj.empty()) {
                double gc = m.gate_center;
                double gd = m.gate_delta;
                if (extract_double_value(gate_obj, "center", gc)) {
                    if (!extract_double_value(gate_obj, "delta", gd)) {
                        throw std::runtime_error("Config parse error: gate.delta required when gate.center is set");
                    }
                    m.gate_center = gc;
                    m.gate_delta = gd;
                    m.gate_enabled = true;
                }
            }
            extract_double_value(mod.obj_json, "plane_pos", m.plane_pos);
        }
        plan.modules.push_back(m);
    }
    return plan;
}

std::vector<std::unique_ptr<AProperty>>
build_properties_from_plan(const RunPlan& plan, const ProjectConfig& cfg) {
    std::vector<std::unique_ptr<AProperty>> props;
    props.reserve(plan.modules.size());
    for (const auto& mod : plan.modules) {
        if (mod.type == "density_1d") {
            std::string out = substitute_tag(mod.out_template, cfg.tag);
            props.push_back(std::make_unique<DensityXInZGateProperty>(mod.nbins, out,
                                                                      mod.xmin, mod.xmax,
                                                                      mod.zmin, mod.zmax,
                                                                      true, true, true));
        } else if (mod.type == "gate_lr") {
            std::string out = substitute_tag(mod.out_template, cfg.tag);
            props.push_back(std::make_unique<GateLRProperty>(mod.axis,
                                                             mod.plane_pos,
                                                             mod.gate_enabled, mod.gate_axis,
                                                             mod.gate_center, mod.gate_delta, out));
        } else {
            throw std::runtime_error("Unknown module type in run plan: " + mod.type);
        }
    }
    return props;
}
ProjectConfig load_project_config(const std::string& path) {
    std::string json = read_file_to_string(path);
    ProjectConfig cfg;

    auto wall = parse_string_array(json, "wall_residues", false);
    for (const auto& s : wall) {
        cfg.sys.wall_res.insert(normalize_resname(s));
    }

    auto sol = parse_string_array(json, "solution_residues", false);
    for (const auto& s : sol) {
        cfg.sys.solution_res.insert(normalize_resname(s));
    }

    if (cfg.sys.wall_res.empty() && cfg.sys.solution_res.empty()) {
        throw std::runtime_error("Config must provide wall_residues and/or solution_residues");
    }

    if (cfg.sys.wall_res.empty() && cfg.sys.solution_res.empty()) {
        throw std::runtime_error("Config must provide wall_residues and/or solution_residues");
    }

    std::string tag;
    if (const char* env = std::getenv("SIMIO_TAG")) {
        tag = env;
    } else {
        std::string tag_str;
        if (extract_string_value(json, "tag", tag_str)) {
            tag = tag_str;
        } else {
            int tag_int = 0;
            if (extract_int_value(json, "tag", tag_int)) {
                tag = std::to_string(tag_int);
            } else {
                std::string run_obj;
                if (extract_object(json, "run", run_obj)) {
                    if (extract_string_value(run_obj, "tag", tag_str)) {
                        tag = tag_str;
                    } else if (extract_int_value(run_obj, "tag", tag_int)) {
                        tag = std::to_string(tag_int);
                    }
                }
            }
        }
    }

    cfg.tag = tag;

    std::string paths_obj;
    if (extract_object(json, "paths", paths_obj)) {
        std::string gro_path;
        if (extract_string_value(paths_obj, "gro", gro_path)) {
			cfg.gro_path_raw=gro_path;
            cfg.gro_path = substitute_tag(gro_path, tag);
        } else if (json_has_key(paths_obj, "gro")) {
            throw std::runtime_error("Config parse error: paths.gro must be a string");
        }
        std::string traj_path;
        if (extract_string_value(paths_obj, "traj", traj_path)) {
			cfg.traj_path_raw = traj_path;
            cfg.traj_path = substitute_tag(traj_path, tag);
        } else if (json_has_key(paths_obj, "traj")) {
            throw std::runtime_error("Config parse error: paths.traj must be a string");
        }
    } else {
        throw std::runtime_error("Config missing required key: paths.gro");
    }

    if (cfg.gro_path.empty()) {
        throw std::runtime_error("Config missing required key: paths.gro");
    }

    std::string channel_obj;
    if (!extract_object(json, "channel", channel_obj)) {
        throw std::runtime_error("Config missing required key: channel");
    }
    cfg.channel.present = true;

    int axis = cfg.channel.axis;
    if (extract_int_value(channel_obj, "axis", axis)) {
        if (axis < 0 || axis > 2) {
            throw std::runtime_error("Config parse error: channel.axis must be int 0..2");
        }
        cfg.channel.axis = axis;
    } else if (json_has_key(channel_obj, "axis")) {
        std::string axis_str;
        if (!extract_string_value(channel_obj, "axis", axis_str)) {
            throw std::runtime_error("Config parse error: channel.axis must be int 0..2 or \"X\"/\"Y\"/\"Z\"");
        }
        int axis_int = axis_int_from_string(axis_str, 0);
        if (axis_int < 0 || axis_int > 2) {
            throw std::runtime_error("Config parse error: channel.axis must be int 0..2");
        }
        cfg.channel.axis = axis_int;
    } else {
        throw std::runtime_error("Config missing required key: channel.axis (int 0..2)");
    }

    int dir = cfg.channel.dir;
    if (extract_int_value(channel_obj, "dir", dir)) {
        if (dir < 0 || dir > 2) {
            throw std::runtime_error("Config parse error: channel.dir must be int 0..2");
        }
        cfg.channel.dir = dir;
    } else if (extract_int_value(channel_obj, "direction", dir)) {
        if (dir < 0 || dir > 2) {
            throw std::runtime_error("Config parse error: channel.direction must be int 0..2");
        }
        cfg.channel.dir = dir;
    } else {
        throw std::runtime_error("Config missing required key: channel.dir (int 0..2)");
    }

    int pbc = cfg.channel.pbc;
    if (extract_int_value(channel_obj, "pbc", pbc)) {
        if (pbc < 0 || pbc > 2) {
            throw std::runtime_error("Config parse error: channel.pbc must be int 0..2");
        }
        cfg.channel.pbc = pbc;
    } else if (json_has_key(channel_obj, "pbc")) {
        throw std::runtime_error("Config parse error: channel.pbc must be int 0..2");
    } else {
        cfg.channel.pbc = 3 - cfg.channel.axis - cfg.channel.dir;
        if (cfg.channel.pbc < 0 || cfg.channel.pbc > 2) {
            cfg.channel.pbc = 0;
        }
    }

    Vec3f minv3{};
    Vec3f maxv3{};
    bool has_min = extract_number_array3(channel_obj, "min_nm", minv3);
    bool has_max = extract_number_array3(channel_obj, "max_nm", maxv3);
    if (!has_min && json_has_key(channel_obj, "min_nm")) {
        throw std::runtime_error("Config parse error: channel.min_nm must be [x,y,z]");
    }
    if (!has_max && json_has_key(channel_obj, "max_nm")) {
        throw std::runtime_error("Config parse error: channel.max_nm must be [x,y,z]");
    }
    if (has_min && has_max) {
        cfg.channel.min_nm = minv3;
        cfg.channel.max_nm = maxv3;
        cfg.channel.has_minmax = true;
    }

    int verbose = cfg.verbose;
    if (extract_int_value(json, "verbose", verbose)) {
        if (verbose < 0 || verbose > 2) {
            throw std::runtime_error("Config parse error: verbose must be int 0..2");
        }
        cfg.verbose = verbose;
    } else if (json_has_key(json, "verbose")) {
        throw std::runtime_error("Config parse error: verbose must be int 0..2");
    }

    int write_update = cfg.write_update;
    if (extract_int_value(json, "write_update", write_update)) {
        if (write_update != 0 && write_update != 1) {
            throw std::runtime_error("Config parse error: write_update must be int 0 or 1");
        }
        cfg.write_update = write_update;
    } else if (json_has_key(json, "write_update")) {
        throw std::runtime_error("Config parse error: write_update must be int 0 or 1");
    }

    std::string run_obj;
    if (extract_object(json, "run", run_obj)) {
        cfg.run_json = run_obj;
        int v = 0;
        if (extract_int_value(run_obj, "nthreads", v)) cfg.run.nthreads = v;
        if (extract_int_value(run_obj, "window_capacity", v)) cfg.run.window_capacity = v;
        if (extract_int_value(run_obj, "nframes", v)) cfg.run.nframes = v;
        if (extract_int_value(run_obj, "begin", v)) cfg.run.begin_frame = v;
        if (extract_int_value(run_obj, "begin_frame", v)) cfg.run.begin_frame = v;
        if (extract_int_value(run_obj, "end", v)) cfg.run.end_frame = v;
        if (extract_int_value(run_obj, "end_frame", v)) cfg.run.end_frame = v;
        if (extract_int_value(run_obj, "verbose", v)) cfg.run.verbose = v;
        if (cfg.run.begin_frame < 0 || cfg.run.end_frame < 0) {
            throw std::runtime_error("Config parse error: run.begin/run.end must be >= 0");
        }
        std::vector<std::string> mods;
        if (extract_object_array(run_obj, "modules", mods)) {
            for (const auto& obj : mods) {
                std::string type;
                if (extract_string_value(obj, "type", type)) {
                    ProjectConfig::RunModule m;
                    m.type = type;
                    m.obj_json = obj;
                    cfg.run.modules.push_back(std::move(m));
                }
            }
        }
    }

    return cfg;
}

void write_project_config(const std::string& path, const ProjectConfig& cfg) {
    std::ofstream out(path);
    if (!out.is_open()) {
        throw std::runtime_error("Failed to write config: " + path);
    }
    out << "{\n";
    out << "  \"wall_residues\": [";
    bool first = true;
    for (const auto& s : cfg.sys.wall_res) {
        if (!first) out << ", ";
        out << "\"" << s << "\"";
        first = false;
    }
    out << "]";

    if (!cfg.sys.solution_res.empty()) {
        out << ",\n  \"solution_residues\": [";
        first = true;
        for (const auto& s : cfg.sys.solution_res) {
            if (!first) out << ", ";
            out << "\"" << s << "\"";
            first = false;
        }
        out << "]";
    }

    const std::string& gro_out = cfg.gro_path_raw.empty() ? cfg.gro_path : cfg.gro_path_raw;
    const std::string& traj_out = cfg.traj_path_raw.empty() ? cfg.traj_path : cfg.traj_path_raw;
    if (!gro_out.empty()) {
        out << ",\n  \"paths\": {\n";
        out << "    \"gro\": \"" << gro_out << "\"";
        if (!traj_out.empty()) {
            out << ",\n    \"traj\": \"" << traj_out << "\"";
        }
        out << "\n  }";
    } else if (!traj_out.empty()) {
        out << ",\n  \"paths\": {\n";
        out << "    \"traj\": \"" << traj_out << "\"\n";
        out << "  }";
    }


    if (cfg.channel.present || cfg.channel.has_minmax) {
        out << ",\n  \"channel\": {\n";
        out << "    \"axis\": " << cfg.channel.axis << ",\n";
        out << "    \"dir\": " << cfg.channel.dir;
        if (cfg.channel.has_minmax) {
            out << ",\n    \"min_nm\": ["
                << cfg.channel.min_nm.x << ", "
                << cfg.channel.min_nm.y << ", "
                << cfg.channel.min_nm.z << "],\n";
            out << "    \"max_nm\": ["
                << cfg.channel.max_nm.x << ", "
                << cfg.channel.max_nm.y << ", "
                << cfg.channel.max_nm.z << "]";
        }
        out << "\n  }";
    }

    if (!cfg.run_json.empty()) {
        out << ",\n  \"run\": " << cfg.run_json;
    }

    out << ",\n  \"verbose\": " << cfg.verbose;
    out << ",\n  \"write_update\": " << cfg.write_update;

    out << "\n}\n";
}

ResidueClass classify_residue(const SystemConfig& cfg, const std::string& residue_name) {
    std::string key = normalize_resname(residue_name);
    if (cfg.wall_res.find(key) != cfg.wall_res.end()) {
        return ResidueClass::Wall;
    }
    if (!cfg.solution_res.empty()) {
        return (cfg.solution_res.find(key) != cfg.solution_res.end())
                   ? ResidueClass::Solution
                   : ResidueClass::Wall;
    }
    return ResidueClass::Solution;
}

LocalBox compute_local_box(const GroSnapshot& gro,
                           const std::vector<int32_t>& atom_ids) {
    LocalBox box{};
    box.min = {0.0f, 0.0f, 0.0f};
    box.max = {0.0f, 0.0f, 0.0f};

    bool any = false;
    for (int32_t id : atom_ids) {
        if (id < 0 || static_cast<size_t>(id) >= gro.atoms.size()) {
            continue;
        }
        const auto& r = gro.atoms[static_cast<size_t>(id)].r;
        if (!any) {
            box.min = r;
            box.max = r;
            any = true;
        } else {
            box.min.x = std::min(box.min.x, r.x);
            box.min.y = std::min(box.min.y, r.y);
            box.min.z = std::min(box.min.z, r.z);
            box.max.x = std::max(box.max.x, r.x);
            box.max.y = std::max(box.max.y, r.y);
            box.max.z = std::max(box.max.z, r.z);
        }
    }
    return box;
}

LocalBox compute_local_box_from_mask(const GroSnapshot& gro,
                                     const std::vector<uint8_t>& mask) {
    return compute_local_box(gro, atom_ids_from_mask(mask));
}

std::vector<uint8_t> invert_mask(const std::vector<uint8_t>& m) {
    std::vector<uint8_t> out(m.size(), 0);
    for (size_t i = 0; i < m.size(); ++i) {
        out[i] = (m[i] == 0) ? 1 : 0;
    }
    return out;
}

std::vector<uint8_t> build_wall_atom_mask(const GroSnapshot& gro,
                                          const std::vector<Residue>& residues,
                                          const SystemConfig& cfg) {
    std::vector<uint8_t> mask(gro.atoms.size(), 0);
    for (size_t i = 0; i < residues.size(); ++i) {
        const auto& res = residues[i];
        if (classify_residue(cfg, res.residue_name) == ResidueClass::Wall) {
            int32_t b = std::max<int32_t>(0, res.atom_begin);
            int32_t e = std::min<int32_t>(static_cast<int32_t>(gro.atoms.size()),
                                          res.atom_end);
            for (int32_t a = b; a < e; ++a) {
                mask[static_cast<size_t>(a)] = 1;
            }
        }
    }
    return mask;
}

ChannelConfig compute_channel_from_wall(const GroSnapshot& gro,
                                        const std::vector<Residue>& residues,
                                        const SystemConfig& sys,
                                        Axis default_axis) {
    ChannelConfig ch;
    auto wall_mask = build_wall_atom_mask(gro, residues, sys);
    auto wall_ids = atom_ids_from_mask(wall_mask);
    if (wall_ids.empty()) {
        throw std::runtime_error("Cannot compute channel: no wall atoms found");
    }
    LocalBox box = compute_local_box(gro, wall_ids);
    ch.present = true;
    ch.axis = axis_int_from_axis(default_axis);
    ch.dir = 0;
    if (ch.dir == ch.axis) {
        ch.dir = (ch.axis == 0) ? 1 : 0;
    }
    ch.pbc = 3 - ch.axis - ch.dir;
    ch.min_nm = box.min;
    ch.max_nm = box.max;
    apply_gap_on_axis(gro, wall_ids, ch.axis, ch.min_nm, ch.max_nm);
    ch.has_minmax = true;
    return ch;
}

SystemContext build_system_context(const std::string& gro_path,
                                   const std::string& config_path) {
    SystemContext ctx{};
    ctx.gro = read_gro_snapshot(gro_path);

    ProjectConfig cfg = load_project_config(config_path);
    ctx.config = cfg.sys;

    std::vector<Residue> residues = derive_residues(ctx.gro);
    ctx.residues.reserve(residues.size());
    for (const auto& res : residues) {
        ctx.residues.push_back(ResidueRange{res.atom_begin,
                                            res.atom_end,
                                            res.residue_name,
                                            res.residue_number});
    }

    std::vector<uint8_t> wall_mask = build_wall_atom_mask(ctx.gro, residues, ctx.config);
    ctx.sel.wall_top = atom_ids_from_mask(wall_mask);
    std::vector<uint8_t> sol_mask = invert_mask(wall_mask);
    ctx.sel.sol_top = atom_ids_from_mask(sol_mask);

    ctx.map.top_to_sol.assign(ctx.gro.atoms.size(), -1);
    ctx.map.sol_to_top.reserve(ctx.sel.sol_top.size());
    for (int32_t top = 0; top < static_cast<int32_t>(wall_mask.size()); ++top) {
        if (wall_mask[static_cast<size_t>(top)] != 0) {
            continue;
        }
        int32_t sol = static_cast<int32_t>(ctx.map.sol_to_top.size());
        ctx.map.top_to_sol[static_cast<size_t>(top)] = sol;
        ctx.map.sol_to_top.push_back(top);
    }

    ctx.sel.sol_sol.resize(ctx.map.sol_to_top.size());
    for (int32_t i = 0; i < static_cast<int32_t>(ctx.sel.sol_sol.size()); ++i) {
        ctx.sel.sol_sol[static_cast<size_t>(i)] = i;
    }

    ctx.sel.residues_by_type.reserve(ctx.residues.size());
    for (int32_t i = 0; i < static_cast<int32_t>(ctx.residues.size()); ++i) {
        ctx.sel.residues_by_type[ctx.residues[static_cast<size_t>(i)].residue_name]
            .push_back(i);
    }

    ctx.channel.present = cfg.channel.present;
    ctx.channel.axis = cfg.channel.axis;
    ctx.channel.dir = cfg.channel.dir;
    ctx.channel.pbc = cfg.channel.pbc;
    if (cfg.channel.has_minmax) {
        ctx.channel.has_minmax = true;
        ctx.channel.min_nm = cfg.channel.min_nm;
        ctx.channel.max_nm = cfg.channel.max_nm;
    }

    return ctx;
}

SystemContext load_system_context_from_json(const std::string& json_path) {
    ProjectConfig cfg = load_project_config(json_path);

    {
        std::ifstream infile(cfg.gro_path);
        if (!infile.is_open()) {
            throw std::runtime_error("GRO file not readable: " + cfg.gro_path);
        }
    }

    SystemContext ctx{};
    ctx.gro = read_gro_snapshot(cfg.gro_path);
    ctx.config = cfg.sys;

    std::vector<Residue> residues = derive_residues(ctx.gro);
    ctx.residues.reserve(residues.size());
    for (const auto& res : residues) {
        ctx.residues.push_back(ResidueRange{res.atom_begin,
                                            res.atom_end,
                                            res.residue_name,
                                            res.residue_number});
    }

    std::vector<uint8_t> wall_mask = build_wall_atom_mask(ctx.gro, residues, ctx.config);
    ctx.sel.wall_top = atom_ids_from_mask(wall_mask);
    std::vector<uint8_t> sol_mask = invert_mask(wall_mask);
    ctx.sel.sol_top = atom_ids_from_mask(sol_mask);

    ctx.map.top_to_sol.assign(ctx.gro.atoms.size(), -1);
    ctx.map.sol_to_top.reserve(ctx.sel.sol_top.size());
    for (int32_t top = 0; top < static_cast<int32_t>(wall_mask.size()); ++top) {
        if (wall_mask[static_cast<size_t>(top)] != 0) {
            continue;
        }
        int32_t sol = static_cast<int32_t>(ctx.map.sol_to_top.size());
        ctx.map.top_to_sol[static_cast<size_t>(top)] = sol;
        ctx.map.sol_to_top.push_back(top);
    }

    ctx.sel.sol_sol.resize(ctx.map.sol_to_top.size());
    for (int32_t i = 0; i < static_cast<int32_t>(ctx.sel.sol_sol.size()); ++i) {
        ctx.sel.sol_sol[static_cast<size_t>(i)] = i;
    }

    ctx.sel.residues_by_type.reserve(ctx.residues.size());
    for (int32_t i = 0; i < static_cast<int32_t>(ctx.residues.size()); ++i) {
        ctx.sel.residues_by_type[ctx.residues[static_cast<size_t>(i)].residue_name]
            .push_back(i);
    }

    if (!cfg.channel.present) {
        throw std::runtime_error("Config missing required channel fields");
    }
    ctx.channel.present = true;
    ctx.channel.axis = cfg.channel.axis;
    ctx.channel.dir = cfg.channel.dir;
    ctx.channel.pbc = cfg.channel.pbc;
    if (cfg.channel.has_minmax) {
        ctx.channel.min_nm = cfg.channel.min_nm;
        ctx.channel.max_nm = cfg.channel.max_nm;
        ctx.channel.has_minmax = true;
    }
    if (!ctx.channel.has_minmax && !ctx.sel.wall_top.empty()) {
        Axis axis = (cfg.channel.axis == 0) ? Axis::X :
                    (cfg.channel.axis == 1) ? Axis::Y : Axis::Z;
        ChannelConfig ch = compute_channel_from_wall(ctx.gro, residues, cfg.sys, axis);
        ctx.channel.min_nm = ch.min_nm;
        ctx.channel.max_nm = ch.max_nm;
        ctx.channel.has_minmax = ch.has_minmax;
    }

    std::unordered_set<std::string> unknown;
    if (!cfg.sys.wall_res.empty() && !cfg.sys.solution_res.empty()) {
        for (const auto& res : ctx.residues) {
            std::string key = normalize_resname(res.residue_name);
            if (cfg.sys.wall_res.find(key) == cfg.sys.wall_res.end() &&
                cfg.sys.solution_res.find(key) == cfg.sys.solution_res.end()) {
                unknown.insert(key);
            }
        }
    }

    if (cfg.write_update == 1) {
        if (!cfg.channel.has_minmax && !ctx.sel.wall_top.empty()) {
            Axis axis = (cfg.channel.axis == 0) ? Axis::X :
                        (cfg.channel.axis == 1) ? Axis::Y : Axis::Z;
            ChannelConfig ch = compute_channel_from_wall(ctx.gro, residues, cfg.sys, axis);
            cfg.channel.present = true;
            cfg.channel.min_nm = ch.min_nm;
            cfg.channel.max_nm = ch.max_nm;
            cfg.channel.has_minmax = ch.has_minmax;
            ctx.channel.min_nm = ch.min_nm;
            ctx.channel.max_nm = ch.max_nm;
            ctx.channel.has_minmax = ch.has_minmax;
        }

        if (cfg.sys.wall_res.empty() || cfg.sys.solution_res.empty() || !unknown.empty()) {
            std::unordered_set<std::string> wall_from_topo;
            wall_from_topo.reserve(ctx.residues.size());
            std::unordered_set<std::string> sol_from_topo;
            sol_from_topo.reserve(ctx.residues.size());
            std::unordered_set<std::string> all_from_topo;
            all_from_topo.reserve(ctx.residues.size());
            for (const auto& res : ctx.residues) {
                std::string key = normalize_resname(res.residue_name);
                all_from_topo.insert(key);
                if (!cfg.sys.solution_res.empty()) {
                    if (cfg.sys.solution_res.find(key) == cfg.sys.solution_res.end()) {
                        wall_from_topo.insert(key);
                    }
                } else {
                    if (cfg.sys.wall_res.find(key) != cfg.sys.wall_res.end()) {
                        wall_from_topo.insert(key);
                    } else {
                        sol_from_topo.insert(key);
                    }
                }
            }
            cfg.sys.wall_res.insert(wall_from_topo.begin(), wall_from_topo.end());
            for (const auto& name : unknown) {
                cfg.sys.wall_res.insert(name);
            }
            if (cfg.sys.solution_res.empty()) {
                for (const auto& name : all_from_topo) {
                    if (cfg.sys.wall_res.find(name) == cfg.sys.wall_res.end()) {
                        cfg.sys.solution_res.insert(name);
                    }
                }
            } else if (!sol_from_topo.empty()) {
                cfg.sys.solution_res.insert(sol_from_topo.begin(), sol_from_topo.end());
            }
            ctx.config = cfg.sys;
        }

        std::string out_path = json_path;
        const std::string suffix = ".json";
        if (out_path.size() >= suffix.size() &&
            out_path.compare(out_path.size() - suffix.size(), suffix.size(), suffix) == 0) {
            out_path = out_path.substr(0, out_path.size() - suffix.size()) + ".updated.json";
        } else {
            out_path += "_updated.json";
        }
        cfg.write_update = 0;
        write_project_config(out_path, cfg);
    }

    return ctx;
}

float project_axis(const Vec3f& v, Axis axis) {
    switch (axis) {
        case Axis::X: return v.x;
        case Axis::Y: return v.y;
        case Axis::Z: return v.z;
    }
    return v.x;
}

std::vector<uint8_t> channel_mask_by_resname(const GroSnapshot& gro,
                                             const std::string& residue_name) {
    std::vector<uint8_t> mask(gro.atoms.size(), 0);
    for (size_t i = 0; i < gro.atoms.size(); ++i) {
        if (gro.atoms[i].residue_name == residue_name) {
            mask[i] = 1;
        }
    }
    return mask;
}

std::vector<uint8_t> channel_mask_by_range(int32_t n_atoms,
                                           int32_t begin_inclusive,
                                           int32_t end_exclusive) {
    std::vector<uint8_t> mask(static_cast<size_t>(n_atoms), 0);
    int32_t b = std::max<int32_t>(0, begin_inclusive);
    int32_t e = std::min<int32_t>(n_atoms, end_exclusive);
    for (int32_t i = b; i < e; ++i) {
        mask[static_cast<size_t>(i)] = 1;
    }
    return mask;
}

std::vector<int32_t> atom_ids_from_mask(const std::vector<uint8_t>& mask) {
    std::vector<int32_t> ids;
    ids.reserve(mask.size());
    for (size_t i = 0; i < mask.size(); ++i) {
        if (mask[i] != 0) {
            ids.push_back(static_cast<int32_t>(i));
        }
    }
    return ids;
}

std::unordered_map<std::string, int32_t>
count_molecules_by_name(const std::vector<Molecule>& molecules) {
    std::unordered_map<std::string, int32_t> counts;
    for (const auto& mol : molecules) {
        ++counts[mol.name];
    }
    return counts;
}

bool is_atom_name(const GroAtom& atom, const std::string& name) {
    return atom.atom_name == name;
}

bool is_residue_name(const GroAtom& atom, const std::string& name) {
    return atom.residue_name == name;
}

}  // namespace simio
