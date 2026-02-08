#pragma once

#include "simio/frame_window.hpp"

#include <cstddef>
#include <vector>

extern "C" {
#include "xtc.h"
}

namespace simio {

struct TrajFrame {
    uint64_t id = 0;
    int64_t step = 0;
    double time = 0.0;
    size_t natoms = 0;
    float box[3][3] = {{0}};
    std::vector<float> x;  // length = natoms * 3
    std::vector<float> v;  // length = natoms * 3 (optional)
    float prec = 0.0f;
    bool has_v = false;

    void init_atoms(size_t n) {
        natoms = n;
        size_t n3 = n * 3;
        if (x.capacity() < n3) {
            x.resize(n3);
        } else if (x.size() != n3) {
            x.resize(n3);
        }
        if (has_v) {
            if (v.capacity() < n3) {
                v.resize(n3);
            } else if (v.size() != n3) {
                v.resize(n3);
            }
        } else {
            v.clear();
        }
    }
};

class TrajWindow {
public:
    TrajWindow(const char* path, size_t capacity);
    ~TrajWindow();

    TrajWindow(const TrajWindow&) = delete;
    TrajWindow& operator=(const TrajWindow&) = delete;

    bool read_next();

    FrameWindow<TrajFrame>& window() { return window_; }
    const FrameWindow<TrajFrame>& window() const { return window_; }

    int natoms() const { return natoms_; }
    t_traj_kind kind() const { return traj_.kind; }
    const XtcTraj* traj() const { return &traj_; }

private:
    void ensure_buffers(TrajFrame& f);

    FrameWindow<TrajFrame> window_;
    XtcTraj traj_;
    int natoms_ = 0;
};

}  // namespace simio
