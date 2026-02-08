#include "simio/traj_window.hpp"

#include <stdexcept>

namespace simio {

TrajWindow::TrajWindow(const char* path, size_t capacity)
    : window_(capacity) {
    int rc = t_traj_open_auto(&traj_, path, static_cast<int>(capacity));
    if (rc != exdrOK) {
        throw std::runtime_error("Failed to open trajectory");
    }
    if (xtc_read_next(&traj_) == exdrOK) {
        const XtcFrame* fr = xtc_tail(&traj_);
        natoms_ = fr ? fr->natoms : 0;
        if (fr) {
            TrajFrame& dst = window_.emplace();
            dst.step = static_cast<int64_t>(fr->step);
            dst.time = static_cast<double>(fr->time);
            dst.prec = fr->prec;
            dst.has_v = (fr->v != nullptr);
            for (int r = 0; r < 3; ++r) {
                for (int c = 0; c < 3; ++c) {
                    dst.box[r][c] = fr->box[r][c];
                }
            }
            dst.init_atoms(static_cast<size_t>(fr->natoms));
            for (int i = 0; i < fr->natoms; ++i) {
                size_t base = static_cast<size_t>(i) * 3;
                dst.x[base + 0] = fr->x[i][0];
                dst.x[base + 1] = fr->x[i][1];
                dst.x[base + 2] = fr->x[i][2];
                if (dst.has_v) {
                    dst.v[base + 0] = fr->v[i][0];
                    dst.v[base + 1] = fr->v[i][1];
                    dst.v[base + 2] = fr->v[i][2];
                }
            }
        }
    } else {
        natoms_ = traj_.natoms;
    }
}

TrajWindow::~TrajWindow() {
    xtc_close(&traj_);
}

void TrajWindow::ensure_buffers(TrajFrame& f) {
    f.init_atoms(f.natoms);
}

bool TrajWindow::read_next() {
    int rc = xtc_read_next(&traj_);
    if (rc != exdrOK) {
        return false;
    }
    const XtcFrame* fr = xtc_tail(&traj_);
    if (!fr) {
        return false;
    }
    if (natoms_ == 0) {
        natoms_ = fr->natoms;
    }
    TrajFrame& dst = window_.emplace();
    dst.step = static_cast<int64_t>(fr->step);
    dst.time = static_cast<double>(fr->time);
    dst.prec = fr->prec;
    dst.has_v = (fr->v != nullptr);
    for (int r = 0; r < 3; ++r) {
        for (int c = 0; c < 3; ++c) {
            dst.box[r][c] = fr->box[r][c];
        }
    }
    dst.init_atoms(static_cast<size_t>(fr->natoms));
    for (int i = 0; i < fr->natoms; ++i) {
        size_t base = static_cast<size_t>(i) * 3;
        dst.x[base + 0] = fr->x[i][0];
        dst.x[base + 1] = fr->x[i][1];
        dst.x[base + 2] = fr->x[i][2];
        if (dst.has_v) {
            dst.v[base + 0] = fr->v[i][0];
            dst.v[base + 1] = fr->v[i][1];
            dst.v[base + 2] = fr->v[i][2];
        }
    }
    return true;
}

}  // namespace simio
