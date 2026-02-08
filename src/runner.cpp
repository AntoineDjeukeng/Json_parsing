#include "simio/runner.hpp"

#include "simio/traj_window.hpp"

#include <algorithm>
#include <atomic>
#include <condition_variable>
#include <cstddef>
#include <cstdlib>
#include <mutex>
#include <stdexcept>
#include <thread>
#include <vector>

namespace simio {
namespace {

class Barrier {
public:
    explicit Barrier(int parties) : parties_(parties), count_(parties), gen_(0) {
        if (parties_ <= 0) {
            throw std::invalid_argument("Barrier parties must be > 0");
        }
    }

    void wait() {
        std::unique_lock<std::mutex> lock(m_);
        int g = gen_;
        if (--count_ == 0) {
            gen_++;
            count_ = parties_;
            cv_.notify_all();
        } else {
            cv_.wait(lock, [&] { return g != gen_; });
        }
    }

private:
    int parties_;
    int count_;
    int gen_;
    std::mutex m_;
    std::condition_variable cv_;
};

static int threads_from_env(int fallback) {
    const char* env = std::getenv("SIMIO_THREADS");
    if (!env) {
        return fallback;
    }
    try {
        int v = std::stoi(env);
        return (v > 0) ? v : fallback;
    } catch (...) {
        return fallback;
    }
}

struct Shared {
    TrajWindow window;
    std::atomic<uint64_t> cur_id{0};
    std::atomic<bool> stop{false};
    int nthreads;
    Barrier start;
    Barrier done;

    Shared(const std::string& path, size_t cap, int n)
        : window(path.c_str(), cap), nthreads(n), start(n), done(n) {}
};

}  // namespace

Runner::Runner(const std::string& traj_path, size_t window_cap, int nthreads)
    : traj_path_(traj_path),
      window_cap_(window_cap),
      nthreads_(nthreads) {}

void Runner::run(int nframes, PropertyPipeline& pipeline, PropertyRunContext ctx) {
    run(nframes, pipeline, ctx, 0, 0);
}

void Runner::run(int nframes, PropertyPipeline& pipeline, PropertyRunContext ctx,
                 int begin_frame, int end_frame) {
    int nthreads = (nthreads_ > 0) ? nthreads_ : 4;
    nthreads = threads_from_env(nthreads);
    if (nthreads < 2) {
        nthreads = 2;
    }
    int nworkers = nthreads - 1;
    ctx.nthreads = nworkers;

    int effective_nframes = nframes;
    if (end_frame > 0) {
        int span = end_frame - begin_frame;
        effective_nframes = (span > 0) ? span : 0;
    }

    Shared S(traj_path_, window_cap_, nthreads);
    bool has_first = !S.window.window().empty();
    bool inited = false;

    auto producer = [&]() {
        int frames_read = 0;
        int frame_index = 0;
        while (effective_nframes <= 0 || frames_read < effective_nframes) {
            if (!has_first) {
                if (!S.window.read_next()) {
                    break;
                }
            }
            has_first = false;

            TrajFrame& fr = S.window.window().newest();
            fr.id = S.window.window().newest_id();

            if (frame_index < begin_frame) {
                ++frame_index;
                continue;
            }

            if (!inited) {
                if (ctx.nsol == 0) {
                    ctx.nsol = fr.natoms;
                }
                pipeline.init_all(ctx);
                inited = true;
            }

            pipeline.begin_frame_all(S.window.window(), fr.id);

            S.cur_id.store(fr.id, std::memory_order_release);
            S.start.wait();
            S.done.wait();

            pipeline.reduce_all(S.window.window(), fr.id);
            ++frames_read;
            ++frame_index;
        }
        S.stop.store(true, std::memory_order_release);
        S.start.wait();
    };

    auto worker = [&](int tid) {
        int worker_id = tid - 1;
        for (;;) {
            S.start.wait();
            if (S.stop.load(std::memory_order_acquire)) {
                break;
            }
            uint64_t id = S.cur_id.load(std::memory_order_acquire);
            const TrajFrame& fr = S.window.window().by_id(id);

            const size_t n = fr.natoms;
            const size_t chunk = (n + static_cast<size_t>(nworkers) - 1) /
                                 static_cast<size_t>(nworkers);
            const size_t i0 = static_cast<size_t>(worker_id) * chunk;
            const size_t i1 = std::min(n, i0 + chunk);
            SolRange range{i0, i1};
            pipeline.map_all(worker_id, S.window.window(), id, range);

            S.done.wait();
        }
    };

    std::vector<std::thread> threads;
    threads.reserve(static_cast<size_t>(nthreads));
    threads.emplace_back(producer);
    for (int t = 1; t < nthreads; ++t) {
        threads.emplace_back(worker, t);
    }
    for (auto& t : threads) {
        t.join();
    }

    pipeline.finalize_all();
}

}  // namespace simio
