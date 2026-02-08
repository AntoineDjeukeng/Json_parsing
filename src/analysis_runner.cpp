#include "simio/analysis_runner.hpp"

#include <algorithm>
#include <atomic>
#include <condition_variable>
#include <cstddef>
#include <cstdlib>
#include <mutex>
#include <stdexcept>
#include <thread>

namespace simio {
namespace {


class Barrier 
{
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

struct Shared 
{
    TrajWindow window;
    std::atomic<uint64_t> cur_id{0};
    std::atomic<bool> stop{false};
    int nthreads;
    Barrier start;
    Barrier done;

    Shared(const std::string& path, size_t cap, int n)
        : window(path.c_str(), cap), nthreads(n), start(n), done(n) {}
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

}  // namespace

AnalysisRunner::AnalysisRunner(const std::string& traj_path, size_t window_cap, int nthreads)
    : traj_path_(traj_path),
      window_cap_(window_cap),
      nthreads_(nthreads) {}

void AnalysisRunner::add_module(std::unique_ptr<AnalysisModule> module) {
    if (!module) {
        throw std::invalid_argument("add_module: null module");
    }
    modules_.push_back(std::move(module));
}

void AnalysisRunner::run(int nframes) {
    int nthreads = (nthreads_ > 0) ? nthreads_ : 4;
    nthreads = threads_from_env(nthreads);
    if (nthreads < 2) {
        nthreads = 2;
    }

    Shared S(traj_path_, window_cap_, nthreads);

    bool has_first = !S.window.window().empty();
    ModuleContext mctx;
    mctx.natoms = static_cast<size_t>(S.window.natoms());
    mctx.nthreads = nthreads - 1;
    if (mctx.nthreads <= 0) {
        mctx.nthreads = 1;
    }
    for (auto& m : modules_) {
        m->init(mctx);
    }


    auto producer = [&]() {
        int frames_read = 0;
        while (nframes <= 0 || frames_read < nframes) {
            if (!has_first) {
                if (!S.window.read_next()) {
                    break;
                }
            }
            has_first = false;

            TrajFrame& fr = S.window.window().newest();
            fr.id = S.window.window().newest_id();


            S.cur_id.store(fr.id, std::memory_order_release);
            S.start.wait();
            S.done.wait();
            for (auto& m : modules_) {
                m->reduce(fr);
            }
            ++frames_read;
        }
        S.stop.store(true, std::memory_order_release);
        S.start.wait();
    };

    auto worker = [&](int tid) {
        int nworkers = nthreads - 1;
        int worker_id = tid - 1;
        for (;;) {
            S.start.wait();
            if (S.stop.load(std::memory_order_acquire)) {
                break;
            }
            uint64_t id = S.cur_id.load(std::memory_order_acquire);
            const TrajFrame& fr = S.window.window().by_id(id);
            if (fr.id != id) {
                throw std::runtime_error("frame id mismatch");
            }

            const size_t n = fr.natoms;
            const size_t chunk = (n + static_cast<size_t>(nworkers) - 1) /
                                 static_cast<size_t>(nworkers);
            const size_t i0 = static_cast<size_t>(worker_id) * chunk;
            const size_t i1 = std::min(n, i0 + chunk);
            AtomRange range{i0, i1};
            for (auto& m : modules_) {
                m->map(worker_id, fr, range);
            }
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

    for (auto& m : modules_) {
        m->finalize();
    }
}

}  // namespace simio
