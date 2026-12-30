#ifndef ERF_NOAHMP_HOSTTHREADS_H_
#define ERF_NOAHMP_HOSTTHREADS_H_

#include <chrono>
#include <condition_variable>
#include <memory>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

/**
 * Host threads that run Noah-MP's blocks (erf.noahmp_host_threads), and what a fatal error inside
 * one of them does.
 *
 * Noah-MP reports a fatal error by calling a handler that must not return, from inside its Fortran.
 * On a helper thread that handler may not call amrex::Abort: MPI is not initialized for calls from
 * several threads, and with amrex.throw_exception = 1 the exception would leave the thread.  It
 * cannot unwind the Fortran either.  So it records the message and parks the thread for good, the
 * other helpers finish the block they are on, and the calling thread, which runs no block itself,
 * aborts.
 */
namespace erf_noahmp {

struct HostThreadRun
{
    std::mutex              mtx;
    std::condition_variable cv;
    int                     next   = 0;     // next block to hand out
    int                     active = 0;     // helpers neither finished nor parked
    bool                    failed = false;
    std::string             msg;            // of the first failure; may be empty
};

/// The run this thread is a helper of; null on every other thread
inline thread_local HostThreadRun* t_host_thread_run = nullptr;

/**
 * For the fatal-error handler: on a helper thread, record the error and never return.
 * On any other thread, return at once.
 *
 * @param[in] msg the error message; may be null
 */
inline void
park_failed_helper (const char* msg)
{
    HostThreadRun* run = t_host_thread_run;
    if (!run) { return; }
    {
        std::lock_guard<std::mutex> lock(run->mtx);
        if (!run->failed) {
            run->failed = true;
            run->msg = (msg) ? msg : "";
        }
        --run->active;
        // Notify under the lock: once it is released the caller may be gone
        run->cv.notify_all();
    }
    for (;;) { std::this_thread::sleep_for(std::chrono::hours(1)); }
}

/**
 * Run f(0) ... f(n-1), each once, on up to nthreads helper threads, or on this one if nthreads or n
 * is 1.  Host work only: f must not use the GPU, MPI or AMReX's memory arenas.
 *
 * @param[in]  n        number of calls
 * @param[in]  nthreads threads to run them on
 * @param[in]  f        the work
 * @param[out] msg      message of the first fatal error, may be empty
 * @return false if a helper met a fatal error; the caller must then abort
 */
template <typename F>
bool
run_on_host_threads (const int n, const int nthreads, const F& f, std::string& msg)
{
    if (n <= 1 || nthreads <= 1) {
        for (int m = 0; m < n; ++m) { f(m); }
        return true;
    }

    // Shared with the helpers, since a parked one outlives this call
    auto run = std::make_shared<HostThreadRun>();
    run->active = nthreads;

    std::vector<std::thread> helpers;
    for (int t = 0; t < nthreads; ++t) {
        helpers.emplace_back([run, n, &f] () {
            t_host_thread_run = run.get();
            std::unique_lock<std::mutex> lock(run->mtx);
            while (!run->failed && run->next < n) {
                const int m = run->next++;
                lock.unlock();
                f(m);
                lock.lock();
            }
            --run->active;
            run->cv.notify_all();
        });
    }

    bool ok;
    {
        std::unique_lock<std::mutex> lock(run->mtx);
        run->cv.wait(lock, [&run] () { return run->active == 0; });
        ok  = !run->failed;
        msg = run->msg;
    }
    for (auto& h : helpers) {
        if (ok) { h.join(); } else { h.detach(); }
    }
    return ok;
}

} // namespace erf_noahmp
#endif
