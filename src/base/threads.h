// Work shared between threads (the command line's batch, the library's ectophys_run_calls): a
// task done by workers, each taking every step-th item from its first; worker 0 is the calling
// thread. A thread that cannot be started (a limit of the system) has its items done on the
// calling thread, so the work is always done.

#ifndef ECTOPHYS_BASE_THREADS_H
#define ECTOPHYS_BASE_THREADS_H

#include "types.h"

#include <thread>

#include "profiler.h"

const u64 max_worker_count = 64;

// the items first, first + step, ... of the work's data
typedef void WorkerFunction(void *data, u64 first, u64 step);

// the workers for item_count items on at most `threads` threads: 1 to max_worker_count (1 in
// bin/ectophys_profile, whose counts are not per thread)
static u64 worker_count(u64 threads, u64 item_count)
{
    if (ECTOPHYS_PROFILER)
    {
        return 1;
    }
    return maximum(minimum(threads, minimum(item_count, max_worker_count)), (u64)1);
}

static void run_workers(WorkerFunction *work, void *data, u64 workers)
{
    std::thread pool[max_worker_count];
    bool started[max_worker_count] = {};
    for (u64 worker = 1; worker < workers; ++worker)
    {
        try
        {
            pool[worker] = std::thread(work, data, worker, workers);
            started[worker] = true;
        }
        catch (...) // std::system_error
        {
            // its items are done below, on this thread
        }
    }
    work(data, 0, workers);
    for (u64 worker = 1; worker < workers; ++worker)
    {
        if (started[worker])
        {
            pool[worker].join();
        }
        else
        {
            work(data, worker, workers);
        }
    }
}

#endif
