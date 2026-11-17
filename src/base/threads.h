// Work shared between threads (the command line's batch, the library's ectophys_run_calls): a
// task done by workers, each taking every step-th item from its first; worker 0 is the calling
// thread. A thread that cannot be started (a limit of the system) has its items done on the
// calling thread, so the work is always done. run_items: items each done once by a function that
// says whether it failed, the failures counted.

#ifndef ECTOPHYS_BASE_THREADS_H
#define ECTOPHYS_BASE_THREADS_H

#include "types.h"

#include <thread>

#include "profiler.h"

const u64 max_worker_count = 64;

// the items first, first + step, ... of the work's data
typedef void WorkerFunction(void *data, u64 first, u64 step);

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

// Items 0 to count - 1, each done by work (true: it failed), shared among at most `threads`
// threads; returns how many failed.
typedef bool ItemFunction(void *data, u64 item);
struct ItemRun
{
    ItemFunction *work;
    void *data;
    u64 count;
    u64 failed_count[max_worker_count]; // per worker
};

static void run_item_share(void *data, u64 first, u64 step)
{
    ItemRun *run = (ItemRun *)data;
    for (u64 item = first; item < run->count; item += step)
    {
        run->failed_count[first] += run->work(run->data, item) ? 1 : 0;
    }
}

static u64 run_items(ItemFunction *work, void *data, u64 count, u64 threads)
{
    ItemRun run = {work, data, count, {}};
    // 1 to max_worker_count workers (1 in bin/ectophys_profile, whose counts are not per thread)
    const u64 workers = ECTOPHYS_PROFILER ? 1 : maximum(minimum(threads, minimum(count, max_worker_count)), (u64)1);
    run_workers(run_item_share, &run, workers);
    u64 failed = 0;
    for (u64 worker = 0; worker < workers; ++worker)
    {
        failed += run.failed_count[worker];
    }
    return failed;
}

#endif
