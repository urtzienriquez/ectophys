// Work shared between threads: each worker takes every step-th item from its first; worker 0 is the
// calling thread, which also does the items of a thread that cannot be started.

#ifndef ECTOPHYS_BASE_THREADS_H
#define ECTOPHYS_BASE_THREADS_H

const u64 max_worker_count = 64;

// returns true when the item failed
typedef bool ItemFunction(void *data, u64 item);
struct ItemRun
{
    ItemFunction *work;
    void *data;
    u64 count;
    u64 failed_count[max_worker_count]; // per worker
};

// does items first, first + step, ...
static void run_item_share(ItemRun *run, u64 first, u64 step)
{
    for (u64 item = first; item < run->count; item += step)
    {
        run->failed_count[first] += run->work(run->data, item) ? 1 : 0;
    }
}

// runs items 0 to count - 1 on at most `threads` threads; returns how many failed
static u64 run_items(ItemFunction *work, void *data, u64 count, u64 threads)
{
    ItemRun run = {work, data, count, {}};
    // 1 worker when profiling: the profiler's counts are not per thread
    const u64 workers = ECTOPHYS_PROFILER ? 1 : maximum(minimum(threads, minimum(count, max_worker_count)), (u64)1);
    std::thread pool[max_worker_count];
    bool started[max_worker_count] = {};
    for (u64 worker = 1; worker < workers; ++worker)
    {
        try
        {
            pool[worker] = std::thread(run_item_share, &run, worker, workers);
            started[worker] = true;
        }
        catch (...) // std::system_error
        {
            // its items are done below on this thread
        }
    }
    run_item_share(&run, 0, workers);
    for (u64 worker = 1; worker < workers; ++worker)
    {
        if (started[worker])
        {
            pool[worker].join();
        }
        else
        {
            run_item_share(&run, worker, workers);
        }
    }
    u64 failed = 0;
    for (u64 worker = 0; worker < workers; ++worker)
    {
        failed += run.failed_count[worker];
    }
    return failed;
}

#endif
