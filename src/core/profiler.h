// A profiler of blocks of code, timed with the processor's counter where it has one: put
// TimeBlock("name") at the start of a block, or TimeFunction at the start of a function,
// and print_profile() at the end of the program reports, for each name, the time spent in
// it with and without the blocks inside it, and how often it ran.
//
// It is compiled only with ECTOPHYS_PROFILER=1 (./build.sh profiler, bin/ectophys_profile);
// otherwise every macro is empty and costs nothing. It needs the program to be one
// translation unit (src/ectophys.cpp): __COUNTER__ numbers the blocks of one translation
// unit. The R interface never enables it.

#ifndef ECTOPHYS_CORE_PROFILER_H
#define ECTOPHYS_CORE_PROFILER_H

#include "types.h"

#ifndef ECTOPHYS_PROFILER
#define ECTOPHYS_PROFILER 0
#endif

#if ECTOPHYS_PROFILER

#include <stdio.h>
#include <time.h>

#if defined(__x86_64__) || defined(_M_X64)
#if defined(_MSC_VER)
#include <intrin.h>
#else
#include <x86intrin.h>
#endif
#endif

// the monotonic clock of the system, in nanoseconds
static u64 read_clock_ns()
{
    timespec now = {};
    clock_gettime(CLOCK_MONOTONIC, &now);
    return (u64)now.tv_sec * 1000000000ull + (u64)now.tv_nsec;
}

// the time stamp counter on x86 (a few cycles to read); elsewhere (e.g. the ARM of a Mac)
// the monotonic clock
static u64 read_profile_timer()
{
#if defined(__x86_64__) || defined(_M_X64)
    return __rdtsc();
#else
    return read_clock_ns();
#endif
}

struct ProfileAnchor
{
    u64 elapsed_exclusive; // without the blocks inside it
    u64 elapsed_inclusive; // with them
    u64 hit_count;
    const char *label;
};
// slot 0 is the program outside any block
static ProfileAnchor profile_anchors[64];
static u32 profile_parent;
static u64 profile_start = read_profile_timer();

struct ProfileBlock
{
    ProfileBlock(const char *label_, u32 anchor_index_)
    {
        parent_index = profile_parent;
        anchor_index = anchor_index_;
        label = label_;
        old_elapsed_inclusive = profile_anchors[anchor_index].elapsed_inclusive;
        profile_parent = anchor_index;
        start = read_profile_timer();
    }

    ~ProfileBlock()
    {
        const u64 elapsed = read_profile_timer() - start;
        profile_parent = parent_index;
        ProfileAnchor *parent = profile_anchors + parent_index;
        ProfileAnchor *anchor = profile_anchors + anchor_index;
        parent->elapsed_exclusive -= elapsed;
        anchor->elapsed_exclusive += elapsed;
        // a block inside itself (recursion) counts once, at its outermost entry
        anchor->elapsed_inclusive = old_elapsed_inclusive + elapsed;
        ++anchor->hit_count;
        anchor->label = label;
    }

    const char *label;
    u64 old_elapsed_inclusive;
    u64 start;
    u32 parent_index;
    u32 anchor_index;
};

// ticks of read_profile_timer() per second, measured against the monotonic clock over 100 ms
static f64 profile_timer_frequency()
{
#if defined(__x86_64__) || defined(_M_X64)
    const u64 clock_start = read_clock_ns();
    const u64 timer_start = read_profile_timer();
    u64 elapsed_ns = 0;
    while (elapsed_ns < 100000000)
        elapsed_ns = read_clock_ns() - clock_start;
    return (f64)(read_profile_timer() - timer_start) / (1.0e-9 * (f64)elapsed_ns);
#else
    return 1.0e9;
#endif
}

inline void print_profile()
{
    const u64 total = read_profile_timer() - profile_start;
    const f64 frequency = profile_timer_frequency();
    fprintf(stderr, "\nprofile: %.1f ms in total\n", 1000.0 * (f64)total / frequency);
    for (const ProfileAnchor &anchor : profile_anchors)
    {
        if (!anchor.elapsed_inclusive)
            continue;
        fprintf(stderr, "  %-28s %10llu hits %9.2f ms %6.2f%%", anchor.label, (unsigned long long)anchor.hit_count,
                1000.0 * (f64)anchor.elapsed_exclusive / frequency, 100.0 * (f64)anchor.elapsed_exclusive / (f64)total);
        if (anchor.elapsed_inclusive != anchor.elapsed_exclusive)
            fprintf(stderr, "  (%6.2f%% with the blocks inside)", 100.0 * (f64)anchor.elapsed_inclusive / (f64)total);
        fprintf(stderr, "\n");
    }
}

#define ECTOPHYS_NAME_CONCAT2(A, B) A##B
#define ECTOPHYS_NAME_CONCAT(A, B) ECTOPHYS_NAME_CONCAT2(A, B)
#define TimeBlock(name) ::ProfileBlock ECTOPHYS_NAME_CONCAT(profile_block_, __LINE__)(name, __COUNTER__ + 1)
#define TimeFunction TimeBlock(__func__)
// at the end of the translation unit: every block has a slot
#define ProfilerEndOfCompilationUnit                                                                                   \
    static_assert(__COUNTER__ < sizeof(::profile_anchors) / sizeof(::profile_anchors[0]),                              \
                  "more profiled blocks than slots in profile_anchors")

#else

#define TimeBlock(...)
#define TimeFunction
#define ProfilerEndOfCompilationUnit static_assert(true, "")
inline void print_profile()
{
}

#endif

#endif
