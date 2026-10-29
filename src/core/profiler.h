// A profiler of blocks of code (after Casey Muratori's, Computer Enhance, listing 96): put
// TimeBlock("name") at the start of a block, or TimeFunction at the start of a function,
// and print_profile() at the end of the program reports, for each name, the time spent in
// it with and without the blocks inside it, and how often it ran.
//
// It is compiled only with ECTOPHYS_PROFILER=1 (make PROFILER=1, bin/ectophys_profile);
// otherwise every macro is empty and costs nothing. It needs the program to be one
// translation unit (src/ectophys.cpp): __COUNTER__ numbers the blocks of one translation
// unit. The R interface never enables it.

#ifndef ECTOPHYS_CORE_PROFILER_H
#define ECTOPHYS_CORE_PROFILER_H

#ifndef ECTOPHYS_PROFILER
#define ECTOPHYS_PROFILER 0
#endif

#if ECTOPHYS_PROFILER

#include <chrono>
#include <cstdint>
#include <cstdio>

#if defined(__x86_64__) || defined(_M_X64)
#if defined(_MSC_VER)
#include <intrin.h>
#else
#include <x86intrin.h>
#endif
#endif

namespace ectophys
{

// the time stamp counter on x86 (a few cycles to read); elsewhere (e.g. the ARM of a Mac)
// the steady clock in nanoseconds
inline uint64_t read_profile_timer()
{
#if defined(__x86_64__) || defined(_M_X64)
    return __rdtsc();
#else
    return (uint64_t)std::chrono::duration_cast<std::chrono::nanoseconds>(
               std::chrono::steady_clock::now().time_since_epoch())
        .count();
#endif
}

struct ProfileAnchor
{
    uint64_t elapsed_exclusive; // without the blocks inside it
    uint64_t elapsed_inclusive; // with them
    uint64_t hit_count;
    const char *label;
};
// slot 0 is the program outside any block
static ProfileAnchor profile_anchors[64];
static uint32_t profile_parent;
static uint64_t profile_start = read_profile_timer();

struct ProfileBlock
{
    ProfileBlock(const char *label_, uint32_t anchor_index_)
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
        const uint64_t elapsed = read_profile_timer() - start;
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
    uint64_t old_elapsed_inclusive;
    uint64_t start;
    uint32_t parent_index;
    uint32_t anchor_index;
};

// ticks of read_profile_timer() per second, measured against the steady clock over 100 ms
inline double profile_timer_frequency()
{
#if defined(__x86_64__) || defined(_M_X64)
    const auto clock_start = std::chrono::steady_clock::now();
    const uint64_t timer_start = read_profile_timer();
    double seconds = 0.0;
    while (seconds < 0.1)
        seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - clock_start).count();
    return (double)(read_profile_timer() - timer_start) / seconds;
#else
    return 1.0e9;
#endif
}

inline void print_profile()
{
    const uint64_t total = read_profile_timer() - profile_start;
    const double frequency = profile_timer_frequency();
    std::fprintf(stderr, "\nprofile: %.1f ms in total\n", 1000.0 * (double)total / frequency);
    for (const ProfileAnchor &anchor : profile_anchors)
    {
        if (!anchor.elapsed_inclusive)
            continue;
        std::fprintf(stderr, "  %-28s %10llu hits %9.2f ms %6.2f%%", anchor.label, (unsigned long long)anchor.hit_count,
                     1000.0 * (double)anchor.elapsed_exclusive / frequency,
                     100.0 * (double)anchor.elapsed_exclusive / (double)total);
        if (anchor.elapsed_inclusive != anchor.elapsed_exclusive)
            std::fprintf(stderr, "  (%6.2f%% with the blocks inside)",
                         100.0 * (double)anchor.elapsed_inclusive / (double)total);
        std::fprintf(stderr, "\n");
    }
}

} // namespace ectophys

#define ECTOPHYS_NAME_CONCAT2(A, B) A##B
#define ECTOPHYS_NAME_CONCAT(A, B) ECTOPHYS_NAME_CONCAT2(A, B)
#define TimeBlock(name) ::ectophys::ProfileBlock ECTOPHYS_NAME_CONCAT(profile_block_, __LINE__)(name, __COUNTER__ + 1)
#define TimeFunction TimeBlock(__func__)
// at the end of the translation unit: every block has a slot
#define ProfilerEndOfCompilationUnit                                                                                   \
    static_assert(__COUNTER__ < sizeof(::ectophys::profile_anchors) / sizeof(::ectophys::profile_anchors[0]),          \
                  "more profiled blocks than slots in profile_anchors")

#else

#define TimeBlock(...)
#define TimeFunction
#define ProfilerEndOfCompilationUnit static_assert(true, "")
namespace ectophys
{
inline void print_profile()
{
}
} // namespace ectophys

#endif

#endif
