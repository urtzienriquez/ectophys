// The sized types, with short names: the size of a value is part of what it means and of
// what it costs. Built on <stdint.h>, so that s8 is signed on every platform (a plain char
// is unsigned on ARM Linux). Then the few small functions on values and arrays of them that
// every module uses (in place of <algorithm>).

#ifndef ECTOPHYS_CORE_TYPES_H
#define ECTOPHYS_CORE_TYPES_H

#include <stdint.h>

typedef uint8_t u8;
typedef uint16_t u16;
typedef uint32_t u32;
typedef uint64_t u64;

typedef int8_t s8;
typedef int16_t s16;
typedef int32_t s32;
typedef int64_t s64;

typedef float f32;
typedef double f64;

// The smaller and the larger of two values, compared as std::min and std::max compare them
// (b < a, a < b), so that with a NaN the result is the same: the first value.
inline f64 minimum(f64 a, f64 b)
{
    return b < a ? b : a;
}
inline f64 maximum(f64 a, f64 b)
{
    return a < b ? b : a;
}
inline s32 minimum(s32 a, s32 b)
{
    return b < a ? b : a;
}
inline s32 maximum(s32 a, s32 b)
{
    return a < b ? b : a;
}
inline u64 minimum(u64 a, u64 b)
{
    return b < a ? b : a;
}
inline u64 maximum(u64 a, u64 b)
{
    return a < b ? b : a;
}

inline void swap(f64 *a, f64 *b)
{
    const f64 value = *a;
    *a = *b;
    *b = value;
}

// the index of the first of count sorted values that is not below x (count when none), by
// bisection: as std::lower_bound
inline u64 first_not_below(const f64 *values, u64 count, f64 x)
{
    u64 first = 0;
    while (count > 0)
    {
        const u64 half = count / 2;
        if (values[first + half] < x)
        {
            first += half + 1;
            count -= half + 1;
        }
        else
        {
            count = half;
        }
    }
    return first;
}

// sorts count values in increasing order, in place, by a heap sort (n log n in every case: the
// times of a run, the outputs and the breakpoints, are two sorted lists put one after the other)
inline void sift_down(f64 *values, u64 root, u64 count)
{
    for (;;)
    {
        u64 child = 2 * root + 1;
        if (child >= count)
            return;
        if (child + 1 < count && values[child] < values[child + 1])
            ++child;
        if (!(values[root] < values[child]))
            return;
        swap(&values[root], &values[child]);
        root = child;
    }
}
inline void sort_increasing(f64 *values, u64 count)
{
    for (u64 root = count / 2; root-- > 0;)
        sift_down(values, root, count);
    for (u64 end = count; end-- > 1;)
    {
        swap(&values[0], &values[end]);
        sift_down(values, 0, end);
    }
}

// Truth values are bool, of one byte: as 32-bit values (b32) a year ran 0.6% slower (measured),
// since the structs that hold them, read and copied at every evaluation, grow.

#endif
