// The sized types, with short names, built on <stdint.h> (the same sizes everywhere). Then the few
// small functions every module uses.

#ifndef ECTOPHYS_BASE_TYPES_H
#define ECTOPHYS_BASE_TYPES_H

#include <stdint.h>

typedef uint8_t u8;
typedef uint32_t u32;
typedef uint64_t u64;

typedef int32_t s32;
typedef int64_t s64;

typedef double f64;

// the number of elements of an array whose size is known where it is used
#define array_count(array) (sizeof(array) / sizeof((array)[0]))

// b < a and a < b, so that with a NaN the result is the first value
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

// the index of the first of count sorted values not below value (count when none), by bisection
inline u64 first_not_below(const f64 *values, u64 count, f64 value)
{
    u64 first = 0;
    while (count > 0)
    {
        const u64 half = count / 2;
        if (values[first + half] < value)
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

// heap sort: n log n in every case (the times of a run are two sorted lists one after the other)
inline void sift_down(f64 *values, u64 root, u64 count)
{
    for (;;)
    {
        u64 child = 2 * root + 1;
        if (child >= count)
        {
            return;
        }
        if (child + 1 < count && values[child] < values[child + 1])
        {
            ++child;
        }
        if (!(values[root] < values[child]))
        {
            return;
        }
        swap(&values[root], &values[child]);
        root = child;
    }
}
inline void sort_increasing(f64 *values, u64 count)
{
    for (u64 root = count / 2; root-- > 0;)
    {
        sift_down(values, root, count);
    }
    for (u64 end = count; end-- > 1;)
    {
        swap(&values[0], &values[end]);
        sift_down(values, 0, end);
    }
}

// An array of numbers, one of texts and one of keywords (the enum values of one family,
// parameters/keywords.h), held elsewhere (in an arena, or in static memory), of a fixed count, read
// only (a list grows: F64List): what a parameter of several values holds.
struct F64Array
{
    const f64 *numbers;
    u64 count;
};
struct TextArray
{
    const char **texts;
    u64 count;
};
struct KeywordArray
{
    const u32 *keywords;
    u64 count;
};

#endif
