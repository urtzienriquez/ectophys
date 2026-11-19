// Short names for the sized types, and the small functions every module uses.

#ifndef ECTOPHYS_BASE_TYPES_H
#define ECTOPHYS_BASE_TYPES_H

typedef uint8_t u8;
typedef uint32_t u32;
typedef uint64_t u64;

typedef int32_t s32;
typedef int64_t s64;

typedef double f64;

// only for arrays whose size is known where it is used
#define array_count(array) (sizeof(array) / sizeof((array)[0]))

// with a NaN the result is the first value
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

// first of count sorted values not below value (count when none), by bisection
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

// heap sort: n log n in every case (a run's times are two sorted lists one after the other)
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

// Read-only views of fixed count over memory held elsewhere (arena or static); what a parameter of
// several values holds. Keywords are enum values of one family (parameters/allowed.h).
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
