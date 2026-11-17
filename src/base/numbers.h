// Numbers read from text as strtod reads them, with errors as results, and numbers written as text.

#ifndef ECTOPHYS_BASE_NUMBERS_H
#define ECTOPHYS_BASE_NUMBERS_H

#include "types.h"

#include <errno.h>
#include <stdio.h>
#include <stdlib.h>

// the number at the start of text, and in *used the characters it took; false if there is
// none, or if it is out of the range of f64 (overflow, or underflow to a denormal or zero)
static bool read_number(const char *text, f64 *value, u64 *used)
{
    errno = 0;
    char *end = 0;
    const f64 number = strtod(text, &end);
    if (end == text || errno == ERANGE)
    {
        return false;
    }
    *value = number;
    *used = (u64)(end - text);
    return true;
}

// A short text held by value (a number written for a message or the run information): valid
// while the value is, so that number_text(x).chars can be passed on at once.
struct ShortText
{
    char chars[32];
};

// 10 significant digits (%.10g): a result shown
static ShortText number_text(f64 value)
{
    ShortText text = {};
    snprintf(text.chars, sizeof(text.chars), "%.10g", value);
    return text;
}

// the shortest text that reads back as the same number (%.15g to %.17g): a value given back
static ShortText exact_number_text(f64 value)
{
    ShortText text = {};
    for (s32 digits = 15; digits <= 17; ++digits)
    {
        snprintf(text.chars, sizeof(text.chars), "%.*g", digits, value);
        if (strtod(text.chars, 0) == value)
        {
            break;
        }
    }
    return text;
}

// an integer, as printf's %lld writes it
static ShortText integer_text(s64 value)
{
    ShortText text = {};
    snprintf(text.chars, sizeof(text.chars), "%lld", (long long)value);
    return text;
}

// a count (u64 is unsigned long on Linux and unsigned long long elsewhere, so no printf
// conversion fits it everywhere: the cast is here, once)
static ShortText count_text(u64 value)
{
    ShortText text = {};
    snprintf(text.chars, sizeof(text.chars), "%llu", (unsigned long long)value);
    return text;
}

#endif
