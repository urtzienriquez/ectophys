// Numbers read from text as strtod reads them, with errors as results, and numbers written as text.

#ifndef ECTOPHYS_BASE_NUMBERS_H
#define ECTOPHYS_BASE_NUMBERS_H

#include "types.h"

#include <errno.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "text.h"

// A decimal number that fills the text (whitespace around it allowed), as strtod reads it: no
// hexadecimal, no NaN, inf only when infinite_allowed, and none out of the range of f64 (overflow,
// or underflow to a denormal or zero). Every value read from text (style.md).
static bool parse_decimal(const char *text, bool infinite_allowed, f64 *number)
{
    errno = 0;
    char *rest = 0;
    *number = strtod(text, &rest);
    if (rest == text || errno == ERANGE)
    {
        return false;
    }
    while (is_space(*rest))
    {
        ++rest;
    }
    return !*rest && !strpbrk(text, "xX") && !isnan(*number) && (isfinite(*number) || infinite_allowed);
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

// with a fixed number of decimals (%.*f): a value in an explanation
static ShortText decimal_text(f64 value, s32 decimals)
{
    ShortText text = {};
    snprintf(text.chars, sizeof(text.chars), "%.*f", decimals, value);
    return text;
}

// a temperature in an explanation: "21.35 C"
static ShortText degrees_text(f64 value)
{
    ShortText text = {};
    snprintf(text.chars, sizeof(text.chars), "%.2f C", value);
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
