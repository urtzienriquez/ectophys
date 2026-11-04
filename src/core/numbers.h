// Numbers and text: a number read from text, as strtod reads it (leading spaces skipped, "inf"
// and "nan" accepted), with what is wrong reported as a result instead of an exception; and
// numbers written as text, for the parameters, the run information and the messages.

#ifndef ECTOPHYS_CORE_NUMBERS_H
#define ECTOPHYS_CORE_NUMBERS_H

#include "types.h"

#include <errno.h>
#include <stdio.h>
#include <stdlib.h>
#include <string>

// the number at the start of text, and in *used the characters it took; false if there is
// none, or if it is out of the range of f64 (overflow, or underflow to a denormal or zero)
static bool read_number(const char *text, f64 *value, u64 *used)
{
    errno = 0;
    char *end = nullptr;
    const f64 number = strtod(text, &end);
    if (end == text || errno == ERANGE)
        return false;
    *value = number;
    *used = (u64)(end - text);
    return true;
}

// a number with 10 significant digits (printf's %.10g), as the parameters and the run
// information write them
static std::string number_text(f64 value)
{
    char text[32];
    snprintf(text, sizeof(text), "%.10g", value);
    return text;
}

// an integer, as std::to_string writes it
static std::string integer_text(s64 value)
{
    char text[24];
    snprintf(text, sizeof(text), "%lld", (long long)value);
    return text;
}

#endif
