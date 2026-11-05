// Errors as values: fail() records the first error and the function returns a zero value that
// the code after it can use. failed() is checked at the end of each phase (the inputs, the start
// of a run, each hour, the run) and where a zero value cannot be used (an index, a loop size), up
// to main and the R interface. The integrator clears the error of a trial step and shortens it;
// the derivatives (fluxes() and the integrator's stages) do not check, the integrator checks once
// per trial step (numerics/ode_solver.cpp). One state per thread.

#ifndef ECTOPHYS_BASE_ERRORS_H
#define ECTOPHYS_BASE_ERRORS_H

#include "types.h"

#include <stdarg.h>
#include <stdio.h>
#include <string.h>

struct ErrorState
{
    bool failed;
    char message[2048]; // the longest message is about 250 characters
};
static thread_local ErrorState global_error;

// records the first error since clear_error(), printf-formatted; cold, so that its path stays out
// of the way of the code that runs
__attribute__((cold, noinline, format(printf, 1, 2))) static void fail(const char *format, ...)
{
    if (global_error.failed)
        return;
    global_error.failed = true;
    va_list values;
    va_start(values, format);
    vsnprintf(global_error.message, sizeof(global_error.message), format, values);
    va_end(values);
}
// whether there is an error; unlikely, so the code after each check is laid out for the run
static bool failed()
{
    return __builtin_expect(global_error.failed, 0);
}
// adds where it happened to the message of the error
__attribute__((cold, noinline, format(printf, 1, 2))) static void add_to_error(const char *format, ...)
{
    const u64 used = strlen(global_error.message);
    va_list values;
    va_start(values, format);
    vsnprintf(global_error.message + used, sizeof(global_error.message) - used, format, values);
    va_end(values);
}
// the message of the error, until it is cleared (the command line's)
inline const char *error_message()
{
    return global_error.message;
}
// copies the message of the error into text (of size bytes), and clears the error
static void take_error(char *text, u64 size)
{
    snprintf(text, size, "%s", global_error.message);
    global_error = {};
}
// clears the error (R's, at the start of each call)
inline void clear_error()
{
    global_error = {};
}

#endif
