// Errors as values. A function that finds an error reports it with fail() and returns a zero
// value (the zero stub of its result), which the code after it can use: it goes on, and only
// the first error is kept, since what follows it is a consequence. The code checks failed()
// once at the end of each phase of the work (the inputs, the start of a run, each hour of a
// run, the run), and where a zero value could not be used (an index, the size of a loop, the
// start of an integration), up to the edge of the program (main, the R interface), which
// prints the message or raises it in R. Inside a run, the integrator takes an error of a
// trial step (an unphysical state of a too long step) as a reason to shorten it, and clears it.
//
// The inner loop, an evaluation of the derivatives (fluxes() and what it calls, and the
// integrator's stages), does not check: an error there leaves NaN or meaningless values until
// the trial step ends, where the integrator checks once (numerics/ode_solver.cpp).
//
// The state is one per thread: the runs of two threads (two species over one environment)
// keep their errors apart.

#ifndef ECTOPHYS_CORE_ERRORS_H
#define ECTOPHYS_CORE_ERRORS_H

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

// records an error (the first since the last clear_error()), its message written as printf
// writes it; cold, as a throw is: the compiler keeps the path to it, and the writing of its
// message, out of the way of the code that runs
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
// whether there is an error; the unlikely case, so that the code after each check is laid out
// for the run that goes on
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
