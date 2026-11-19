// Errors as values, one state per thread: fail() records the first error and the caller returns a
// usable zero value; failed() is checked at the end of each phase and where a zero cannot be used.

#ifndef ECTOPHYS_BASE_ERRORS_H
#define ECTOPHYS_BASE_ERRORS_H

struct ErrorState
{
    bool failed;
    char message[2048]; // longest message is about 250 characters
};
static thread_local ErrorState global_error;

// records only the first error since take_error(); cold keeps it off the hot path
__attribute__((cold, noinline, format(printf, 1, 2))) static void fail(const char *format, ...)
{
    if (global_error.failed)
    {
        return;
    }
    global_error.failed = true;
    va_list values;
    va_start(values, format);
    vsnprintf(global_error.message, sizeof(global_error.message), format, values);
    va_end(values);
}
static bool failed()
{
    return __builtin_expect(global_error.failed, 0);
}
// appends context (where it happened) to the message
__attribute__((cold, noinline, format(printf, 1, 2))) static void add_to_error(const char *format, ...)
{
    const u64 used = strlen(global_error.message);
    va_list values;
    va_start(values, format);
    vsnprintf(global_error.message + used, sizeof(global_error.message) - used, format, values);
    va_end(values);
}
// copies the message into text and clears the error (end of a library or command-line call)
static void take_error(char *text, u64 size)
{
    snprintf(text, size, "%s", global_error.message);
    global_error = {};
}

#endif
