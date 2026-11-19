// Repetition tests of reading and parsing an input CSV (file cached after the first run).
//   ./build.sh repetition && bin/repetition_test FILE [SECONDS]

#include "../src/model.h"

#include <sys/resource.h>

static u64 clock_ns()
{
    timespec now = {};
    clock_gettime(CLOCK_MONOTONIC, &now);
    return (u64)now.tv_sec * 1000000000ull + (u64)now.tv_nsec;
}

// minor (memory) and major (from disk)
static u64 page_fault_count()
{
    rusage usage = {};
    getrusage(RUSAGE_SELF, &usage);
    return (u64)(usage.ru_minflt + usage.ru_majflt);
}

// one run, or the sum of several
struct RepetitionValue
{
    u64 run_count;
    u64 time_ns;
    u64 page_faults;
    u64 byte_count;
};

enum TestMode : u32
{
    TestMode_testing,
    TestMode_done,
    TestMode_error,
};

struct RepetitionTester
{
    TestMode mode;
    u64 expected_byte_count;
    u64 try_for_ns;
    u64 started_at_ns; // reset by every faster run
    u32 open_count, close_count;
    RepetitionValue this_run;
    RepetitionValue fastest, slowest, total;
};

static RepetitionTester make_repetition_tester(u64 expected_byte_count, f64 seconds)
{
    RepetitionTester tester = {};
    tester.expected_byte_count = expected_byte_count;
    tester.try_for_ns = (u64)(seconds * 1e9);
    tester.started_at_ns = clock_ns();
    tester.fastest.time_ns = (u64)-1;
    return tester;
}

static void test_error(RepetitionTester *tester, const char *message)
{
    tester->mode = TestMode_error;
    fprintf(stderr, "error: %s\n", message);
}

static void begin_time(RepetitionTester *tester)
{
    ++tester->open_count;
    tester->this_run.page_faults -= page_fault_count();
    tester->this_run.time_ns -= clock_ns();
}

static void end_time(RepetitionTester *tester)
{
    tester->this_run.time_ns += clock_ns();
    tester->this_run.page_faults += page_fault_count();
    ++tester->close_count;
}

static void count_bytes(RepetitionTester *tester, u64 byte_count)
{
    tester->this_run.byte_count += byte_count;
}

// Checks and counts the run just made; ends when no faster run has come for try_for_ns.
static bool is_testing(RepetitionTester *tester)
{
    if (tester->mode != TestMode_testing)
    {
        return false;
    }
    const u64 now = clock_ns();
    if (tester->open_count > 0)
    {
        RepetitionValue run = tester->this_run;
        if (tester->open_count != tester->close_count)
        {
            test_error(tester, "begin_time and end_time unbalanced");
            return false;
        }
        if (run.byte_count != tester->expected_byte_count)
        {
            test_error(tester, "a run did not go through the whole file");
            return false;
        }
        run.run_count = 1;
        tester->total.run_count += run.run_count;
        tester->total.time_ns += run.time_ns;
        tester->total.page_faults += run.page_faults;
        tester->total.byte_count += run.byte_count;
        if (run.time_ns > tester->slowest.time_ns)
        {
            tester->slowest = run;
        }
        if (run.time_ns < tester->fastest.time_ns)
        {
            tester->fastest = run;
            tester->started_at_ns = now;
        }
        tester->open_count = 0;
        tester->close_count = 0;
        tester->this_run = {};
    }
    if (now - tester->started_at_ns > tester->try_for_ns)
    {
        tester->mode = TestMode_done;
    }
    return tester->mode == TestMode_testing;
}

// a sum is divided by its runs
static void print_value(const char *label, RepetitionValue value)
{
    const f64 runs = value.run_count > 0 ? (f64)value.run_count : 1.0;
    const f64 seconds = (f64)value.time_ns / runs / 1e9;
    const f64 bytes = (f64)value.byte_count / runs;
    const f64 faults = (f64)value.page_faults / runs;
    printf("  %-8s %9.3f ms %9.1f MB/s %10.1f page faults", label, seconds * 1e3, bytes / 1e6 / seconds, faults);
    if (faults >= 1.0)
    {
        printf(" (%.1f KiB each)", bytes / faults / 1024.0);
    }
    printf("\n");
}

static void print_results(const char *name, const RepetitionTester *tester)
{
    printf("%s (%llu runs)\n", name, (unsigned long long)tester->total.run_count);
    if (tester->mode == TestMode_error)
    {
        printf("  failed\n");
        return;
    }
    print_value("fastest", tester->fastest);
    print_value("slowest", tester->slowest);
    print_value("mean", tester->total);
}

struct ReadTest
{
    const char *path;
    u64 size;
    const char *contents; // for the copy
    u64 contents_size;
    u8 *copy_buffer;
    u8 *piece_buffer;
    u64 piece_size;
    Arena kept_arena; // one block, rewound after each run
};

static TemporaryMemory start_of_kept_block(ReadTest *test)
{
    TemporaryMemory start = {&test->kept_arena, test->kept_arena.block, 0};
    return start;
}

static void read_into_new_memory(RepetitionTester *tester, ReadTest *test)
{
    while (is_testing(tester))
    {
        Arena arena = {};
        const char *contents = 0;
        u64 size = 0;
        begin_time(tester);
        const bool read = read_entire_file(test->path, &arena, &contents, &size);
        end_time(tester);
        if (read)
        {
            count_bytes(tester, test->size);
        }
        free_arena(&arena);
    }
}

static void read_into_kept_memory(RepetitionTester *tester, ReadTest *test)
{
    while (is_testing(tester))
    {
        const TemporaryMemory start = start_of_kept_block(test);
        const char *contents = 0;
        u64 size = 0;
        begin_time(tester);
        const bool read = read_entire_file(test->path, &test->kept_arena, &contents, &size);
        end_time(tester);
        if (read)
        {
            count_bytes(tester, test->size);
        }
        end_temporary_memory(start);
    }
}

static void read_in_pieces(RepetitionTester *tester, ReadTest *test)
{
    while (is_testing(tester))
    {
        FILE *file = fopen(test->path, "rb");
        if (!file)
        {
            test_error(tester, "cannot open the file");
            return;
        }
        u64 read = 0;
        begin_time(tester);
        for (u64 got = 0; (got = fread(test->piece_buffer, 1, test->piece_size, file)) > 0;)
        {
            read += got;
        }
        end_time(tester);
        fclose(file);
        count_bytes(tester, read);
    }
}

static void copy_in_memory(RepetitionTester *tester, ReadTest *test)
{
    while (is_testing(tester))
    {
        begin_time(tester);
        memcpy(test->copy_buffer, test->contents, test->contents_size);
        end_time(tester);
        count_bytes(tester, test->size);
    }
}

static void parse_into_new_memory(RepetitionTester *tester, ReadTest *test)
{
    while (is_testing(tester))
    {
        Arena arena = {};
        begin_time(tester);
        const NamedColumns columns = read_csv_columns(test->path, "test", &arena);
        end_time(tester);
        if (!failed() && columns.count > 0)
        {
            count_bytes(tester, test->size);
        }
        free_arena(&arena);
    }
}

static void parse_into_kept_memory(RepetitionTester *tester, ReadTest *test)
{
    while (is_testing(tester))
    {
        const TemporaryMemory start = start_of_kept_block(test);
        begin_time(tester);
        const NamedColumns columns = read_csv_columns(test->path, "test", &test->kept_arena);
        end_time(tester);
        if (!failed() && columns.count > 0)
        {
            count_bytes(tester, test->size);
        }
        end_temporary_memory(start);
    }
}

typedef void ReadTestFunction(RepetitionTester *tester, ReadTest *test);

int main(s32 argc, char **argv)
{
    if (argc < 2 || argc > 3)
    {
        fprintf(stderr, "usage: repetition_test FILE [SECONDS]\n");
        return 1;
    }
    const f64 seconds = argc == 3 ? atof(argv[2]) : 3.0;
    Arena setup = {};
    ReadTest test = {};
    test.path = argv[1];
    if (!read_entire_file(test.path, &setup, &test.contents, &test.size) || test.size == 0)
    {
        fprintf(stderr, "cannot read %s\n", test.path);
        return 1;
    }
    test.contents_size = test.size; // read_entire_file drops a byte order mark
    struct stat status = {};
    stat(test.path, &status);
    test.size = (u64)status.st_size;
    test.copy_buffer = push_array(&setup, u8, test.size);
    const u64 largest_piece = (u64)16 << 20;
    test.piece_buffer = push_array(&setup, u8, largest_piece);
    // room for the file and its columns as numbers
    push_size(&test.kept_arena, 4 * test.size + ((u64)1 << 20));
    printf("%s: %.1f MB, each way tried until no faster run for %g s\n\n", test.path, (f64)test.size / 1e6, seconds);

    const struct
    {
        const char *name;
        ReadTestFunction *function;
    } ways[] = {
        {"read into new memory", read_into_new_memory},
        {"read into memory used again", read_into_kept_memory},
        {"copy in memory (the limit)", copy_in_memory},
        {"parse into new memory", parse_into_new_memory},
        {"parse into memory used again", parse_into_kept_memory},
    };
    for (u64 i = 0; i < array_count(ways); ++i)
    {
        RepetitionTester tester = make_repetition_tester(test.size, seconds);
        ways[i].function(&tester, &test);
        print_results(ways[i].name, &tester);
    }
    const u64 piece_sizes[] = {(u64)64 << 10, (u64)256 << 10, (u64)1 << 20, (u64)4 << 20, (u64)16 << 20};
    for (u64 i = 0; i < array_count(piece_sizes); ++i)
    {
        test.piece_size = piece_sizes[i];
        RepetitionTester tester = make_repetition_tester(test.size, seconds);
        read_in_pieces(&tester, &test);
        char name[64];
        snprintf(name, sizeof(name), "read in pieces of %llu KiB", (unsigned long long)(piece_sizes[i] >> 10));
        print_results(name, &tester);
    }
    free_arena(&test.kept_arena);
    free_arena(&setup);
    return 0;
}
