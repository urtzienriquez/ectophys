// Stress tests of the command line: long runs and many runs at once, with the time and the peak
// memory of each, so that a change that makes either grow faster than the data held is seen.
//
//   ./build.sh && ./build.sh stress && bin/stress_test [YEARS] [MICROCLIMATE_FOLDER]
//
// YEARS (30): the longest runs. The inputs are made in a temporary folder (TMPDIR, else /tmp)
// and deleted at the end: the year table of tests/data and a year's microclimate folder (given,
// or written by R: NicheMapR's micro_global at Madison and write_model_input), each repeated for
// 1, 10 and YEARS years. The parallel runs are 16 runs of 10 years in one batch, on 1, 4 and as
// many threads as the machine has. A run's peak memory is that of its process (ru_maxrss), which
// on Linux starts from that of the process that started it (this one, a few MB); MB/year is the
// growth from the 1-year run. Time and memory should grow with the years and the workers only as
// the data held: about 10 MB a year with behaviour, 8 MB without (measured 2026-11-15).

#include "../src/base/types.h"

#include <charconv>
#include <dirent.h>
#include <fcntl.h>
#include <ftw.h>
#include <spawn.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/resource.h>
#include <sys/stat.h>
#include <sys/wait.h>
#include <time.h>
#include <unistd.h>

#include "../src/base/arena.h"
#include "../src/base/files.h"
#include "../src/base/numbers.h"

extern char **environ;

const u64 max_path_size = 4096;
struct Path
{
    char chars[max_path_size];
};

[[noreturn]] static void stop(const char *message, const char *detail);

static Path path_of(const char *format, const char *a, const char *b)
{
    Path path = {};
    const s32 length = snprintf(path.chars, sizeof(path.chars), format, a, b);
    if (length < 0 || (u64)length >= sizeof(path.chars))
    {
        stop("a path too long:", a);
    }
    return path;
}

static f64 clock_seconds()
{
    timespec now = {};
    clock_gettime(CLOCK_MONOTONIC, &now);
    return (f64)now.tv_sec + 1e-9 * (f64)now.tv_nsec;
}

[[noreturn]] static void stop(const char *message, const char *detail)
{
    fprintf(stderr, "stress_test: %s %s\n", message, detail);
    exit(1);
}

// What a finished process took.
struct ProcessUsage
{
    f64 wall_s, cpu_s, peak_MB;
    s32 exit_status;
};

// runs a program (its arguments, ended by 0), its output to nowhere and its errors to errors_path
static ProcessUsage run_process(const char *program, char *const *arguments, const char *errors_path)
{
    posix_spawn_file_actions_t actions;
    posix_spawn_file_actions_init(&actions);
    posix_spawn_file_actions_addopen(&actions, 1, "/dev/null", O_WRONLY, 0);
    posix_spawn_file_actions_addopen(&actions, 2, errors_path, O_WRONLY | O_CREAT | O_TRUNC, 0644);
    ProcessUsage usage = {};
    const f64 start = clock_seconds();
    pid_t pid = 0;
    if (posix_spawnp(&pid, program, &actions, 0, arguments, environ) != 0)
    {
        stop("cannot start", program);
    }
    posix_spawn_file_actions_destroy(&actions);
    s32 status = 0;
    rusage resources = {};
    wait4(pid, &status, 0, &resources);
    usage.wall_s = clock_seconds() - start;
    usage.cpu_s = (f64)resources.ru_utime.tv_sec + 1e-6 * (f64)resources.ru_utime.tv_usec +
                  (f64)resources.ru_stime.tv_sec + 1e-6 * (f64)resources.ru_stime.tv_usec;
#if defined(__APPLE__)
    usage.peak_MB = (f64)resources.ru_maxrss / (1024.0 * 1024.0); // bytes on macOS
#else
    usage.peak_MB = (f64)resources.ru_maxrss / 1024.0; // KiB on Linux
#endif
    usage.exit_status = WIFEXITED(status) ? WEXITSTATUS(status) : -1;
    return usage;
}

static FILE *open_for_writing(const char *path)
{
    FILE *file = fopen(path, "wb");
    if (!file)
    {
        stop("cannot write", path);
    }
    return file;
}

// the year table repeated, its time_s shifted by a year for each repetition
static void repeat_table(const char *year_table, u64 years, const char *path, Arena *arena)
{
    const char *text = 0;
    u64 size = 0;
    if (!read_entire_file(year_table, arena, &text, &size))
    {
        stop("cannot read", year_table);
    }
    const char *text_end = text + size, *rows = 0;
    const char *header_end = end_of_line(text, text_end, &rows);
    // the field of time_s in the header
    u64 time_field = 0, field = 0;
    bool found = false;
    for (const char *at = text; at <= header_end && !found; ++at)
    {
        if (at == header_end || *at == ',')
        {
            field += 1;
            continue;
        }
        const u64 left = (u64)(header_end - at);
        if ((left >= 6 && strncmp(at, "time_s", 6) == 0) || (left >= 8 && strncmp(at, "\"time_s\"", 8) == 0))
        {
            time_field = field;
            found = true;
        }
    }
    if (!found)
    {
        stop("no time_s column in", year_table);
    }
    u64 row_count = 0;
    for (const char *at = rows, *next = 0; at < text_end; at = next)
    {
        end_of_line(at, text_end, &next);
        ++row_count;
    }
    FILE *out = open_for_writing(path);
    fwrite(text, 1, (u64)(rows - text), out);
    for (u64 year = 0; year < years; ++year)
    {
        const f64 shift_s = (f64)(year * row_count) * 3600.0;
        for (const char *line = rows, *next = 0; line < text_end; line = next)
        {
            const char *end = end_of_line(line, text_end, &next);
            const char *start = line; // of the field of time_s
            for (u64 i = 0; i < time_field; ++i)
            {
                start = (const char *)memchr(start, ',', (u64)(end - start)) + 1;
            }
            const char *comma = (const char *)memchr(start, ',', (u64)(end - start));
            const char *stop_at = comma ? comma : end;
            char number[32];
            u64 length = (u64)(stop_at - start);
            if (length >= sizeof(number))
            {
                stop("a time_s too long in", year_table);
            }
            memcpy(number, start, length);
            if (year > 0)
            {
                number[length] = 0;
                const f64 time_s = strtod(number, 0) + shift_s;
                length = (u64)(std::to_chars(number, number + sizeof(number), time_s).ptr - number);
            }
            fwrite(line, 1, (u64)(start - line), out);
            fwrite(number, 1, length, out);
            fwrite(stop_at, 1, (u64)(end - stop_at), out);
            fputc('\n', out);
        }
    }
    fclose(out);
}

// every hourly file of a year's folder repeated (its hours are numbered by row); the others copied
static void repeat_folder(const char *source, u64 years, const char *folder, Arena *arena)
{
    mkdir(folder, 0755);
    const Path climate = path_of("%s/climate.csv", source, "");
    const char *text = 0;
    u64 size = 0;
    if (!read_entire_file(climate.chars, arena, &text, &size))
    {
        stop("cannot read", climate.chars);
    }
    u64 line_count = 0;
    for (const char *at = text, *next = 0; at < text + size; at = next)
    {
        end_of_line(at, text + size, &next);
        ++line_count;
    }
    DIR *directory = opendir(source);
    if (!directory)
    {
        stop("cannot open", source);
    }
    for (dirent *entry = readdir(directory); entry; entry = readdir(directory))
    {
        if (entry->d_name[0] == '.')
        {
            continue;
        }
        const Path from = path_of("%s/%s", source, entry->d_name);
        const Path to = path_of("%s/%s", folder, entry->d_name);
        const TemporaryMemory file_memory = begin_temporary_memory(arena);
        const char *contents = 0;
        u64 length = 0;
        if (!read_entire_file(from.chars, arena, &contents, &length))
        {
            stop("cannot read", from.chars);
        }
        u64 lines = 0;
        const char *body = 0;
        for (const char *at = contents, *next = 0; at < contents + length; at = next)
        {
            end_of_line(at, contents + length, &next);
            body = lines == 0 ? next : body;
            ++lines;
        }
        FILE *out = open_for_writing(to.chars);
        if (lines == line_count) // a value per hour
        {
            fwrite(contents, 1, (u64)(body - contents), out);
            const bool ends_line = length > 0 && contents[length - 1] == '\n';
            for (u64 year = 0; year < years; ++year)
            {
                fwrite(body, 1, (u64)(contents + length - body), out);
                if (!ends_line)
                {
                    fputc('\n', out);
                }
            }
        }
        else
        {
            fwrite(contents, 1, length, out);
        }
        fclose(out);
        end_temporary_memory(file_memory);
    }
    closedir(directory);
}

static s32 remove_entry(const char *path, const struct stat *status, s32 type, FTW *walk)
{
    (void)status;
    (void)type;
    (void)walk;
    return remove(path);
}

// removes the outputs of a run: every file of the work folder that starts with prefix
static void remove_outputs(const char *work, const char *prefix)
{
    DIR *directory = opendir(work);
    for (dirent *entry = directory ? readdir(directory) : 0; entry; entry = readdir(directory))
    {
        if (strncmp(entry->d_name, prefix, strlen(prefix)) == 0)
        {
            remove(path_of("%s/%s", work, entry->d_name).chars);
        }
    }
    if (directory)
    {
        closedir(directory);
    }
}

// a run of the command line; stops with its error if it fails
static ProcessUsage run_ectophys(const char *program, char *const *arguments, const char *work, const char *prefix)
{
    const Path errors = path_of("%s/%s", work, "errors.txt");
    const ProcessUsage usage = run_process(program, arguments, errors.chars);
    remove_outputs(work, prefix);
    if (usage.exit_status != 0)
    {
        Arena arena = {};
        const char *message = 0;
        u64 size = 0;
        read_entire_file(errors.chars, &arena, &message, &size);
        fprintf(stderr, "stress_test: a run failed: %s %s %s\n%s", arguments[1], arguments[2], arguments[3],
                message ? message : "");
        exit(1);
    }
    return usage;
}

int main(s32 argc, char **argv)
{
    const u64 max_years = argc > 1 ? (u64)atoi(argv[1]) : 30;
    if (max_years < 2)
    {
        stop("YEARS must be at least 2:", argc > 1 ? argv[1] : "");
    }
    // the program, presets and tests beside this program (bin/)
    char bin[max_path_size];
    snprintf(bin, sizeof(bin), "%s", argv[0]);
    char *slash = strrchr(bin, '/');
    if (slash)
    {
        *slash = 0;
    }
    else
    {
        snprintf(bin, sizeof(bin), ".");
    }
    const Path program = path_of("%s/ectophys", bin, "");
    const Path presets = path_of("%s/../presets", bin, "");
    const Path year_table = path_of("%s/../tests/data/madison_year_open.csv", bin, "");
    const Path r_interface = path_of("%s/../r/R/ectophys.R", bin, "");
    const char *temporary = getenv("TMPDIR") ? getenv("TMPDIR") : "/tmp";
    Path work = path_of("%s/ectophys_stress_%s", temporary, "XXXXXX");
    if (!mkdtemp(work.chars))
    {
        stop("cannot make a folder in", temporary);
    }
    Arena arena = {};
    printf("making the inputs in %s ...\n", work.chars);
    fflush(stdout);

    // a year's microclimate folder: given, or written by R
    Path year_folder = {};
    if (argc > 2)
    {
        year_folder = path_of("%s", argv[2], "");
    }
    else
    {
        year_folder = path_of("%s/%s", work.chars, "folder_1y");
        char code[3 * max_path_size];
        snprintf(code, sizeof(code),
                 "suppressMessages(source('%s')); suppressPackageStartupMessages(library(NicheMapR)); "
                 "micro <- micro_global(loc = c(-89.40, 43.07), timeinterval = 365, nyears = 1, runmoist = 1, "
                 "runshade = 1, minshade = 0, maxshade = 90); "
                 "write_model_input(model_environment(micro), '%s')",
                 r_interface.chars, year_folder.chars);
        char *r_arguments[] = {(char *)"Rscript", (char *)"-e", code, 0};
        const Path errors = path_of("%s/%s", work.chars, "r_errors.txt");
        if (run_process("Rscript", r_arguments, errors.chars).exit_status != 0)
        {
            stop("R could not write the microclimate folder; see", errors.chars);
        }
    }
    const u64 year_counts[] = {1, 10, max_years};
    for (u64 i = 0; i < array_count(year_counts); ++i)
    {
        const u64 years = year_counts[i];
        if (i > 0 && years == year_counts[i - 1])
        {
            continue;
        }
        char name[64];
        snprintf(name, sizeof(name), "table_%lluy.csv", (unsigned long long)years);
        repeat_table(year_table.chars, years, path_of("%s/%s", work.chars, name).chars, &arena);
        if (years > 1)
        {
            snprintf(name, sizeof(name), "folder_%lluy", (unsigned long long)years);
            repeat_folder(year_folder.chars, years, path_of("%s/%s", work.chars, name).chars, &arena);
        }
    }

    struct StressRun
    {
        const char *label;
        bool from_folder;
        const char *preset;
        const char *settings[3]; // 0 where fewer
    };
    const StressRun runs[] = {
        {"frog, table", false, "frog.txt", {"on_lethal_dehydration=rehydrate"}},
        {"frog, steady state", false, "frog.txt", {"mode=steady_state"}},
        {"newt, energy budget from egg",
         false,
         "newt.txt",
         {"on_lethal_dehydration=rehydrate", "deb=std", "deb_start=egg"}},
        {"lizard, behaviour", true, "lizard.txt", {"regulation=temperature", "on_lethal_dehydration=rehydrate"}},
        {"lizard, steady state with behaviour", true, "lizard.txt", {"regulation=temperature", "mode=steady_state"}},
    };
    const Path output = path_of("%s/%s", work.chars, "out.csv");
    printf("\n%-38s %5s %8s %7s %8s %8s\n", "run", "years", "wall s", "s/year", "peak MB", "MB/year");
    for (u64 r = 0; r < array_count(runs); ++r)
    {
        const StressRun *run = &runs[r];
        f64 peak_one_year = 0.0;
        for (u64 i = 0; i < array_count(year_counts); ++i)
        {
            const u64 years = year_counts[i];
            if (i > 0 && years == year_counts[i - 1])
            {
                continue;
            }
            const Path environment =
                run->from_folder
                    ? (years == 1 ? year_folder : path_of("%s/folder_%sy", work.chars, integer_text((s64)years).chars))
                    : path_of("%s/table_%sy.csv", work.chars, integer_text((s64)years).chars);
            const Path parameters = path_of("%s/%s", presets.chars, run->preset);
            char *arguments[8] = {(char *)program.chars, (char *)parameters.chars, (char *)environment.chars,
                                  (char *)output.chars};
            u64 count = 4;
            for (u64 s = 0; s < array_count(run->settings) && run->settings[s]; ++s)
            {
                arguments[count++] = (char *)run->settings[s];
            }
            arguments[count] = 0;
            const ProcessUsage usage = run_ectophys(program.chars, arguments, work.chars, "out.csv");
            printf("%-38s %5llu %8.2f %7.3f %8.1f ", run->label, (unsigned long long)years, usage.wall_s,
                   usage.wall_s / (f64)years, usage.peak_MB);
            if (years == 1)
            {
                peak_one_year = usage.peak_MB;
                printf("%8s\n", "");
            }
            else
            {
                printf("%8.1f\n", (usage.peak_MB - peak_one_year) / (f64)(years - 1));
            }
            fflush(stdout);
        }
    }

    // 16 runs of 10 years at once, in one batch
    const Path batch = path_of("%s/%s", work.chars, "batch.txt");
    FILE *batch_file = open_for_writing(batch.chars);
    for (u64 i = 0; i < 16; ++i)
    {
        fprintf(batch_file,
                "%s/lizard.txt %s/folder_10y %s/batch_%llu.csv regulation=temperature "
                "on_lethal_dehydration=rehydrate\n",
                presets.chars, work.chars, work.chars, (unsigned long long)i);
    }
    fclose(batch_file);
    printf("\n16 runs of lizard behaviour, 10 years, in one batch\n%7s %8s %8s %8s %8s\n", "threads", "wall s",
           "speed-up", "cpu s", "peak MB");
    const u64 cores = (u64)sysconf(_SC_NPROCESSORS_ONLN);
    const u64 thread_counts[] = {1, 4, cores};
    f64 one_thread_s = 0.0;
    for (u64 i = 0; i < array_count(thread_counts); ++i)
    {
        if (i > 0 && thread_counts[i] <= thread_counts[i - 1])
        {
            continue;
        }
        char threads[32];
        snprintf(threads, sizeof(threads), "threads=%llu", (unsigned long long)thread_counts[i]);
        char *arguments[] = {(char *)program.chars, (char *)"batch", (char *)batch.chars, threads, 0};
        const ProcessUsage usage = run_ectophys(program.chars, arguments, work.chars, "batch_");
        one_thread_s = i == 0 ? usage.wall_s : one_thread_s;
        printf("%7llu %8.2f %8.2f %8.2f %8.1f\n", (unsigned long long)thread_counts[i], usage.wall_s,
               one_thread_s / usage.wall_s, usage.cpu_s, usage.peak_MB);
        fflush(stdout);
    }
    nftw(work.chars, remove_entry, 16, FTW_DEPTH | FTW_PHYS);
    free_arena(&arena);
    return 0;
}
