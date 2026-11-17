// ectophys: the water and energy model of Tracy (1976) for a terrestrial amphibian, with
// formulations of NicheMapR's ectotherm model (Kearney and Porter 2020) and the sources it cites;
// other shapes and formulations, chosen by the parameters, simulate frogs, newts and lizards.
//
// Usage (the full text: ectophys with no arguments; docs/reference.md):
//   ectophys PARAMETER_FILE ENVIRONMENT OUTPUT_CSV [SETTINGS_FILE] [key=value ...]   a run
//   ectophys CALCULATION PARAMETER_FILE ENVIRONMENT OUTPUT_CSV [SETTINGS_FILE] [key=value ...]
//     geometry (ENVIRONMENT '-': the mass of the parameters), core_from_skin, place, explain
//   ectophys batch BATCH_FILE [threads=N]   a call per line, on N threads
//   ectophys --defaults                     every parameter, setting and condition, with its default
//
// PARAMETER_FILE: "key = value" lines ("-" = built-in Rana pipiens defaults), or a life cycle file
// (sections [stage ...] and [period ...]). ENVIRONMENT: an environment table (CSV), or a
// microclimate folder written by write_model_input() in R or Julia (environment/
// microclimate_input.h), whose environment.txt is read after the parameters; from a
// microclimate the animal has its places, behaviour and pond. key=value: any value, for every
// stage and period (now.<name> for the moment of explain). OUTPUT_CSV.info records the
// parameters of the first stage and how the run ended.

#include "../base/types.h"
#include "../base/errors.h"

#include <assert.h>
#include <charconv>
#include <math.h>
#include <stdio.h>
#include <string.h>

#include "../base/profiler.h"
#include "../base/threads.h"
#include "../model.cpp" // the whole model (a unity build)

// The output CSV, written through one buffer used again (written out when full, as a file is
// read through one): numbers with 10 significant digits (%.10g), NA for a missing value.
struct CsvWriter
{
    FILE *file;
    char *chars;
    u64 length, capacity;
};

static void write_out(CsvWriter *out)
{
    fwrite(out->chars, 1, out->length, out->file);
    out->length = 0;
}

static void write_part(CsvWriter *out, const char *part, u64 length)
{
    if (out->length + length > out->capacity)
    {
        write_out(out);
    }
    if (length > out->capacity) // longer than the buffer: as it is
    {
        fwrite(part, 1, length, out->file);
        return;
    }
    memcpy(out->chars + out->length, part, length);
    out->length += length;
}

static void write_number(CsvWriter *out, f64 value)
{
    if (isnan(value))
    {
        write_part(out, "NA", 2);
        return;
    }
    char number[32];
    char *const end = std::to_chars(number, number + sizeof number, value, std::chars_format::general, 10).ptr;
    write_part(out, number, (u64)(end - number));
}

static void write_csv(FILE *file, const SimulationResult *result, Arena *arena)
{
    const u64 columns = result->column_count, rows = result_rows(result);
    const u64 buffer_size = (u64)256 << 10; // stays in the cache
    CsvWriter out = {file, push_array(arena, char, buffer_size), 0, buffer_size};
    for (u64 j = 0; j < columns; ++j)
    {
        if (j)
        {
            write_part(&out, ",", 1);
        }
        write_part(&out, result->columns[j], strlen(result->columns[j]));
    }
    write_part(&out, "\n", 1);
    const f64 *values = result->cells.values;
    for (u64 i = 0; i < rows; ++i)
    {
        const TemporaryMemory row_texts = begin_temporary_memory(arena); // the texts of its cells
        for (u64 j = 0; j < columns; ++j)
        {
            if (j)
            {
                write_part(&out, ",", 1);
            }
            if (result->column_kinds[j] == ColumnKind_number)
            {
                write_number(&out, values[i * columns + j]);
                continue;
            }
            const char *cell = cell_text(result, i, j, arena);
            const char *shown = cell ? cell : "NA";
            write_part(&out, shown, strlen(shown));
        }
        write_part(&out, "\n", 1);
        end_temporary_memory(row_texts);
    }
    write_out(&out);
}

static void write_info(const char *output_path, const Parameters *pars, const SimulationResult *result, Arena *arena)
{
    TextBuilder path = make_text_builder(arena);
    append_format(&path, "%s.info", output_path);
    TextBuilder text = make_text_builder(arena);
    for (u64 item_index = 0; item_index < result->info_count; ++item_index)
    {
        const InfoItem *item = &result->info[item_index];
        append_format(&text, "%s = %s\n", item->name, item->value);
    }
    for (u64 i = 0; i < result->step_count; ++i)
    {
        append_format(&text, "step = %s\n", result->steps[i]);
    }
    append_text(&text, "# parameters used\n");
    append_text(&text, describe_parameters(pars, arena));
    FILE *file = fopen(path.chars, "wb");
    if (!file)
    {
        fail("cannot write the information file: %s", path.chars);
        return;
    }
    fwrite(text.chars, 1, text.length, file);
    const bool written = !ferror(file);
    if (fclose(file) != 0 || !written) // a full disk or a quota: not a file cut short
    {
        fail("cannot write the information file: %s", path.chars);
    }
}

static void write_result(const char *path, const Parameters *pars, const SimulationResult *result, Arena *arena)
{
    TimeBlock("write output");
    FILE *file = fopen(path, "wb");
    if (!file)
    {
        fail("cannot write output file: %s", path);
        return;
    }
    write_csv(file, result, arena);
    const bool written = !ferror(file);
    if (fclose(file) != 0 || !written) // a full disk or a quota: not a file cut short
    {
        fail("cannot write output file: %s", path);
        return;
    }
    write_info(path, pars, result, arena);
    for (u64 i = 0; i < result->info_count; ++i) // a run stopped early says so
    {
        if (same_text(result->info[i].name, "stop_notice"))
        {
            fprintf(stderr, "ectophys: %s: %s\n", path, result->info[i].value);
        }
    }
}

// prints the error of the call and gives the exit status of a failed call
static s32 exit_with_error()
{
    char message[sizeof(global_error.message)];
    take_error(message, sizeof(message));
    fprintf(stderr, "ectophys: %s\n", message);
    return 1;
}

// ---- the files of a call ----

// a period's days or hours of the day ("80-150, 200"), its file and line named in an error
static Numbers number_ranges(const char *path, const ValueLine *line, f64 lowest, f64 highest, Arena *arena)
{
    char what[256];
    snprintf(what, sizeof(what), "%s:%d: %s", path, line->number, line->key);
    return read_number_ranges(line->value, what, lowest, highest, arena);
}

// A parameter file, or a life cycle file (animal/life_cycle.h): the animal, then sections that
// change it, [stage larva] and [period breeding] (with stages, days, hours_of_day, and hours: a
// CSV file of a 0 or 1 per hour of the environment, beside the life cycle file).
static LifeCycle read_life_cycle(const char *path, Arena *arena)
{
    Parameters animal = default_parameters();
    if (same_text(path, "-"))
    {
        return single_set_cycle(&animal);
    }
    const ValueLines lines = read_value_lines(path, arena);
    u64 line_index = 0;
    for (; line_index < lines.count && lines.lines[line_index].key && !failed(); ++line_index)
    {
        set_parameter_line(&animal, path, &lines.lines[line_index], "parameters", arena);
    }
    LifeCycle cycle = single_set_cycle(&animal);
    Parameters *changed = 0;
    Period *period = 0;
    bool stage_given[Stage_count] = {};
    for (; line_index < lines.count && !failed(); ++line_index)
    {
        const ValueLine *line = &lines.lines[line_index];
        if (!line->key)
        {
            const LifeCycleSection section = read_section_header(line->value, path, line->number, arena);
            period = 0;
            if (failed())
            {
                break;
            }
            if (!section.is_period)
            {
                if (stage_given[section.stage])
                {
                    fail("%s:%d: [%s] is given twice", path, line->number, line->value);
                    break;
                }
                stage_given[section.stage] = true;
                changed = &cycle.stages[section.stage];
                continue;
            }
            period = add_period(&cycle, section.name, &animal);
            if (!period)
            {
                add_to_error(" (%s:%d)", path, line->number);
                break;
            }
            changed = &period->parameters;
            continue;
        }
        if (!period || !is_period_selection(line->key))
        {
            set_parameter_line(changed, path, line, "parameters", arena);
            continue;
        }
        if (same_text(line->key, "stages"))
        {
            const TextList stages = split_text(arena, line->value, ',');
            for (u64 stage_index = 0; stage_index < stages.count && !failed(); ++stage_index)
            {
                add_period_stage(period, trimmed(arena, stages.texts[stage_index]));
            }
            if (failed())
            {
                add_to_error(" (%s:%d)", path, line->number);
            }
        }
        else if (same_text(line->key, "days"))
        {
            period->days = number_ranges(path, line, 1.0, 366.0, arena);
        }
        else if (same_text(line->key, "hours_of_day"))
        {
            period->hours_of_day = number_ranges(path, line, 0.0, 23.0, arena);
        }
        else // hours: a file
        {
            period->given_hours = read_period_hours(period_hours_path(path, line->value, arena), arena);
        }
    }
    return cycle;
}

// a value for every parameter set of the cycle (the settings and conditions they share)
static void set_everywhere(LifeCycle *cycle, const char *key, const char *value, Arena *arena)
{
    for (u64 i = 0; i < parameter_set_count(cycle) && !failed(); ++i)
    {
        set_parameter((Parameters *)parameter_set(cycle, i), key, value, arena);
    }
}

// the "key = value" lines of a file, of a kind, for every parameter set
static void read_everywhere(LifeCycle *cycle, const char *path, const char *kind, Arena *arena)
{
    const ValueLines lines = read_value_lines(path, arena);
    for (u64 i = 0; i < lines.count && !failed(); ++i)
    {
        const ValueLine *line = &lines.lines[i];
        if (!line->key)
        {
            fail("%s:%d: a section ([%s]) belongs in a life cycle file", path, line->number, line->value);
            return;
        }
        for (u64 s = 0; s < parameter_set_count(cycle) && !failed(); ++s)
        {
            set_parameter_line((Parameters *)parameter_set(cycle, s), path, line, kind, arena);
        }
    }
}

// ---- a call: its files read, its calculation made and its result written ----

// The calculations of a call: a run (named by nothing), or one named first.
#define CALCULATION_VALUES(X)                                                                                          \
    X(Calculation, run)                                                                                                \
    X(Calculation, geometry) X(Calculation, core_from_skin) X(Calculation, place) X(Calculation, explain)
enum Calculation : u32
{
    CALCULATION_VALUES(OPTION_VALUE) Calculation_count
};
const char *const calculation_names[] = {CALCULATION_VALUES(OPTION_NAME)};

// the calculation a call names first (a run when it names none)
static Calculation named_calculation(const char *name)
{
    for (u64 i = Calculation_run + 1; i < Calculation_count; ++i)
    {
        if (same_text(name, calculation_names[i]))
        {
            return (Calculation)i;
        }
    }
    return Calculation_run;
}

// the standard mass of every row of an environment table ('-': that of the parameters)
static Numbers standard_masses(const Parameters *pars, const char *environment_path, Arena *arena)
{
    if (same_text(environment_path, "-"))
    {
        return copy_numbers(arena, &pars->standard_mass_g, 1);
    }
    const NamedColumns columns = read_csv_columns(environment_path, "environment", arena);
    const EnvironmentTable table = environment_table(&columns, false, false, arena);
    if (failed())
    {
        return {};
    }
    f64 *values = push_array(arena, f64, table.row_count);
    for (u64 row_index = 0; row_index < table.row_count; ++row_index)
    {
        values[row_index] = table.rows[row_index].standard_mass_g; // NA: refused, as in R and Julia
    }
    return Numbers{values, table.row_count};
}

// the calculation of a call; false on an error
static bool run_call(s32 argc, const char *const *argv, Arena *arena)
{
    const Calculation calculation = argc > 0 ? named_calculation(argv[0]) : Calculation_run;
    const s32 first = calculation == Calculation_run ? 0 : 1;
    if (argc < first + 3)
    {
        fail("a call is [CALCULATION] PARAMETER_FILE ENVIRONMENT OUTPUT_CSV [SETTINGS_FILE] [key=value ...]");
        return false;
    }
    const char *environment_path = argv[first + 1];
    const char *output_path = argv[first + 2];
    LifeCycle cycle = read_life_cycle(argv[first], arena);
    // a microclimate folder holds climate.csv
    const bool from_microclimate =
        !same_text(environment_path, "-") && can_open_file(folder_file(environment_path, "climate.csv", arena));
    const bool needs_microclimate = calculation == Calculation_place || calculation == Calculation_explain;
    if (calculation != Calculation_run && from_microclimate != needs_microclimate)
    {
        fail("%s takes %s", calculation_names[calculation],
             needs_microclimate ? "a microclimate folder" : "an environment table");
        return false;
    }
    if (calculation != Calculation_geometry && same_text(environment_path, "-"))
    {
        fail("an environment file is needed");
        return false;
    }
    if (from_microclimate)
    {
        // its environment conditions (the latitude, ...) for every set, when the folder has them
        // (optional, as in R and Julia)
        const char *conditions_path = folder_file(environment_path, "environment.txt", arena);
        if (can_open_file(conditions_path))
        {
            read_everywhere(&cycle, conditions_path, "environment", arena);
        }
    }
    DecisionMoment now = default_decision_moment();
    for (s32 i = first + 3; i < argc && !failed(); ++i)
    {
        const char *argument = argv[i];
        const char *equals = strchr(argument, '=');
        if (!equals && i == first + 3)
        {
            read_everywhere(&cycle, argument, "settings", arena);
            continue;
        }
        if (!equals)
        {
            fail("expected key=value: %s", argument);
            return false;
        }
        const char *key = copy_part(arena, argument, (u64)(equals - argument));
        if (strncmp(key, "now.", 4) == 0) // the moment of an explained decision
        {
            if (calculation != Calculation_explain)
            {
                fail("%s: now.<name> gives the moment of a decision to explain, only to explain", key);
                return false;
            }
            set_moment_value(&now, key + 4, equals + 1, arena);
            continue;
        }
        set_everywhere(&cycle, key, equals + 1, arena);
    }
    if (failed())
    {
        return false;
    }
    if (calculation != Calculation_run && cycle_changes(&cycle))
    {
        fail("a life cycle (stages, periods) runs only in a run, not in %s", calculation_names[calculation]);
        return false;
    }
    const Parameters *pars = &cycle.stages[0]; // the animal of a calculation other than a run
    SimulationResult result = {};
    switch (calculation)
    {
        case Calculation_geometry:
        {
            const Numbers masses = standard_masses(pars, environment_path, arena);
            if (!failed())
            {
                result = run_body_geometry(pars, &masses, arena);
            }
            break;
        }
        case Calculation_core_from_skin:
        {
            const NamedColumns columns = read_csv_columns(environment_path, "environment", arena);
            const EnvironmentTable table = environment_table(&columns, false, true, arena);
            if (!failed())
            {
                result = run_core_from_skin(pars, &table, arena);
            }
            break;
        }
        case Calculation_run:
        case Calculation_place:
        case Calculation_explain:
        {
            if (!from_microclimate) // a run from a table
            {
                const NamedColumns columns = read_csv_columns(environment_path, "environment", arena);
                if (!failed())
                {
                    result = run_simulation(&cycle, &columns, arena);
                }
                break;
            }
            const ClimateValues values = read_microclimate_folder(environment_path, arena);
            const Microclimate climate = microclimate_from_values(&values);
            if (failed())
            {
                break;
            }
            if (calculation == Calculation_place)
            {
                result = run_place_environment(pars, &climate, arena);
            }
            else if (calculation == Calculation_explain)
            {
                result = explain_decision(pars, &climate, &now, arena);
            }
            else
            {
                result = run_simulation(&cycle, &climate, arena);
            }
            break;
        }
        case Calculation_count:
        {
            assert(false && "not a calculation");
            break;
        }
    }
    if (failed())
    {
        return false;
    }
    write_result(output_path, pars, &result, arena);
    return !failed();
}

// ---- many calls at once (batch) ----

struct BatchCalls
{
    const char *path;
    ContentLines calls;                 // a call per line
    u64 failed_count[max_worker_count]; // per worker
};

// the calls first, first + step, ... of the batch (BatchCalls), each in its own arena (a worker)
static void run_batch_calls(void *data, u64 first, u64 step)
{
    BatchCalls *batch = (BatchCalls *)data;
    for (u64 i = first; i < batch->calls.count; i += step)
    {
        Arena arena = {};
        const TextList words = line_words(batch->calls.lines[i].text, &arena);
        if (!run_call((s32)words.count, words.texts, &arena))
        {
            char message[sizeof(global_error.message)];
            take_error(message, sizeof(message)); // and the next call starts without it
            fprintf(stderr, "ectophys: %s:%d: %s\n", batch->path, batch->calls.lines[i].number, message);
            ++batch->failed_count[first];
        }
        free_arena(&arena);
    }
}

// A batch file: a call per line, its arguments as on the command line ("#" starts a comment),
// run on `threads` threads (each call writes its own files). Returns the calls that failed.
static u64 run_batch(const char *path, u64 threads, Arena *arena)
{
    BatchCalls batch = {};
    batch.path = path;
    if (!read_content_lines(path, arena, &batch.calls))
    {
        fail("cannot open batch file: %s", path);
        return 0;
    }
    const u64 workers = worker_count(threads, batch.calls.count);
    run_workers(run_batch_calls, &batch, workers);
    u64 failed_calls = 0;
    for (u64 worker = 0; worker < workers; ++worker)
    {
        failed_calls += batch.failed_count[worker];
    }
    return failed_calls;
}

int main(s32 argc, char **argv)
{
    // the memory of the call, freed when the run is written
    Arena call = {};
    s32 status = 0;
    if (argc == 2 && same_text(argv[1], "--defaults"))
    {
        const Parameters defaults = default_parameters();
        fputs(parameter_table(&defaults, &call), stdout);
    }
    else if (argc >= 3 && same_text(argv[1], "batch"))
    {
        f64 threads = 1.0;
        if (argc > 4)
        {
            fail("batch takes BATCH_FILE [threads=N]");
        }
        else if (argc == 4)
        {
            const char *value = argv[3] + 8;
            u64 used = 0;
            if (!(strncmp(argv[3], "threads=", 8) == 0 && read_number(value, &threads, &used) && value[used] == 0 &&
                  isfinite(threads) && threads >= 1.0 && threads == floor(threads)))
            {
                fail("batch takes threads=N (a whole number from 1; at most %d are used): %s", (s32)max_worker_count,
                     argv[3]);
            }
        }
        // at most max_worker_count are used: capped before it becomes a count
        const u64 failed_calls = failed() ? 0 : run_batch(argv[2], (u64)minimum(threads, (f64)max_worker_count), &call);
        if (failed())
        {
            status = exit_with_error();
        }
        else if (failed_calls > 0)
        {
            status = 1;
        }
    }
    else if (argc < 4 || (named_calculation(argv[1]) != Calculation_run && argc < 5))
    {
        fputs("usage: ectophys [CALCULATION] PARAMETER_FILE ENVIRONMENT OUTPUT_CSV [SETTINGS_FILE] [key=value ...]\n"
              "       ectophys batch BATCH_FILE [threads=N]   (a call per line, on N threads)\n"
              "       ectophys --defaults   (table of all parameters, settings and environment\n"
              "                              conditions, with their kind and default)\n"
              "  CALCULATION: none for a run, or geometry, core_from_skin, place (the table of the\n"
              "    animal's usual place), explain (one decision of behaviour, at now.day_of_year,\n"
              "    now.hour and now.temperature_core_C)\n"
              "  PARAMETER_FILE: the parameters of the animal (e.g. presets/newt.txt), or a life cycle\n"
              "    file (sections [stage ...] and [period ...]); '-' uses the built-in defaults\n"
              "  ENVIRONMENT: an environment table (CSV), or a microclimate folder written by\n"
              "    write_model_input() in R or Julia; '-' for geometry (the standard_mass_g of the\n"
              "    parameters)\n"
              "  SETTINGS_FILE: the settings of the run (mode, processes, solver, ...)\n"
              "  key=value: any parameter, setting or environment condition, for every stage and period\n",
              stderr);
        status = 2;
    }
    else if (!run_call(argc - 1, argv + 1, &call))
    {
        status = exit_with_error();
    }
    print_profile(); // only in bin/ectophys_profile (./build.sh profiler)
    free_arena(&call);
    return status;
}

ProfilerEndOfCompilationUnit;
