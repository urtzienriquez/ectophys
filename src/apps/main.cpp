// ectophys: the water and energy model of Tracy (1976) for a terrestrial amphibian, with
// formulations of NicheMapR's ectotherm model (Kearney and Porter 2020) and the sources it cites;
// other shapes and formulations, chosen by the parameters, simulate frogs, newts and lizards.
//
// Usage:
//   ectophys PARAMETER_FILE ENVIRONMENT_CSV OUTPUT_CSV [key=value ...]   a run
//   ectophys geometry PARAMETER_FILE ENVIRONMENT_CSV OUTPUT_CSV [...]    body geometry
//   ectophys core_from_skin PARAMETER_FILE ENVIRONMENT_CSV OUTPUT_CSV [...]
//
// PARAMETER_FILE: "key = value" lines ("-" = built-in Rana pipiens defaults), overridden by
// key=value arguments. geometry: the body geometry for each standard_mass_g of the environment
// ('-': of the parameter); core_from_skin: T_c from temperature_skin_C of every row.
// OUTPUT_CSV.info records the parameters used and how the run ended.

#include "../base/types.h"
#include "../base/errors.h"

#include <charconv>
#include <math.h>
#include <stdio.h>
#include <string.h>

#include "../base/profiler.h"
#include "../ectophys.cpp" // the whole model (a unity build)

// The output CSV as one text, written with one fwrite: numbers with 10 significant digits
// (%.10g), NA for a missing value.
static void append_number(TextBuilder *text, f64 value)
{
    if (isnan(value))
    {
        append_part(text, "NA", 2);
        return;
    }
    char number[32];
    char *const end = std::to_chars(number, number + sizeof number, value, std::chars_format::general, 10).ptr;
    append_part(text, number, (u64)(end - number));
}

static TextBuilder csv_text(const SimulationResult *result, Arena *arena)
{
    const u64 columns = result->column_count, rows = result_rows(result);
    TextBuilder text = make_text_builder(arena);
    // room for about the length of a number and its comma
    text.capacity = 16 * (rows + 1) * columns + 1;
    text.chars = push_array(arena, char, text.capacity);
    text.chars[0] = 0;
    for (u64 j = 0; j < columns; ++j)
    {
        if (j)
            append_part(&text, ",", 1);
        append_text(&text, result->columns[j]);
    }
    append_part(&text, "\n", 1);
    const f64 *values = result->values.values;
    for (u64 i = 0; i < rows; ++i)
    {
        for (u64 j = 0; j < columns; ++j)
        {
            if (j)
                append_part(&text, ",", 1);
            append_number(&text, values[i * columns + j]);
        }
        append_part(&text, "\n", 1);
    }
    return text;
}

static void write_info(const char *output_path, const Parameters *p, const SimulationResult *result, Arena *arena)
{
    TextBuilder path = make_text_builder(arena);
    append_format(&path, "%s.info", output_path);
    TextBuilder text = make_text_builder(arena);
    for (u64 item_index = 0; item_index < result->info_count; ++item_index)
    {
        const InfoItem *item = &result->info[item_index];
        append_format(&text, "%s = %s\n", item->name, item->value);
    }
    append_text(&text, "# parameters used\n");
    append_text(&text, describe_parameters(p, arena));
    FILE *file = fopen(path.chars, "wb");
    if (!file)
        return;
    fwrite(text.chars, 1, text.length, file);
    fclose(file);
}

static void write_result(const char *path, const Parameters *p, const SimulationResult *result, Arena *arena)
{
    TimeBlock("write output");
    FILE *file = fopen(path, "wb");
    if (!file)
    {
        fail("cannot write output file: %s", path);
        return;
    }
    const TextBuilder text = csv_text(result, arena);
    fwrite(text.chars, 1, text.length, file);
    fclose(file);
    write_info(path, p, result, arena);
    if (result->stopped_early)
    {
        fprintf(stderr, "stopped at t = %g s: %s\n", result->stop_time_s, result->stop_reason);
    }
}

// prints the error of the run and gives the exit status of a failed run
static s32 exit_with_error()
{
    fprintf(stderr, "ectophys: %s\n", error_message());
    return 1;
}

static s32 run(s32 argc, char **argv, s32 first, const char *calculation, Arena *arena);

int main(s32 argc, char **argv)
{
    // the memory of the call, freed when the run is written
    Arena call = {};
    if (argc == 2 && same_text(argv[1], "--defaults"))
    {
        const Parameters defaults = default_parameters();
        fputs(parameter_table(&defaults, &call), stdout);
        free_arena(&call);
        return 0;
    }
    // a calculation other than a run, named before the files
    const char *calculation = argc > 1 ? argv[1] : "";
    const bool other = same_text(calculation, "geometry") || same_text(calculation, "core_from_skin");
    const s32 first = other ? 2 : 1;
    if (argc < first + 3)
    {
        fputs("usage: ectophys [geometry | core_from_skin] PARAMETER_FILE ENVIRONMENT_CSV OUTPUT_CSV\n"
              "                [SETTINGS_FILE] [key=value ...]\n"
              "       ectophys --defaults   (table of all parameters, settings and environment\n"
              "                              conditions, with their kind and default)\n"
              "  PARAMETER_FILE: the parameters of the animal (e.g. presets/newt.txt); '-' uses the\n"
              "    built-in defaults, Tracy's Rana pipiens\n"
              "  SETTINGS_FILE: the settings of the run (mode, processes, solver, ...)\n"
              "  key=value: any parameter, setting or environment condition\n"
              "  ENVIRONMENT_CSV '-' is allowed for geometry (the standard_mass_g of the parameters)\n",
              stderr);
        return 2;
    }
    const s32 status = run(argc, argv, first, calculation, &call);
    free_arena(&call);
    return status;
}

// the run of a call, its files read and its result written; returns the exit status
static s32 run(s32 argc, char **argv, s32 first, const char *calculation, Arena *arena)
{
    Parameters parameters = default_parameters();
    const char *parameter_path = argv[first];
    const char *environment_path = argv[first + 1];
    const char *output_path = argv[first + 2];
    if (!same_text(parameter_path, "-"))
        read_parameter_file(parameter_path, &parameters, "parameters", arena);
    for (s32 i = first + 3; i < argc; ++i)
    {
        const char *argument = argv[i];
        const char *equals = strchr(argument, '=');
        if (!equals)
        {
            if (i != first + 3)
            {
                fail("expected key=value: %s", argument);
                return exit_with_error();
            }
            read_parameter_file(argument, &parameters, "settings", arena);
        }
        else
        {
            set_parameter(&parameters, copy_part(arena, argument, (u64)(equals - argument)), equals + 1, arena);
        }
    }

    if (same_text(calculation, "geometry"))
    {
        Numbers masses = copy_numbers(arena, &parameters.standard_mass_g, 1);
        if (!same_text(environment_path, "-"))
        {
            const EnvironmentTable table = read_environment_table(environment_path, false, false, arena);
            if (failed())
                return exit_with_error();
            f64 *values = push_array(arena, f64, table.row_count);
            for (u64 row_index = 0; row_index < table.row_count; ++row_index)
            {
                const Conditions *row = &table.rows[row_index];
                const f64 mass = row->standard_mass_g;
                values[row_index] = isnan(mass) ? parameters.standard_mass_g : mass;
            }
            masses.values = values;
            masses.count = table.row_count;
        }
        const SimulationResult result = body_geometry(&parameters, &masses, arena);
        if (failed())
            return exit_with_error();
        write_result(output_path, &parameters, &result, arena);
        if (failed())
            return exit_with_error();
    }
    else if (same_text(environment_path, "-"))
    {
        fail("an environment file is needed");
        return exit_with_error();
    }
    else if (same_text(calculation, "core_from_skin"))
    {
        const EnvironmentTable table = read_environment_table(environment_path, false, true, arena);
        if (failed())
            return exit_with_error();
        const SimulationResult result = core_from_skin(&parameters, &table, arena);
        if (failed())
            return exit_with_error();
        write_result(output_path, &parameters, &result, arena);
        if (failed())
            return exit_with_error();
    }
    else
    {
        // time is needed by a transient run and mode given; the weather is optional in mode given
        const bool needs_time = same_text(parameters.mode, run_mode_names[RunMode_transient]) ||
                                same_text(parameters.mode, run_mode_names[RunMode_given]);
        const EnvironmentTable environment = read_environment_table(
            environment_path, needs_time, !same_text(parameters.mode, run_mode_names[RunMode_given]), arena);
        if (failed())
            return exit_with_error();
        const SimulationResult result = run_simulation(&parameters, &environment, arena);
        if (failed())
            return exit_with_error();
        write_result(output_path, &parameters, &result, arena);
        if (failed())
            return exit_with_error();
    }
    print_profile(); // only in bin/ectophys_profile (./build.sh profiler)
    return 0;
}

ProfilerEndOfCompilationUnit;
