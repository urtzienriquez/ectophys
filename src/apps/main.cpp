// ectophys: the water and energy model of Tracy (1976) for a terrestrial
// amphibian, with formulations from NicheMapR's ectotherm model (Kearney and Porter 2020)
// and the sources it cites where Tracy gives none. Other body shapes (allometric with any species's coefficients,
// cylinder, ellipsoid) and other formulations of convection, internal conduction and water relations can be selected
// through the parameters, so the same program simulates frogs, newts and lizards.
//
// Usage:
//   ectophys PARAMETER_FILE ENVIRONMENT_CSV OUTPUT_CSV [key=value ...]   a run
//   ectophys geometry PARAMETER_FILE ENVIRONMENT_CSV OUTPUT_CSV [...]    body geometry
//   ectophys core_from_skin PARAMETER_FILE ENVIRONMENT_CSV OUTPUT_CSV [...]
//
// PARAMETER_FILE is a "key = value" file ("-" = built-in Rana pipiens defaults);
// key=value arguments override it. In a run, the parameter mode says how the body
// temperature is found (transient, steady_state or given) and deb switches the energy
// budget on (core/simulation.h). geometry gives the body geometry for each standard_mass_g
// of the environment ('-': for the parameter); core_from_skin, T_c from the measured
// temperature_skin_C of every row. A second file OUTPUT_CSV.info records the parameters
// used and how the run ended.

#include "../core/types.h"
#include "../core/errors.h"

#include <charconv>
#include <math.h>
#include <stdio.h>
#include <string>
#include <vector>

#include "../core/profiler.h"
#include "../ectophys.cpp" // the whole model (a unity build)

// The output CSV as one text: the header, then every row, the numbers with 10 significant
// digits (printf's %.10g), formatted with std::to_chars (the fastest exact conversion: snprintf
// made the run of a year on the command line 30-50% slower), NA for a missing value. It is
// written with one fwrite.
static void append_number(std::string *text, f64 value)
{
    if (isnan(value))
    {
        *text += "NA";
        return;
    }
    char number[32];
    char *const end = std::to_chars(number, number + sizeof number, value, std::chars_format::general, 10).ptr;
    text->append(number, end);
}

static std::string csv_text(const SimulationResult *result)
{
    const u64 columns = result->columns.size(), rows = result_rows(result);
    std::string text;
    text.reserve(16 * (rows + 1) * columns); // about the length of a number and its comma
    for (u64 j = 0; j < columns; ++j)
    {
        if (j)
            text += ',';
        text += result->columns[j];
    }
    text += '\n';
    const f64 *values = result->values.data();
    for (u64 i = 0; i < rows; ++i)
    {
        for (u64 j = 0; j < columns; ++j)
        {
            if (j)
                text += ',';
            append_number(&text, values[i * columns + j]);
        }
        text += '\n';
    }
    return text;
}

static void write_text(FILE *file, const std::string *text)
{
    fwrite(text->data(), 1, text->size(), file);
}

static void write_info(const char *path_text, const Parameters *p, const std::vector<InfoItem> *info)
{
    const std::string path = std::string(path_text) + ".info";
    std::string text;
    for (const InfoItem &item : *info)
        text += item.name + " = " + item.value + "\n";
    text += "# parameters used\n" + describe_parameters(p);
    FILE *file = fopen(path.c_str(), "wb");
    if (!file)
        return;
    write_text(file, &text);
    fclose(file);
}

static void write_result(const char *path_text, const Parameters *p, const SimulationResult *result)
{
    const std::string path = path_text;
    TimeBlock("write output");
    FILE *file = fopen(path.c_str(), "wb");
    if (!file)
    {
        fail("cannot write output file: %s", path.c_str());
        return;
    }
    const std::string text = csv_text(result);
    write_text(file, &text);
    fclose(file);
    write_info(path.c_str(), p, &result->info);
    if (result->stopped_early)
    {
        fprintf(stderr, "stopped at t = %g s: %s\n", result->stop_time_s, result->stop_reason.c_str());
    }
}

// prints the error of the run and gives the exit status of a failed run
static s32 exit_with_error()
{
    fprintf(stderr, "ectophys: %s\n", error_message());
    return 1;
}

int main(s32 argc, char **argv)
{
    if (argc == 2 && std::string(argv[1]) == "--defaults")
    {
        const Parameters defaults = default_parameters();
        fputs(parameter_table(&defaults).c_str(), stdout);
        return 0;
    }
    // a calculation other than a run, named before the files
    const std::string calculation = argc > 1 ? argv[1] : "";
    const bool other = calculation == "geometry" || calculation == "core_from_skin";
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
    Parameters parameters = default_parameters();
    const std::string parameter_path = argv[first];
    const std::string environment_path = argv[first + 1];
    const std::string output_path = argv[first + 2];
    if (parameter_path != "-")
        read_parameter_file(parameter_path.c_str(), &parameters, "parameters");
    for (s32 i = first + 3; i < argc; ++i)
    {
        const std::string argument = argv[i];
        const u64 equals = argument.find('=');
        if (equals == std::string::npos)
        {
            if (i != first + 3)
            {
                fail("expected key=value: %s", argument.c_str());
                return exit_with_error();
            }
            read_parameter_file(argument.c_str(), &parameters, "settings");
        }
        else
        {
            set_parameter(&parameters, argument.substr(0, equals).c_str(), argument.substr(equals + 1).c_str());
        }
    }

    if (calculation == "geometry")
    {
        std::vector<f64> masses{parameters.standard_mass_g};
        if (environment_path != "-")
        {
            const EnvironmentTable table = read_environment_table(environment_path.c_str(), false, false);
            if (failed())
                return exit_with_error();
            masses.clear();
            for (const Conditions &row : table.rows)
            {
                const f64 mass = row.standard_mass_g;
                masses.push_back(isnan(mass) ? parameters.standard_mass_g : mass);
            }
        }
        const SimulationResult result = body_geometry(&parameters, &masses);
        if (failed())
            return exit_with_error();
        write_result(output_path.c_str(), &parameters, &result);
        if (failed())
            return exit_with_error();
    }
    else if (environment_path == "-")
    {
        fail("an environment file is needed");
        return exit_with_error();
    }
    else if (calculation == "core_from_skin")
    {
        const EnvironmentTable table = read_environment_table(environment_path.c_str(), false, true);
        if (failed())
            return exit_with_error();
        const SimulationResult result = core_from_skin(&parameters, &table);
        if (failed())
            return exit_with_error();
        write_result(output_path.c_str(), &parameters, &result);
        if (failed())
            return exit_with_error();
    }
    else
    {
        // time is needed by a transient run and mode given; the weather is optional in mode given
        const bool needs_time =
            parameters.mode == run_mode_names[RunMode_transient] || parameters.mode == run_mode_names[RunMode_given];
        const EnvironmentTable environment = read_environment_table(environment_path.c_str(), needs_time,
                                                                    parameters.mode != run_mode_names[RunMode_given]);
        if (failed())
            return exit_with_error();
        const SimulationResult result = run_simulation(&parameters, &environment);
        if (failed())
            return exit_with_error();
        write_result(output_path.c_str(), &parameters, &result);
        if (failed())
            return exit_with_error();
    }
    print_profile(); // only in bin/ectophys_profile (./build.sh profiler)
    return 0;
}

ProfilerEndOfCompilationUnit;
