// ectophys: the water and energy model of Tracy (1976) for a terrestrial amphibian, with
// formulations of NicheMapR's ectotherm model (Kearney and Porter 2020) and the sources it cites;
// other shapes and formulations, chosen by the parameters, simulate frogs, newts and lizards.
//
// Usage (the full text: ectophys with no arguments; docs/reference.md):
//   ectophys PARAMETER_FILE ENVIRONMENT OUTPUT_CSV [SETTINGS_FILE] [key=value ...]   a run
//   ectophys CALCULATION PARAMETER_FILE ENVIRONMENT OUTPUT_CSV [SETTINGS_FILE] [key=value ...]
//     geometry (ENVIRONMENT '-': the mass of the parameters), core_from_skin, deb, place, explain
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
#include <math.h>
#include <stdio.h>
#include <string.h>

#include "../base/profiler.h"
#include "../base/threads.h"
#include "../model.cpp" // the whole model (a unity build)

// prints the error of the call and gives the exit status of a failed call
static s32 exit_with_error()
{
    char message[sizeof(global_error.message)];
    take_error(message, sizeof(message));
    fprintf(stderr, "ectophys: %s\n", message);
    return 1;
}

// ---- a call: its files read, its calculation made and its result written ----

// The calculations of a call: a run (named by nothing), or one named first.
#define CALCULATION_VALUES(X)                                                                                          \
    X(Calculation, run)                                                                                                \
    X(Calculation, geometry)                                                                                           \
    X(Calculation, core_from_skin) X(Calculation, deb) X(Calculation, place) X(Calculation, explain)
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
    // a parameter file, or a life cycle file (animal/life_cycle.h); '-' (no file): the built-in animal
    const LifeCycleFile file = same_text(argv[first], "-") ? LifeCycleFile{} : read_life_cycle_file(argv[first], arena);
    LifeCycle cycle = failed() ? LifeCycle{} : life_cycle_of_file(&file, argv[first], arena);
    const bool from_microclimate = !same_text(environment_path, "-") && is_microclimate_folder(environment_path, arena);
    const bool needs_microclimate = calculation == Calculation_place || calculation == Calculation_explain;
    if (calculation != Calculation_run &&
        !given_what_it_takes(calculation_names[calculation], needs_microclimate,
                             from_microclimate == needs_microclimate, cycle_changes(&cycle)))
    {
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
        const char *conditions_path = path_in_folder(environment_path, folder_conditions_file, arena);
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
    const Parameters *pars = &cycle.stages[0]; // the animal of a calculation other than a run
    // the environment: a table's columns or a microclimate folder's values ('-': none, geometry)
    const bool from_table = !from_microclimate && !same_text(environment_path, "-");
    const NamedColumns columns = from_table ? read_csv_columns(environment_path, "environment", arena) : NamedColumns{};
    const ClimateValues values =
        from_microclimate ? read_microclimate_folder(environment_path, arena) : ClimateValues{};
    const Microclimate climate = from_microclimate && !failed() ? microclimate_from_values(&values) : Microclimate{};
    if (failed())
    {
        return false;
    }
    SimulationResult result = {};
    switch (calculation)
    {
        case Calculation_geometry:
        {
            // the masses of a table's rows (none, or '-': the parameters'; R and Julia give numbers)
            const EnvironmentTable table =
                from_table ? environment_table(&columns, false, false, arena) : EnvironmentTable{};
            const F64Array masses =
                from_table && !failed() ? table_column(&table, &Conditions::standard_mass_g, false, arena) : F64Array{};
            result = failed() ? result : run_body_geometry(pars, &masses, arena);
            break;
        }
        case Calculation_core_from_skin:
        {
            result = run_core_from_skin(pars, &columns, arena);
            break;
        }
        case Calculation_deb:
        {
            result = run_energy_budget(pars, &columns, arena);
            break;
        }
        case Calculation_run:
        {
            result =
                from_microclimate ? run_simulation(&cycle, &climate, arena) : run_simulation(&cycle, &columns, arena);
            break;
        }
        case Calculation_place:
        {
            result = run_place_environment(pars, &climate, arena);
            break;
        }
        case Calculation_explain:
        {
            result = explain_decision(pars, &climate, &now, arena);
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
    write_result_files(output_path, pars, &result, arena);
    const char *notice = info_value(&result, "stop_notice"); // a run stopped early says so
    if (notice && !failed())
    {
        fprintf(stderr, "ectophys: %s: %s\n", output_path, notice);
    }
    return !failed();
}

// ---- many calls at once (batch) ----

struct BatchCalls
{
    const char *path;
    ContentLines calls; // a call per line
};

// the call of a line of the batch (BatchCalls); true when it failed, its error printed
static bool run_batch_call(void *data, u64 item)
{
    BatchCalls *batch = (BatchCalls *)data;
    Arena arena = {};
    const TextArray words = line_words(batch->calls.lines[item].text, &arena);
    const bool failed_call = !run_call((s32)words.count, words.texts, &arena);
    if (failed_call)
    {
        char message[sizeof(global_error.message)];
        take_error(message, sizeof(message)); // and the next call starts without it
        fprintf(stderr, "ectophys: %s:%d: %s\n", batch->path, batch->calls.lines[item].number, message);
    }
    free_arena(&arena);
    return failed_call;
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
            if (!(strncmp(argv[3], "threads=", 8) == 0 && parse_number(value, &threads, &used) && value[used] == 0 &&
                  isfinite(threads) && threads >= 1.0 && threads == floor(threads)))
            {
                fail("batch takes threads=N (a whole number from 1; at most %d are used): %s", (s32)max_worker_count,
                     argv[3]);
            }
        }
        // a call per line, its arguments as on the command line ("#" starts a comment), each writing its
        // own files; at most max_worker_count threads (capped before it becomes a count)
        BatchCalls batch = {argv[2], {}};
        if (!failed() && !read_content_lines(argv[2], &call, &batch.calls))
        {
            fail("cannot open batch file: %s", argv[2]);
        }
        const u64 failed_calls = failed() ? 0
                                          : run_items(run_batch_call, &batch, batch.calls.count,
                                                      (u64)minimum(threads, (f64)max_worker_count));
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
              "  CALCULATION: none for a run, or geometry, core_from_skin, deb (the energy budget alone,\n"
              "    from a table of body temperatures), place (the table of the\n"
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
