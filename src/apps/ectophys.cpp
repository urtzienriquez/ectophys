// The model as a C library (ectophys.h): what a calculation is given, collected by name in the
// call; the calculations of run/simulation.h and of behaviour; the result read back by column.
// Used by R (r_glue.c, compiled with it into one shared object) and, as bin/libectophys.so,
// by any language that calls C. Not part of the command-line program.

#include "ectophys.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <assert.h>
#include <math.h>

#include "../base/threads.h"
#include "../model.cpp" // the whole model (a unity build)

// A column of a result: numbers (the value of row i at numbers[i * stride]) or texts.
struct ResultColumn
{
    const char *name;
    const f64 *numbers;
    u64 stride;
    const char **texts;
};

struct EctophysCall
{
    Arena arena; // everything of the call, the call itself included
    bool failed;
    char error[sizeof(global_error.message)];
    // what a calculation is given
    Parameters animal;
    bool is_life_cycle;
    LifeCycle cycle;
    bool environment_given;
    NamedColumns environment;
    bool microclimate_given;
    ClimateValues climate;
    DecisionMoment moment; // of ectophys_explain_behaviour
    // the result of the last calculation
    ResultColumn columns[256];
    u64 column_count, row_count;
    InfoItem info[64];
    u64 info_count;
    const char *const *steps;
    u64 step_count;
    const char *place;
};

// ---- the error of a call ----

// at the start of a function of the call: false when the call has already failed; the error
// state of the thread is cleared (an error left by another call is not this call's)
static bool enter_call(EctophysCall *call)
{
    if (call->failed)
    {
        return false;
    }
    global_error = {}; // the thread's error: a function of the call starts without one
    return true;
}

// at the end of a function of the call: the error of the thread, if any, becomes the call's;
// 0, or 1 on an error
static s32 leave_call(EctophysCall *call)
{
    if (!failed())
    {
        return 0;
    }
    call->failed = true;
    take_error(call->error, sizeof(call->error));
    return 1;
}

static void clear_result(EctophysCall *call)
{
    call->column_count = 0;
    call->row_count = 0;
    call->info_count = 0;
    call->steps = 0;
    call->step_count = 0;
    call->place = "";
}

extern "C" EctophysCall *ectophys_begin(void)
{
    Arena arena = {};
    EctophysCall *call = push_array(&arena, EctophysCall, 1);
    *call = {};
    call->animal = default_parameters();
    call->moment = default_decision_moment();
    call->place = "";
    call->arena = arena; // from here on, the call's own (the copy above is not used again)
    return call;
}

extern "C" void ectophys_end(EctophysCall *call)
{
    if (!call)
    {
        return;
    }
    Arena arena = call->arena; // the call is in it
    free_arena(&arena);
}

extern "C" const char *ectophys_error(const EctophysCall *call)
{
    return call->failed ? call->error : "";
}

// ---- what a calculation is given ----

extern "C" int ectophys_parameter(EctophysCall *call, const char *key, const char *value)
{
    if (!enter_call(call))
    {
        return 1;
    }
    set_parameter(&call->animal, key, value, &call->arena);
    return leave_call(call);
}

// the first parameter of a stage or period makes the run a life cycle, its stages at the defaults
static void begin_life_cycle(EctophysCall *call)
{
    if (call->is_life_cycle)
    {
        return;
    }
    call->is_life_cycle = true;
    for (u64 i = 0; i < Stage_count; ++i)
    {
        call->cycle.stages[i] = default_parameters();
    }
}

extern "C" int ectophys_life_cycle(EctophysCall *call)
{
    if (!enter_call(call))
    {
        return 1;
    }
    begin_life_cycle(call);
    return leave_call(call);
}

extern "C" int ectophys_stage_parameter(EctophysCall *call, const char *stage, const char *key, const char *value)
{
    if (!enter_call(call))
    {
        return 1;
    }
    begin_life_cycle(call);
    const Stage parsed_stage = parse_stage(stage);
    if (!failed())
    {
        set_parameter(&call->cycle.stages[parsed_stage], key, value, &call->arena);
    }
    return leave_call(call);
}

extern "C" int ectophys_period(EctophysCall *call, const char *name, const char *days, const char *hours_of_day,
                               const double *hours, uint64_t hour_count)
{
    if (!enter_call(call))
    {
        return 1;
    }
    begin_life_cycle(call);
    const Parameters defaults = default_parameters();
    Period *period = add_period(&call->cycle, name, &defaults);
    if (!period)
    {
        return leave_call(call);
    }
    period->days = read_number_ranges(days, "life cycle: days", 1.0, 366.0, &call->arena);
    period->hours_of_day = read_number_ranges(hours_of_day, "life cycle: hours_of_day", 0.0, 23.0, &call->arena);
    period->given_hours = copy_numbers(&call->arena, hours, hour_count);
    return leave_call(call);
}

// the period given last (0: none yet, an error)
static Period *last_period(EctophysCall *call)
{
    if (!call->is_life_cycle || call->cycle.period_count == 0)
    {
        fail("life cycle: no period given yet (ectophys_period)");
        return 0;
    }
    return &call->cycle.periods[call->cycle.period_count - 1];
}

extern "C" int ectophys_period_stage(EctophysCall *call, const char *stage)
{
    if (!enter_call(call))
    {
        return 1;
    }
    Period *period = last_period(call);
    if (!period)
    {
        return leave_call(call);
    }
    add_period_stage(period, stage);
    return leave_call(call);
}

extern "C" int ectophys_period_parameter(EctophysCall *call, const char *key, const char *value)
{
    if (!enter_call(call))
    {
        return 1;
    }
    Period *period = last_period(call);
    if (period)
    {
        set_parameter(&period->parameters, key, value, &call->arena);
    }
    return leave_call(call);
}

extern "C" int ectophys_environment_column(EctophysCall *call, const char *name, const double *values, uint64_t count)
{
    if (!enter_call(call))
    {
        return 1;
    }
    call->environment_given = true;
    if (given_column(&call->environment, name))
    {
        fail("environment column given twice: %s", name);
        return leave_call(call);
    }
    NamedColumn *column = named_column(&call->environment, copy_text(&call->arena, name));
    if (column && !values)
    {
        column->text = "text";
    }
    else if (column)
    {
        const Numbers copy = copy_numbers(&call->arena, values, count);
        column->list.values = (f64 *)copy.values;
        column->list.count = column->list.capacity = copy.count;
    }
    return leave_call(call);
}

extern "C" int ectophys_microclimate(EctophysCall *call, const char *name, const double *values, uint64_t rows,
                                     uint64_t columns)
{
    if (!enter_call(call))
    {
        return 1;
    }
    call->microclimate_given = true;
    // the values, R's or Julia's, copied into the call's memory
    add_climate_value(&call->climate, name, copy_numbers(&call->arena, values, rows * columns).values, rows, columns,
                      &call->arena);
    return leave_call(call);
}

extern "C" int ectophys_microclimate_folder(EctophysCall *call, const char *folder)
{
    if (!enter_call(call))
    {
        return 1;
    }
    call->microclimate_given = true;
    const ClimateValues values = read_microclimate_folder(folder, &call->arena);
    for (u64 i = 0; i < values.count && !failed(); ++i)
    {
        const ClimateValue *value = &values.values[i];
        add_climate_value(&call->climate, value->name, value->values, value->rows, value->columns, &call->arena);
    }
    return leave_call(call);
}

// ---- the calculations ----

// the result of a run or calculation: its columns, row after row, and its reports
static void store_result(EctophysCall *call, const SimulationResult *result)
{
    const u64 columns = result->column_count, rows = result_rows(result);
    for (u64 j = 0; j < columns; ++j)
    {
        ResultColumn *column = &call->columns[j];
        *column = {};
        column->name = result->columns[j];
        if (result->column_kinds[j] == ColumnKind_number)
        {
            column->numbers = result->cells.values + j;
            column->stride = columns;
            continue;
        }
        column->texts = push_array(&call->arena, const char *, rows);
        for (u64 i = 0; i < rows; ++i)
        {
            column->texts[i] = cell_text(result, i, j, &call->arena);
        }
    }
    call->column_count = columns;
    call->row_count = rows;
    for (u64 i = 0; i < result->info_count; ++i)
    {
        call->info[i] = result->info[i];
    }
    call->info_count = result->info_count;
}

static void add_texts(EctophysCall *call, const char *name, const char **texts)
{
    assert(call->column_count < array_count(call->columns));
    ResultColumn *column = &call->columns[call->column_count++];
    *column = {};
    column->name = name;
    column->texts = texts;
}

// The text of a value of a file with its numbers (of a number or numbers entry) written as they were
// read, to be read back exactly (17 digits): for R, whose own reading of decimal text can be one
// digit off. Other values as they are.
static const char *value_text_read_exactly(const char *key, const char *value, Arena *arena)
{
    const ParameterEntry *entry = find_entry(key);
    if (!entry || !(same_text(entry->type, "number") || same_text(entry->type, "numbers")))
    {
        return value;
    }
    TextBuilder text = make_text_builder(arena);
    const char *part = value;
    while (*part)
    {
        const char *comma = strchr(part, ',');
        const char *end = comma ? comma : part + strlen(part);
        f64 number = 0.0;
        if (!read_decimal(copy_part(arena, part, (u64)(end - part)), false, &number))
        {
            return value; // not numbers: as written (refused where it is read)
        }
        append_format(&text, "%s%.17g", text.chars[0] ? ", " : "", number);
        part = comma ? comma + 1 : end;
    }
    return text.chars;
}

extern "C" int ectophys_value_file(EctophysCall *call, const char *path)
{
    if (!enter_call(call))
    {
        return 1;
    }
    clear_result(call);
    const ValueLines lines = read_value_lines(path, &call->arena);
    const char **sections = push_array(&call->arena, const char *, lines.count);
    const char **keys = push_array(&call->arena, const char *, lines.count);
    const char **values = push_array(&call->arena, const char *, lines.count);
    const char **selections = push_array(&call->arena, const char *, lines.count);
    // the section of each line: "" before the first; a section once (as the command line reads it)
    const char *section = "";
    bool is_period = false;
    Parameters checked = default_parameters();
    u64 count = 0;
    for (u64 i = 0; i < lines.count && !failed(); ++i)
    {
        const ValueLine *line = &lines.lines[i];
        if (!line->key)
        {
            const LifeCycleSection header = read_section_header(line->value, path, line->number, &call->arena);
            if (failed())
            {
                break;
            }
            is_period = header.is_period;
            TextBuilder text = make_text_builder(&call->arena);
            append_format(&text, "%s %s", is_period ? "period" : "stage",
                          is_period ? header.name : stage_names[header.stage]);
            section = text.chars;
            for (u64 row = 0; row < count; ++row) // the headers' rows before it
            {
                if (keys[row][0] == 0 && same_text(sections[row], section))
                {
                    fail("%s:%d: [%s] is given twice", path, line->number, line->value);
                }
            }
            // the header's own row (an empty key): a section without lines is still one
            sections[count] = section;
            keys[count] = "";
            values[count] = "";
            selections[count++] = "false";
            continue;
        }
        // a key of a period's own (when it holds) is not a parameter
        const bool selection = is_period && is_period_selection(line->key);
        if (!selection)
        {
            set_parameter_line(&checked, path, line, 0, &call->arena);
        }
        sections[count] = section;
        keys[count] = line->key;
        values[count] = selection && same_text(line->key, "hours")
                            ? period_hours_path(path, line->value, &call->arena) // the file as found
                        : selection ? line->value
                                    : value_text_read_exactly(line->key, line->value, &call->arena);
        selections[count++] = selection ? "true" : "false";
    }
    if (failed())
    {
        return leave_call(call);
    }
    add_texts(call, "section", sections);
    add_texts(call, "key", keys);
    add_texts(call, "value", values);
    add_texts(call, "selection", selections);
    call->row_count = count;
    return leave_call(call);
}

// the parameters of the run: of the first stage of a life cycle, or of the animal
extern "C" int ectophys_run(EctophysCall *call)
{
    if (!enter_call(call))
    {
        return 1;
    }
    clear_result(call);
    LifeCycle single = {};
    const LifeCycle *cycle = &call->cycle;
    if (!call->is_life_cycle)
    {
        single = single_set_cycle(&call->animal);
        cycle = &single;
    }
    SimulationResult result = {};
    if (call->microclimate_given)
    {
        const Microclimate climate = microclimate_from_values(&call->climate);
        if (!failed())
        {
            result = run_simulation(cycle, &climate, &call->arena);
        }
    }
    else if (call->environment_given)
    {
        result = run_simulation(cycle, &call->environment, &call->arena);
    }
    else
    {
        fail("a run needs an environment or a microclimate");
    }
    if (!failed())
    {
        store_result(call, &result);
    }
    return leave_call(call);
}

struct PreparedCalls
{
    EctophysCall *const *calls;
    u64 count;
    u64 failed_count[max_worker_count]; // per worker
};

// the calls first, first + step, ... (PreparedCalls; a worker)
static void run_prepared_calls(void *data, u64 first, u64 step)
{
    PreparedCalls *prepared = (PreparedCalls *)data;
    for (u64 i = first; i < prepared->count; i += step)
    {
        prepared->failed_count[first] += ectophys_run(prepared->calls[i]) != 0;
    }
}

extern "C" uint64_t ectophys_run_calls(EctophysCall *const *calls, uint64_t count, uint64_t threads)
{
    PreparedCalls prepared = {calls, count, {}};
    const u64 workers = worker_count(threads, count);
    run_workers(run_prepared_calls, &prepared, workers);
    u64 failed_calls = 0;
    for (u64 worker = 0; worker < workers; ++worker)
    {
        failed_calls += prepared.failed_count[worker];
    }
    return failed_calls;
}

extern "C" int ectophys_body_geometry(EctophysCall *call, const double *standard_masses_g, uint64_t count)
{
    if (!enter_call(call))
    {
        return 1;
    }
    clear_result(call);
    // none: the mass of the parameters
    const Numbers masses = count > 0 ? copy_numbers(&call->arena, standard_masses_g, count)
                                     : copy_numbers(&call->arena, &call->animal.standard_mass_g, 1);
    const SimulationResult result = run_body_geometry(&call->animal, &masses, &call->arena);
    if (!failed())
    {
        store_result(call, &result);
    }
    return leave_call(call);
}

extern "C" int ectophys_core_from_skin(EctophysCall *call)
{
    if (!enter_call(call))
    {
        return 1;
    }
    clear_result(call);
    if (!call->environment_given)
    {
        fail("core_from_skin needs a table of the environment (with temperature_skin_C)");
        return leave_call(call);
    }
    const EnvironmentTable table = environment_table(&call->environment, false, true, &call->arena);
    if (failed())
    {
        return leave_call(call);
    }
    const SimulationResult result = run_core_from_skin(&call->animal, &table, &call->arena);
    if (!failed())
    {
        store_result(call, &result);
    }
    return leave_call(call);
}

extern "C" int ectophys_period_hours_file(EctophysCall *call, const char *path)
{
    if (!enter_call(call))
    {
        return 1;
    }
    clear_result(call);
    NamedColumns columns = {};
    NamedColumn *hours = named_column(&columns, "hours");
    const Numbers given = read_period_hours(path, &call->arena);
    if (!failed())
    {
        hours->list = {(f64 *)given.values, given.count, given.count};
        const SimulationResult result = columns_result(&columns, &call->arena);
        store_result(call, &result);
    }
    return leave_call(call);
}

// ---- a microclimate folder, as the command line reads it (read_microclimate_folder) ----

// "name = value" lines of the values of a kind that differ from their defaults, in the arena
static const char *changed_values_text(const Parameters *pars, const char *kind, Arena *arena)
{
    const Parameters defaults = default_parameters();
    TextBuilder out = make_text_builder(arena);
    for (u64 entry_index = 0; entry_index < array_count(entry_table); ++entry_index)
    {
        const ParameterEntry *entry = &entry_table[entry_index];
        if (!same_text(entry->kind, kind))
        {
            continue;
        }
        TextBuilder value = make_text_builder(arena), default_value = make_text_builder(arena);
        entry->get(pars, &value);
        entry->get(&defaults, &default_value);
        if (!same_text(value.chars, default_value.chars))
        {
            append_format(&out, "%s = %s\n", entry->name, value.chars);
        }
    }
    return out.chars;
}

// A CSV file of columns (header: names): value j's column column_of[j] (0 for a value of one column), its
// numbers as read back exactly
static void write_columns(const char *path, const char *const *names, const ClimateValue *const *values,
                          const u64 *column_of, u64 count, u64 rows)
{
    FILE *file = fopen(path, "wb");
    if (!file)
    {
        fail("cannot write %s", path);
        return;
    }
    for (u64 j = 0; j < count; ++j)
    {
        fprintf(file, "%s%s", j ? "," : "", names[j]);
    }
    fputc('\n', file);
    for (u64 i = 0; i < rows; ++i)
    {
        for (u64 j = 0; j < count; ++j)
        {
            // a table is stored column after column
            fprintf(file, "%s%.17g", j ? "," : "", values[j]->values[column_of[j] * values[j]->rows + i]);
        }
        fputc('\n', file);
    }
    const bool written = !ferror(file);
    if (fclose(file) != 0 || !written) // a full disk or a quota: not a file cut short
    {
        fail("cannot write %s", path);
    }
}

// The values written into a folder (that exists), as read_microclimate_folder reads them; the file
// of a table not given is removed (left from an earlier write, it would be read back)
static void write_microclimate_folder(const ClimateValues *given, const char *folder, Arena *arena)
{
    // as read_microclimate_folder reads it: the numbers of the site, the depths (and the soil's
    // hydraulics at each), a file for each table, and the hourly values in climate.csv
    const char *const site_names[] = {"elevation_m", "ground_reflectivity", "diffuse_fraction"};
    const char *names[3][64];
    const ClimateValue *columns[3][64];
    u64 counts[3] = {}, rows[3] = {1, 0, 0};
    const u64 column_of[64] = {};
    const char *const files[] = {"site.csv", "depths_cm.csv", "climate.csv"};
    const ClimateValue *depths = climate_value(given, "depths_cm");
    for (u64 v = 0; v < given->count && !failed(); ++v)
    {
        const ClimateValue *value = &given->values[v];
        if (value->rows * value->columns == 0) // given empty: not given
        {
            continue;
        }
        if (is_climate_table(value->name)) // a column per node: its depth (cm), or in the pond its depth fraction
        {
            const char **node_names = push_array(arena, const char *, value->columns);
            const ClimateValue **node_values = push_array(arena, const ClimateValue *, value->columns);
            u64 *nodes = push_array(arena, u64, value->columns);
            for (u64 j = 0; j < value->columns; ++j)
            {
                TextBuilder text = make_text_builder(arena);
                if (same_text(value->name, "temperature_water_profile_C"))
                {
                    append_format(&text, "fraction_%s",
                                  exact_number_text(value->columns > 1 ? j / (f64)(value->columns - 1) : 0.0).chars);
                }
                else
                {
                    append_format(&text, "%scm",
                                  exact_number_text(depths && j < depths->rows ? depths->values[j] : (f64)j).chars);
                }
                node_names[j] = text.chars;
                node_values[j] = value;
                nodes[j] = j;
            }
            write_columns(folder_file(folder, table_file(value->name, arena), arena), node_names, node_values, nodes,
                          value->columns, value->rows);
            continue;
        }
        const u64 f = name_in_list(value->name, site_names, array_count(site_names)) ? 0
                      : same_text(value->name, "depths_cm") ||
                              name_in_list(value->name, campbell_soil_names, array_count(campbell_soil_names))
                          ? 1
                          : 2;
        names[f][counts[f]] = value->name;
        columns[f][counts[f]++] = value;
        rows[f] = value->rows;
    }
    for (u64 f = 0; f < array_count(files) && !failed(); ++f)
    {
        write_columns(folder_file(folder, files[f], arena), names[f], columns[f], column_of, counts[f], rows[f]);
    }
    const ClimateTableNames tables = climate_table_names();
    for (u64 i = 0; i < tables.count && !failed(); ++i)
    {
        const ClimateValue *table = climate_value(given, tables.names[i]);
        if (!table || table->rows * table->columns == 0)
        {
            remove(folder_file(folder, table_file(tables.names[i], arena), arena)); // none there: nothing to do
        }
    }
}

extern "C" int ectophys_write_microclimate_folder(EctophysCall *call, const char *folder)
{
    if (!enter_call(call))
    {
        return 1;
    }
    if (!call->microclimate_given)
    {
        fail("a microclimate folder is written from a microclimate");
        return leave_call(call);
    }
    microclimate_from_values(&call->climate); // as a run reads it: nothing written that it refuses
    check_parameter_values(&call->animal);    // the conditions too
    if (failed())
    {
        return leave_call(call);
    }
    write_microclimate_folder(&call->climate, folder, &call->arena);
    if (failed())
    {
        return leave_call(call);
    }
    // the conditions that differ from their defaults (the latitude, ...)
    const char *path = folder_file(folder, "environment.txt", &call->arena);
    const char *text = changed_values_text(&call->animal, "environment", &call->arena);
    FILE *file = fopen(path, "wb");
    bool written = false;
    if (file)
    {
        written = fputs(text, file) >= 0;
        written = fclose(file) == 0 && written;
    }
    if (!written)
    {
        fail("cannot write %s", path);
    }
    return leave_call(call);
}

extern "C" int ectophys_place_environment(EctophysCall *call)
{
    if (!enter_call(call))
    {
        return 1;
    }
    clear_result(call);
    if (!call->microclimate_given)
    {
        fail("the environment of a place comes from a microclimate");
        return leave_call(call);
    }
    const Microclimate climate = microclimate_from_values(&call->climate);
    if (failed())
    {
        return leave_call(call);
    }
    const SimulationResult result = run_place_environment(&call->animal, &climate, &call->arena);
    if (!failed())
    {
        store_result(call, &result);
    }
    return leave_call(call);
}

extern "C" int ectophys_moment(EctophysCall *call, const char *name, const char *value)
{
    if (!enter_call(call))
    {
        return 1;
    }
    set_moment_value(&call->moment, name, value, &call->arena);
    return leave_call(call);
}

extern "C" int ectophys_explain_behaviour(EctophysCall *call)
{
    if (!enter_call(call))
    {
        return 1;
    }
    clear_result(call);
    if (!call->microclimate_given)
    {
        fail("a decision to explain needs a microclimate (the places to choose from)");
        return leave_call(call);
    }
    const Microclimate climate = microclimate_from_values(&call->climate);
    if (failed())
    {
        return leave_call(call);
    }
    const SimulationResult result = explain_decision(&call->animal, &climate, &call->moment, &call->arena);
    if (failed())
    {
        return leave_call(call);
    }
    store_result(call, &result);
    call->steps = result.steps;
    call->step_count = result.step_count;
    for (u64 i = 0; i < result.info_count; ++i) // the place chosen, by its name in the run information
    {
        if (same_text(result.info[i].name, "chosen"))
        {
            call->place = result.info[i].value;
        }
    }
    return leave_call(call);
}

extern "C" int ectophys_check_values(EctophysCall *call, const char *kind, const char *const *names, uint64_t count,
                                     const char *caller)
{
    if (!enter_call(call))
    {
        return 1;
    }
    if (!same_text(kind, "parameters") && !same_text(kind, "settings") && !same_text(kind, "environment"))
    {
        fail("ectophys_check_values: kind must be parameters, settings or environment, not %s", kind);
        return leave_call(call);
    }
    for (u64 i = 0; i < count && !failed(); ++i)
    {
        for (u64 j = 0; j < i; ++j)
        {
            if (same_text(names[i], names[j]))
            {
                fail("%s: given more than once: %s", caller, names[i]);
                return leave_call(call);
            }
        }
        check_value_name(names[i], kind, caller);
    }
    return leave_call(call);
}

extern "C" int ectophys_parameter_table(EctophysCall *call)
{
    if (!enter_call(call))
    {
        return 1;
    }
    clear_result(call);
    Arena *arena = &call->arena;
    const Parameters defaults = default_parameters();
    const TextList lines = split_text(arena, parameter_table(&defaults, arena), '\n');
    const u64 rows = lines.count - 1; // after the header
    const char *const names[] = {"name", "kind", "type", "group", "hourly", "default", "description"};
    const char **fields[array_count(names)];
    for (u64 j = 0; j < array_count(names); ++j)
    {
        fields[j] = push_array(arena, const char *, rows);
    }
    for (u64 i = 0; i < rows; ++i)
    {
        // the fields between tabs, the description last (it has no tab)
        const TextList field = split_text(arena, lines.texts[i + 1], '\t');
        assert(field.count == array_count(names));
        for (u64 j = 0; j < array_count(names); ++j)
        {
            fields[j][i] = field.texts[j];
        }
    }
    for (u64 j = 0; j < array_count(names); ++j)
    {
        add_texts(call, names[j], fields[j]);
    }
    call->row_count = rows;
    return leave_call(call);
}

// ---- the result ----

extern "C" uint64_t ectophys_result_rows(const EctophysCall *call)
{
    return call->row_count;
}

extern "C" uint64_t ectophys_result_columns(const EctophysCall *call)
{
    return call->column_count;
}

extern "C" const char *ectophys_result_name(const EctophysCall *call, uint64_t column)
{
    return column < call->column_count ? call->columns[column].name : "";
}

extern "C" int ectophys_result_is_text(const EctophysCall *call, uint64_t column)
{
    return column < call->column_count && call->columns[column].texts != 0;
}

extern "C" void ectophys_result_numbers(const EctophysCall *call, uint64_t column, double *values)
{
    if (column >= call->column_count)
    {
        return;
    }
    const ResultColumn *result = &call->columns[column];
    for (u64 i = 0; i < call->row_count; ++i)
    {
        values[i] = result->texts ? NAN : result->numbers[i * result->stride];
    }
}

extern "C" const char *ectophys_result_text(const EctophysCall *call, uint64_t column, uint64_t row)
{
    if (column >= call->column_count || row >= call->row_count || !call->columns[column].texts)
    {
        return "";
    }
    return call->columns[column].texts[row];
}

extern "C" uint64_t ectophys_result_info_count(const EctophysCall *call)
{
    return call->info_count;
}

extern "C" const char *ectophys_result_info_name(const EctophysCall *call, uint64_t index)
{
    return index < call->info_count ? call->info[index].name : "";
}

extern "C" const char *ectophys_result_info_value(const EctophysCall *call, uint64_t index)
{
    return index < call->info_count ? call->info[index].value : "";
}

extern "C" uint64_t ectophys_explanation_step_count(const EctophysCall *call)
{
    return call->step_count;
}

extern "C" const char *ectophys_explanation_step(const EctophysCall *call, uint64_t index)
{
    return index < call->step_count ? call->steps[index] : "";
}

extern "C" const char *ectophys_explanation_place(const EctophysCall *call)
{
    return call->place;
}
