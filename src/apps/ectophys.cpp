// The model as a C library (ectophys.h): what a calculation is given, collected by name in the
// call; the calculations of run/simulation.h and of behaviour; the result read back by column.
// Used by R (r_glue.c, compiled with it into one shared object) and, as bin/libectophys.so,
// by any language that calls C. Not part of the command-line program.

#include "ectophys.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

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
    EnvironmentColumns environment;
    bool microclimate_given;
    ClimateValues climate;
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
    LifeCycle *cycle = &call->cycle;
    if (cycle->period_count == array_count(cycle->periods))
    {
        fail("life cycle: at most %d periods", (s32)array_count(cycle->periods));
        return leave_call(call);
    }
    Period *period = &cycle->periods[cycle->period_count++];
    if (!copy_name(period->name, max_name_size, name))
    {
        fail("life cycle: the name of a period is longer than %d characters", (s32)max_name_size - 1);
        return leave_call(call);
    }
    period->parameters = default_parameters();
    period->days = read_number_ranges(days, "life cycle: days", &call->arena);
    period->hours_of_day = read_number_ranges(hours_of_day, "life cycle: hours_of_day", &call->arena);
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
    if (period->stage_count == Stage_count)
    {
        fail("period %s: at most %d stages", period->name, (s32)Stage_count);
        return leave_call(call);
    }
    period->stages[period->stage_count++] = parse_stage(stage);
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
    EnvironmentColumn *column = named_column(&call->environment, copy_text(&call->arena, name));
    if (column)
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
    const char *section = "";
    Parameters checked = default_parameters();
    u64 count = 0;
    for (u64 i = 0; i < lines.count && !failed(); ++i)
    {
        const ValueLine *line = &lines.lines[i];
        if (!line->key)
        {
            section = line->value;
            continue;
        }
        // a key of a period's own (when it holds) is not a parameter
        const bool selection = strncmp(section, "period ", 7) == 0 && is_period_selection(line->key);
        if (!selection)
        {
            set_parameter_line(&checked, path, line, 0, &call->arena);
        }
        sections[count] = section;
        keys[count] = line->key;
        values[count] = line->value;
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
    if (call->microclimate_given)
    {
        const Microclimate climate = microclimate_from_values(&call->climate);
        if (failed())
        {
            return leave_call(call);
        }
        const SimulationResult result = run_simulation(cycle, &climate, &call->arena);
        if (!failed())
        {
            store_result(call, &result);
        }
        return leave_call(call);
    }
    if (!call->environment_given)
    {
        fail("a run needs an environment or a microclimate");
        return leave_call(call);
    }
    const SimulationResult result = run_simulation(cycle, &call->environment, &call->arena);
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

extern "C" int ectophys_place_environment(EctophysCall *call)
{
    if (!enter_call(call))
    {
        return 1;
    }
    clear_result(call);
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

extern "C" int ectophys_explain_behaviour(EctophysCall *call, double day_of_year, double hour,
                                          double temperature_core_C, double hydration, const char *microhabitat,
                                          double shade_percent, double water_depth_fraction,
                                          double time_since_contact_s)
{
    if (!enter_call(call))
    {
        return 1;
    }
    clear_result(call);
    const Microclimate climate = microclimate_from_values(&call->climate);
    if (failed())
    {
        return leave_call(call);
    }
    // the moment, NaN (or no microhabitat) for the defaults
    DecisionMoment now = default_decision_moment();
    now.day_of_year = day_of_year;
    now.hour = hour;
    now.temperature_core_C = temperature_core_C;
    if (!isnan(hydration))
    {
        now.hydration = hydration;
    }
    if (microhabitat && microhabitat[0])
    {
        now.microhabitat = copy_text(&call->arena, microhabitat);
    }
    if (!isnan(shade_percent))
    {
        now.shade_percent = shade_percent;
    }
    if (!isnan(water_depth_fraction))
    {
        now.water_depth_fraction = water_depth_fraction;
    }
    if (!isnan(time_since_contact_s))
    {
        now.time_since_contact_s = time_since_contact_s;
    }
    const SimulationResult result = explain_decision(&call->animal, &climate, &now, &call->arena);
    if (failed())
    {
        return leave_call(call);
    }
    store_result(call, &result);
    call->steps = result.steps;
    call->step_count = result.step_count;
    call->place = result.info_count > 0 ? result.info[0].value : "";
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
    const char *const names[] = {"name", "kind", "type", "group", "default", "description"};
    const char **fields[array_count(names)];
    for (u64 j = 0; j < array_count(names); ++j)
    {
        fields[j] = push_array(arena, const char *, rows);
    }
    for (u64 i = 0; i < rows; ++i)
    {
        // six fields between tabs, the description last (it has no tab)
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
