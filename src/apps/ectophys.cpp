// The model as a C library (ectophys.h): what a calculation is given, collected by name in the
// call; the calculations of run/simulation.h; the result read back by column.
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
    const Parameters defaults = default_parameters();
    call->cycle = single_set_cycle(&defaults);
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
    set_period_selection(period, "days", days, "life cycle", &call->arena);
    set_period_selection(period, "hours_of_day", hours_of_day, "life cycle", &call->arena);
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
        const F64Array copy = copy_numbers(&call->arena, values, count);
        column->list.numbers = (f64 *)copy.numbers;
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
    add_climate_value(&call->climate, name, copy_numbers(&call->arena, values, rows * columns).numbers, rows, columns,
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

// whether the call was given what a calculation other than a run takes (given_what_it_takes)
static bool takes(const EctophysCall *call, const char *calculation, bool microclimate)
{
    return given_what_it_takes(calculation, microclimate,
                               microclimate ? call->microclimate_given : call->environment_given, call->is_life_cycle);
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
            column->numbers = result->cells.numbers + j;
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

// the result stored unless the calculation failed, and the call left
static s32 leave_with_result(EctophysCall *call, const SimulationResult *result)
{
    if (!failed())
    {
        store_result(call, result);
    }
    return leave_call(call);
}

static void add_texts(EctophysCall *call, const char *name, const char **texts)
{
    assert(call->column_count < array_count(call->columns));
    ResultColumn *column = &call->columns[call->column_count++];
    *column = {};
    column->name = name;
    column->texts = texts;
}

// The lines of a parameter file (key, value) or of a life cycle file (also each line's section and
// whether it is a key of selection), as text rows, their keys checked as the command line does
// and their values written to be read back exactly (exact_value_text).
static int file_rows(EctophysCall *call, const char *path, bool life_cycle)
{
    if (!enter_call(call))
    {
        return 1;
    }
    clear_result(call);
    if (!life_cycle)
    {
        read_plain_value_lines(path, &call->arena); // fails on a section
    }
    const LifeCycleFile file = failed() ? LifeCycleFile{} : read_life_cycle_file(path, &call->arena);
    if (failed())
    {
        return leave_call(call);
    }
    // a row per line, and one per section's header (an empty key: a section without lines is still one)
    const u64 most = file.count + file.section_count;
    const char **sections = push_array(&call->arena, const char *, most);
    const char **keys = push_array(&call->arena, const char *, most);
    const char **values = push_array(&call->arena, const char *, most);
    const char **selections = push_array(&call->arena, const char *, most);
    const char **section_names = push_array(&call->arena, const char *, file.section_count);
    for (u64 s = 0; s < file.section_count; ++s)
    {
        const LifeCycleSection *section = &file.sections[s];
        TextBuilder text = make_text_builder(&call->arena);
        append_format(&text, "%s %s", section->is_period ? "period" : "stage",
                      section->is_period ? section->name : Stage_names[section->stage]);
        section_names[s] = text.chars;
    }
    Parameters checked = default_parameters();
    u64 count = 0;
    s32 section = -1;
    for (u64 i = 0; i < file.count || section + 1 < (s32)file.section_count;)
    {
        const LifeCycleLine *line = i < file.count ? &file.lines[i] : 0;
        if (!line || line->section > section) // the next section's header
        {
            ++section;
            sections[count] = section_names[section];
            keys[count] = values[count] = "";
            selections[count++] = "false";
            continue;
        }
        if (!line->is_selection)
        {
            set_parameter_line(&checked, path, &line->line, 0, &call->arena);
        }
        sections[count] = line->section < 0 ? "" : section_names[line->section];
        keys[count] = line->line.key;
        values[count] =
            line->is_selection ? line->line.value : exact_value_text(line->line.key, line->line.value, &call->arena);
        selections[count++] = line->is_selection ? "true" : "false";
        ++i;
        if (failed())
        {
            return leave_call(call);
        }
    }
    if (life_cycle)
    {
        add_texts(call, "section", sections);
    }
    add_texts(call, "key", keys);
    add_texts(call, "value", values);
    if (life_cycle)
    {
        add_texts(call, "selection", selections);
    }
    call->row_count = count;
    return leave_call(call);
}

extern "C" int ectophys_value_file(EctophysCall *call, const char *path)
{
    return file_rows(call, path, false);
}

extern "C" int ectophys_life_cycle_rows(EctophysCall *call, const char *path)
{
    return file_rows(call, path, true);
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
    return leave_with_result(call, &result);
}

extern "C" int ectophys_run_deb(EctophysCall *call)
{
    if (!enter_call(call))
    {
        return 1;
    }
    clear_result(call);
    const SimulationResult result = takes(call, "deb", false)
                                        ? run_energy_budget(&call->animal, &call->environment, &call->arena)
                                        : SimulationResult{};
    return leave_with_result(call, &result);
}

// the run of one of the calls; true when it failed (its error in the call)
static bool run_prepared_call(void *data, u64 item)
{
    EctophysCall *const *calls = (EctophysCall *const *)data;
    return ectophys_run(calls[item]) != 0;
}

extern "C" uint64_t ectophys_run_calls(EctophysCall *const *calls, uint64_t count, uint64_t threads)
{
    return run_items(run_prepared_call, (void *)calls, count, threads);
}

extern "C" int ectophys_body_geometry(EctophysCall *call, const double *standard_masses_g, uint64_t count)
{
    if (!enter_call(call))
    {
        return 1;
    }
    clear_result(call);
    const F64Array masses = copy_numbers(&call->arena, standard_masses_g, count);
    const SimulationResult result = given_what_it_takes("geometry", false, true, call->is_life_cycle)
                                        ? run_body_geometry(&call->animal, &masses, &call->arena)
                                        : SimulationResult{};
    return leave_with_result(call, &result);
}

extern "C" int ectophys_core_from_skin(EctophysCall *call)
{
    if (!enter_call(call))
    {
        return 1;
    }
    clear_result(call);
    const SimulationResult result = takes(call, "core_from_skin", false)
                                        ? run_core_from_skin(&call->animal, &call->environment, &call->arena)
                                        : SimulationResult{};
    return leave_with_result(call, &result);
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
    const F64Array given = read_period_hours(path, &call->arena);
    hours->list = {(f64 *)given.numbers, given.count, given.count};
    const SimulationResult result = failed() ? SimulationResult{} : columns_result(&columns, &call->arena);
    return leave_with_result(call, &result);
}

extern "C" int ectophys_write_microclimate_folder(EctophysCall *call, const char *folder)
{
    if (!enter_call(call))
    {
        return 1;
    }
    if (!takes(call, "a microclimate folder", true))
    {
        return leave_call(call);
    }
    write_microclimate_folder(&call->climate, &call->animal, folder, &call->arena);
    return leave_call(call);
}

extern "C" int ectophys_place_environment(EctophysCall *call)
{
    if (!enter_call(call))
    {
        return 1;
    }
    clear_result(call);
    const Microclimate climate = takes(call, "place", true) ? microclimate_from_values(&call->climate) : Microclimate{};
    const SimulationResult result =
        failed() ? SimulationResult{} : run_place_environment(&call->animal, &climate, &call->arena);
    return leave_with_result(call, &result);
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
    const Microclimate climate =
        takes(call, "explain", true) ? microclimate_from_values(&call->climate) : Microclimate{};
    const SimulationResult result =
        failed() ? SimulationResult{} : explain_decision(&call->animal, &climate, &call->moment, &call->arena);
    call->steps = result.steps; // none after an error
    call->step_count = result.step_count;
    const char *chosen = info_value(&result, "chosen");
    call->place = chosen ? chosen : "";
    return leave_with_result(call, &result);
}

extern "C" int ectophys_check_values(EctophysCall *call, const char *group, const char *const *names, uint64_t count,
                                     const char *caller)
{
    if (!enter_call(call))
    {
        return 1;
    }
    if (!same_text(group, "animal_parameters") && !same_text(group, "run_settings") &&
        !same_text(group, "environment_conditions"))
    {
        fail("ectophys_check_values: group must be animal_parameters, run_settings or environment_conditions, not %s",
             group);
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
        check_value_name(names[i], group, caller);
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
    const TextArray lines = split_text(arena, parameter_table(&defaults, arena), '\n');
    const u64 rows = lines.count - 1; // after the header
    const char *const names[] = {"name", "group", "type", "topic", "hourly", "default", "description"};
    const char **fields[array_count(names)];
    for (u64 j = 0; j < array_count(names); ++j)
    {
        fields[j] = push_array(arena, const char *, rows);
    }
    for (u64 i = 0; i < rows; ++i)
    {
        // the fields between tabs, the description last (it has no tab)
        const TextArray field = split_text(arena, lines.texts[i + 1], '\t');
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
