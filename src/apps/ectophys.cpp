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

#include "../model.cpp" // the whole model (a unity build)

// A value of the microclimate as given: a number, one value per hour, or a table of hours x
// depths (column after column).
struct ClimateValue
{
    const char *name;
    const f64 *values;
    u64 rows, columns;
};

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
    ClimateValue climate[64];
    u64 climate_count;
    // the result of the last calculation
    ResultColumn columns[256];
    u64 column_count, row_count;
    InfoItem info[64];
    u64 info_count;
    const char *const *steps;
    u64 step_count;
    u64 chosen;
    const char *place;
};

// ---- the error of a call ----

// at the start of a function of the call: false when the call has already failed; the error
// state of the thread is cleared (an error left by another call is not this call's)
static bool enter_call(EctophysCall *call)
{
    if (call->failed)
        return false;
    clear_error();
    return true;
}

// at the end of a function of the call: the error of the thread, if any, becomes the call's;
// 0, or 1 on an error
static s32 leave_call(EctophysCall *call)
{
    if (!failed())
        return 0;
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
    call->chosen = 0;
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
        return;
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
        return 1;
    set_parameter(&call->animal, key, value, &call->arena);
    return leave_call(call);
}

// the first parameter of a stage or period makes the run a life cycle, its stages at the defaults
static void begin_life_cycle(EctophysCall *call)
{
    if (call->is_life_cycle)
        return;
    call->is_life_cycle = true;
    for (u64 i = 0; i < Stage_count; ++i)
        call->cycle.stages[i] = default_parameters();
}

extern "C" int ectophys_life_cycle(EctophysCall *call)
{
    if (!enter_call(call))
        return 1;
    begin_life_cycle(call);
    return leave_call(call);
}

extern "C" int ectophys_stage_parameter(EctophysCall *call, const char *stage, const char *key, const char *value)
{
    if (!enter_call(call))
        return 1;
    begin_life_cycle(call);
    const Stage parsed_stage = parse_stage(stage);
    if (!failed())
        set_parameter(&call->cycle.stages[parsed_stage], key, value, &call->arena);
    return leave_call(call);
}

extern "C" int ectophys_period(EctophysCall *call, const char *name, const double *hours, uint64_t hour_count)
{
    if (!enter_call(call))
        return 1;
    begin_life_cycle(call);
    LifeCycle *cycle = &call->cycle;
    if (cycle->period_count == array_count(cycle->periods))
    {
        fail("life cycle: at most %d periods", (s32)array_count(cycle->periods));
        return leave_call(call);
    }
    Period *period = &cycle->periods[cycle->period_count++];
    if (!copy_name(period->name, name_size, name))
    {
        fail("life cycle: the name of a period is longer than %d characters", (s32)name_size - 1);
        return leave_call(call);
    }
    period->parameters = default_parameters();
    u8 *in_period = push_array(&call->arena, u8, hour_count);
    for (u64 h = 0; h < hour_count; ++h)
        in_period[h] = hours[h] != 0.0;
    period->hours = in_period;
    period->hour_count = hour_count;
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
        return 1;
    Period *period = last_period(call);
    if (!period)
        return leave_call(call);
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
        return 1;
    Period *period = last_period(call);
    if (period)
        set_parameter(&period->parameters, key, value, &call->arena);
    return leave_call(call);
}

extern "C" int ectophys_environment_column(EctophysCall *call, const char *name, const double *values, uint64_t count)
{
    if (!enter_call(call))
        return 1;
    call->environment_given = true;
    if (!is_known_column(name))
        return 0;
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

// the names of the values of a microclimate (struct Microclimate), the sides' after their side
// clang-format off
const char *const climate_names[] = {
    "shade_min_percent", "shade_max_percent", "solar_global_W_m2", "zenith_deg", "elevation_m",
    "ground_reflectivity", "diffuse_fraction", "depths_cm", "temperature_water_profile_C", "water_depth_cm",
    "water_ice_m", "deb_X_surface", "deb_X_retreat", "deb_X_water", "rainfall_mm", "dew_mm_h",
    "drinking_water_available", "day_of_year",
};
const char *const climate_side_names[] = {
    "temperature_air_C", "humidity_air_percent", "wind_speed_m_s", "temperature_sky_C", "soil_temperature_C",
    "soil_air_humidity_percent", "soil_water_potential_J_kg", "soil_thermal_conductivity_W_m_K",
};
// clang-format on

static bool known_climate_value(const char *name)
{
    for (u64 i = 0; i < array_count(climate_names); ++i)
        if (same_text(climate_names[i], name))
            return true;
    const char *const sides[] = {"open_", "shaded_"};
    for (u64 s = 0; s < array_count(sides); ++s)
    {
        const u64 length = strlen(sides[s]);
        if (strncmp(name, sides[s], length) != 0)
            continue;
        for (u64 i = 0; i < array_count(climate_side_names); ++i)
            if (same_text(climate_side_names[i], name + length))
                return true;
    }
    return false;
}

extern "C" int ectophys_microclimate(EctophysCall *call, const char *name, const double *values, uint64_t rows,
                                     uint64_t columns)
{
    if (!enter_call(call))
        return 1;
    call->microclimate_given = true;
    if (!known_climate_value(name))
        return 0;
    for (u64 i = 0; i < call->climate_count; ++i)
    {
        if (same_text(call->climate[i].name, name))
        {
            fail("microclimate: %s given twice", name);
            return leave_call(call);
        }
    }
    if (call->climate_count == array_count(call->climate))
    {
        fail("microclimate: at most %d values", (s32)array_count(call->climate));
        return leave_call(call);
    }
    ClimateValue *value = &call->climate[call->climate_count++];
    value->name = copy_text(&call->arena, name);
    value->values = copy_numbers(&call->arena, values, rows * columns).values;
    value->rows = rows;
    value->columns = columns;
    return leave_call(call);
}

// ---- the microclimate, from its values ----

static const ClimateValue *climate_value(const EctophysCall *call, const char *name)
{
    for (u64 i = 0; i < call->climate_count; ++i)
        if (same_text(call->climate[i].name, name))
            return &call->climate[i];
    return 0;
}

// the values of a name, every one (none when it was not given)
static Numbers climate_numbers(const EctophysCall *call, const char *name)
{
    const ClimateValue *value = climate_value(call, name);
    if (!value)
        return {};
    Numbers numbers = {value->values, value->rows * value->columns};
    return numbers;
}

// a table with one row per hour and one column per node (none when it was not given)
static DepthTable climate_depth_table(const EctophysCall *call, const char *name)
{
    const ClimateValue *value = climate_value(call, name);
    if (!value)
        return {};
    DepthTable table = {};
    table.values = value->values;
    table.depth_count = value->columns;
    table.hour_count = value->rows;
    return table;
}

static f64 climate_number(const EctophysCall *call, const char *name)
{
    const ClimateValue *value = climate_value(call, name);
    if (!value || value->rows * value->columns != 1)
    {
        fail("microclimate: %s needs one number", name);
        return NAN;
    }
    return value->values[0];
}

// the name of an element of one side of the microclimate (open or shaded), in text
static const char *microclimate_element_name(char *text, u64 size, const char *side, const char *element)
{
    snprintf(text, size, "%s_%s", side, element);
    return text;
}

// a vector of the microclimate with one value per hour (or none, when it may be absent)
static bool check_hourly(const Numbers *values, const char *name, u64 hours, bool needed)
{
    if (values->count == hours || (!needed && values->count == 0))
        return true;
    fail("microclimate: %s needs one value per hour (%s), not %s", name, count_text(hours).chars,
         count_text(values->count).chars);
    return false;
}

// a soil table of the microclimate with one row per hour and one column per depth (or none)
static bool check_soil_table(const DepthTable *table, const char *name, u64 hours, u64 depths, bool needed)
{
    if ((table->hour_count == hours && table->depth_count == depths) || (!needed && table->depth_count == 0))
        return true;
    fail("microclimate: %s needs one row per hour (%s) and one column per depth of depths_cm (%s), not %s x %s", name,
         count_text(hours).chars, count_text(depths).chars, count_text(table->hour_count).chars,
         count_text(table->depth_count).chars);
    return false;
}

// The microclimate of the values given, checked: every hourly value and table has the hours of
// solar_global_W_m2, every soil table the depths of depths_cm.
static Microclimate microclimate_from_values(const EctophysCall *call)
{
    Microclimate climate = {};
    climate.shade_min_percent = climate_numbers(call, "shade_min_percent");
    climate.shade_max_percent = climate_numbers(call, "shade_max_percent");
    climate.solar_global_W_m2 = climate_numbers(call, "solar_global_W_m2");
    climate.zenith_deg = climate_numbers(call, "zenith_deg");
    climate.elevation_m = climate_number(call, "elevation_m");
    climate.ground_reflectivity = climate_number(call, "ground_reflectivity");
    climate.diffuse_fraction = climate_number(call, "diffuse_fraction");
    if (failed())
        return {};
    climate.depths_cm = climate_numbers(call, "depths_cm");
    // the pond (optional): water temperature at evenly spaced depth fractions (hour x point) and depth
    climate.temperature_water_profile_C = climate_depth_table(call, "temperature_water_profile_C");
    climate.water_depth_cm = climate_numbers(call, "water_depth_cm");
    climate.water_ice_m = climate_numbers(call, "water_ice_m");
    if (climate.temperature_water_profile_C.depth_count > 0 &&
        climate.temperature_water_profile_C.hour_count != climate.solar_global_W_m2.count)
    {
        fail("temperature_water_profile_C needs one row per hour of the microclimate");
        return {};
    }
    if ((!(climate.water_depth_cm.count == 0) || !(climate.water_ice_m.count == 0)) &&
        climate.temperature_water_profile_C.depth_count == 0)
    {
        fail("water_depth_cm and water_ice_m need the water temperatures of the pond (temperature_water_profile_C)");
        return {};
    }
    const Numbers *const pond_columns[] = {&climate.water_depth_cm, &climate.water_ice_m};
    for (u64 i = 0; i < array_count(pond_columns); ++i)
    {
        const Numbers *hourly = pond_columns[i];
        if (hourly->count > 0 && hourly->count != climate.solar_global_W_m2.count)
        {
            fail("water_depth_cm and water_ice_m need one value per hour of the microclimate");
            return {};
        }
    }
    // the food density per hour of each kind of place (optional)
    climate.deb_X_surface = climate_numbers(call, "deb_X_surface");
    climate.deb_X_retreat = climate_numbers(call, "deb_X_retreat");
    climate.deb_X_water = climate_numbers(call, "deb_X_water");
    const Numbers *const food_columns[] = {&climate.deb_X_surface, &climate.deb_X_retreat, &climate.deb_X_water};
    for (u64 i = 0; i < array_count(food_columns); ++i)
    {
        const Numbers *food = food_columns[i];
        if (food->count > 0 && food->count != climate.solar_global_W_m2.count)
        {
            fail("an hourly food density needs one value per hour of the microclimate");
            return {};
        }
    }
    // drinking (optional): the rain of the hour, the dew fall and the water to drink given
    climate.rainfall_mm = climate_numbers(call, "rainfall_mm");
    climate.dew_mm_h = climate_numbers(call, "dew_mm_h");
    climate.drinking_water_available = climate_numbers(call, "drinking_water_available");
    const Numbers *const water_columns[] = {&climate.rainfall_mm, &climate.dew_mm_h, &climate.drinking_water_available};
    for (u64 i = 0; i < array_count(water_columns); ++i)
    {
        const Numbers *hourly = water_columns[i];
        if (hourly->count > 0 && hourly->count != climate.solar_global_W_m2.count)
        {
            fail("the rain, the dew and the water to drink need one value per hour of the microclimate");
            return {};
        }
    }
    climate.day_of_year = climate_numbers(call, "day_of_year");
    if (!(climate.day_of_year.count == 0) && climate.day_of_year.count != climate.solar_global_W_m2.count)
    {
        fail("the day of the year needs one value per hour of the microclimate");
        return {};
    }
    const u64 hours = climate.solar_global_W_m2.count, depths = climate.depths_cm.count;
    if (hours == 0 || depths == 0)
    {
        fail("microclimate: solar_global_W_m2 and depths_cm need at least one value");
        return {};
    }
    if (!check_hourly(&climate.zenith_deg, "zenith_deg", hours, true) ||
        !check_hourly(&climate.shade_min_percent, "shade_min_percent", hours, true) ||
        !check_hourly(&climate.shade_max_percent, "shade_max_percent", hours, true))
        return {};
    const char *const sides[] = {"open", "shaded"};
    for (u64 side_index = 0; side_index < array_count(sides); ++side_index)
    {
        const char *side = sides[side_index];
        SurfaceWeather *weather = &(side_index == 0 ? climate.open : climate.shaded);
        SoilProfile *soil = &(side_index == 0 ? climate.open_soil : climate.shaded_soil);
        char name[64]; // the element of the side, as open_temperature_air_C
        weather->temperature_air_C =
            climate_numbers(call, microclimate_element_name(name, sizeof(name), side, "temperature_air_C"));
        weather->humidity_air_percent =
            climate_numbers(call, microclimate_element_name(name, sizeof(name), side, "humidity_air_percent"));
        weather->wind_speed_m_s =
            climate_numbers(call, microclimate_element_name(name, sizeof(name), side, "wind_speed_m_s"));
        weather->temperature_sky_C =
            climate_numbers(call, microclimate_element_name(name, sizeof(name), side, "temperature_sky_C"));
        soil->temperature_C =
            climate_depth_table(call, microclimate_element_name(name, sizeof(name), side, "soil_temperature_C"));
        soil->humidity_air_percent =
            climate_depth_table(call, microclimate_element_name(name, sizeof(name), side, "soil_air_humidity_percent"));
        soil->water_potential_J_kg =
            climate_depth_table(call, microclimate_element_name(name, sizeof(name), side, "soil_water_potential_J_kg"));
        soil->thermal_conductivity_W_m_K = climate_depth_table(
            call, microclimate_element_name(name, sizeof(name), side, "soil_thermal_conductivity_W_m_K"));
        // the open side is needed, the shaded one optional
        const bool needed = side_index == 0;
        const Numbers *const weather_columns[] = {&weather->temperature_air_C, &weather->humidity_air_percent,
                                                  &weather->wind_speed_m_s, &weather->temperature_sky_C};
        const char *const weather_names[] = {"temperature_air_C", "humidity_air_percent", "wind_speed_m_s",
                                             "temperature_sky_C"};
        for (u64 i = 0; i < array_count(weather_columns); ++i)
        {
            if (!check_hourly(weather_columns[i], microclimate_element_name(name, sizeof(name), side, weather_names[i]),
                              hours, needed))
                return {};
        }
        const DepthTable *const soil_tables[] = {&soil->temperature_C, &soil->humidity_air_percent,
                                                 &soil->water_potential_J_kg, &soil->thermal_conductivity_W_m_K};
        const char *const soil_names[] = {"soil_temperature_C", "soil_air_humidity_percent",
                                          "soil_water_potential_J_kg", "soil_thermal_conductivity_W_m_K"};
        for (u64 i = 0; i < array_count(soil_tables); ++i)
        {
            if (!check_soil_table(soil_tables[i], microclimate_element_name(name, sizeof(name), side, soil_names[i]),
                                  hours, depths, needed && i == 0))
                return {};
        }
    }
    return climate;
}

// ---- the calculations ----

// the result of a run or calculation: its columns, row after row, and its reports
static void store_result(EctophysCall *call, const SimulationResult *result)
{
    const u64 columns = result->column_count;
    for (u64 j = 0; j < columns; ++j)
    {
        ResultColumn *column = &call->columns[j];
        *column = {};
        column->name = result->columns[j];
        column->numbers = result->cells.values + j;
        column->stride = columns;
    }
    call->column_count = columns;
    call->row_count = result_rows(result);
    for (u64 i = 0; i < result->info_count; ++i)
        call->info[i] = result->info[i];
    call->info_count = result->info_count;
}

// a column of numbers given whole (one value per row)
static void add_numbers(EctophysCall *call, const char *name, const f64 *values)
{
    assert(call->column_count < array_count(call->columns));
    ResultColumn *column = &call->columns[call->column_count++];
    *column = {};
    column->name = name;
    column->numbers = values;
    column->stride = 1;
}

static void add_texts(EctophysCall *call, const char *name, const char **texts)
{
    assert(call->column_count < array_count(call->columns));
    ResultColumn *column = &call->columns[call->column_count++];
    *column = {};
    column->name = name;
    column->texts = texts;
}

// the parameters of the run: of the first stage of a life cycle, or of the animal
static const Parameters *run_parameters(const EctophysCall *call)
{
    return call->is_life_cycle ? &call->cycle.stages[0] : &call->animal;
}

extern "C" int ectophys_run(EctophysCall *call)
{
    if (!enter_call(call))
        return 1;
    clear_result(call);
    const Parameters *pars = run_parameters(call);
    LifeCycle single = {};
    const LifeCycle *cycle = &call->cycle;
    if (!call->is_life_cycle)
    {
        single = single_set_cycle(&call->animal);
        cycle = &single;
    }
    if (call->microclimate_given)
    {
        const Microclimate climate = microclimate_from_values(call);
        if (failed())
            return leave_call(call);
        const SimulationResult result = run_simulation(cycle, &climate, &call->arena);
        if (!failed())
            store_result(call, &result);
        return leave_call(call);
    }
    if (!call->environment_given)
    {
        fail("a run needs an environment or a microclimate");
        return leave_call(call);
    }
    // time is needed by a transient run and mode given; the weather is optional in mode given
    const EnvironmentTable table =
        environment_table(&call->environment,
                          same_text(pars->mode, run_mode_names[RunMode_transient]) ||
                              same_text(pars->mode, run_mode_names[RunMode_given]),
                          !same_text(pars->mode, run_mode_names[RunMode_given]), &call->arena);
    if (failed())
        return leave_call(call);
    const SimulationResult result = run_simulation(cycle, &table, &call->arena);
    if (!failed())
        store_result(call, &result);
    return leave_call(call);
}

extern "C" int ectophys_body_geometry(EctophysCall *call, const double *standard_masses_g, uint64_t count)
{
    if (!enter_call(call))
        return 1;
    clear_result(call);
    const Numbers masses = copy_numbers(&call->arena, standard_masses_g, count);
    const SimulationResult result = run_body_geometry(&call->animal, &masses, &call->arena);
    if (!failed())
        store_result(call, &result);
    return leave_call(call);
}

extern "C" int ectophys_core_from_skin(EctophysCall *call)
{
    if (!enter_call(call))
        return 1;
    clear_result(call);
    const EnvironmentTable table = environment_table(&call->environment, false, true, &call->arena);
    if (failed())
        return leave_call(call);
    const SimulationResult result = run_core_from_skin(&call->animal, &table, &call->arena);
    if (!failed())
        store_result(call, &result);
    return leave_call(call);
}

extern "C" int ectophys_place_environment(EctophysCall *call, const char *microhabitat, double shade_percent,
                                          uint64_t substrate_depth_index, double water_depth_fraction,
                                          const char *water_properties, uint64_t *soil_depth_index)
{
    if (!enter_call(call))
        return 1;
    clear_result(call);
    const Microclimate climate = microclimate_from_values(call);
    if (failed())
        return leave_call(call);
    Place place = {};
    place.microhabitat = parse_microhabitat(microhabitat, &climate, substrate_depth_index);
    place.shade_percent = shade_percent;
    place.water_depth_fraction = water_depth_fraction;
    Parameters pars = default_parameters();
    pars.water_properties = copy_text(&call->arena, water_properties);
    const ModelOptions opts = resolve_options(&pars);
    if (failed())
        return leave_call(call);
    const EnvironmentColumns environment = place_environment(&climate, &place, opts.water_properties, &call->arena);
    if (failed())
        return leave_call(call);
    for (u64 j = 0; j < environment.count; ++j)
        add_numbers(call, environment.columns[j].name, environment.columns[j].list.values);
    call->row_count = environment.count > 0 ? environment.columns[0].list.count : 0;
    if (soil_depth_index)
        *soil_depth_index = place.microhabitat.soil_depth_index;
    return leave_call(call);
}

// a decision with its temporary memory in an arena of its own (its steps, in the call's arena,
// outlive it)
static void explain_behaviour(EctophysCall *call, s64 hour, f64 temperature_core_C, f64 body_mass_kg,
                              const char *microhabitat, f64 shade_percent, f64 water_depth_fraction,
                              f64 time_since_contact_s, Arena *decision)
{
    Arena *arena = &call->arena;
    const Parameters *pars = &call->animal;
    const Microclimate climate = microclimate_from_values(call);
    if (failed())
        return;
    const ModelOptions opts = resolve_options(pars);
    const Habitat habitat = make_habitat(&climate, opts.water_properties, arena);
    ConditionsCache cache = {};
    const Animal animal = make_animal(pars, pars->standard_mass_g);
    if (failed())
        return;
    const BodyInputs inputs = default_body_inputs();
    const BehaviourRules rules = make_behaviour_rules(pars, &animal, &habitat);
    if (failed())
        return;
    Choice current = {};
    current.place.microhabitat = parse_microhabitat(microhabitat, &climate, 0);
    if (failed())
        return;
    current.place.shade_percent = shade_percent;
    current.place.water_depth_fraction = water_depth_fraction;
    current.posture = animal.default_posture;
    BehaviourExplanation *explanation = push_array(arena, BehaviourExplanation, 1);
    *explanation = {};
    explanation->arena = arena;
    BehaviourMemory memory = {};
    memory.arena = decision;
    memory.explanation = explanation;
    const Numbers *times = &habitat.times;
    if (hour < 0 || hour + 1 >= (s64)times->count)
    {
        fail("hour outside the microclimate");
        return;
    }
    const Choice chosen =
        make_choice(&rules, &memory, &animal, &inputs, &habitat, &cache, (s32)hour, times->values[hour],
                    times->values[hour + 1], temperature_core_C, body_mass_kg, &current, time_since_contact_s, 0);
    if (failed())
        return;
    // the options as columns
    const u64 n = explanation->option_count;
    const char **step = push_array(arena, const char *, n);
    const char **place_name = push_array(arena, const char *, n);
    const char **state_name = push_array(arena, const char *, n);
    f64 *const numbers = push_array(arena, f64, 8 * n);
    f64 *shade = numbers, *depth = numbers + n, *orientation = numbers + 2 * n, *temperature = numbers + 3 * n;
    f64 *steady = numbers + 4 * n, *hydration = numbers + 5 * n, *thermal = numbers + 6 * n, *hydric = numbers + 7 * n;
    for (u64 i = 0; i < n; ++i)
    {
        const PredictedChoice *option = &explanation->options[i].option;
        step[i] = explanation->options[i].step;
        const bool retreat = option->choice.place.microhabitat.kind == MicrohabitatKind_retreat;
        const bool in_water = option->choice.place.microhabitat.kind == MicrohabitatKind_water;
        TextBuilder label = make_text_builder(arena);
        if (retreat)
        {
            append_format(&label, "retreat_%s%gcm",
                          option->choice.place.microhabitat.shaded_ground ? "shade_" : "open_",
                          climate.depths_cm.values[option->choice.place.microhabitat.soil_depth_index]);
        }
        else
        {
            append_text(&label, in_water ? "water" : "surface");
        }
        place_name[i] = label.chars;
        shade[i] = retreat || in_water ? NAN : option->choice.place.shade_percent;
        depth[i] = in_water ? option->choice.place.water_depth_fraction : NAN;
        const Orientation posture_orientation = option->choice.posture.orientation;
        orientation[i] = posture_orientation == Orientation_normal_to_sun     ? 1
                         : posture_orientation == Orientation_parallel_to_sun ? 2
                                                                              : 0;
        assert(option->choice.posture.body_state < animal.options.body_state_count);
        state_name[i] = copy_text(arena, animal.options.body_states[option->choice.posture.body_state].name);
        temperature[i] = option->temperature_predicted_C;
        steady[i] = option->temperature_steady_C;
        hydration[i] = option->hydration_predicted;
        thermal[i] = option->temperature_shortfall_C;
        hydric[i] = option->hydration_shortfall;
        // the last prediction of the chosen place (a place can be predicted twice)
        if (same_choice(&option->choice, &chosen))
            call->chosen = i + 1;
    }
    add_texts(call, "step", step);
    add_texts(call, "microhabitat", place_name);
    add_numbers(call, "shade_percent", shade);
    add_numbers(call, "water_depth_fraction", depth);
    add_numbers(call, "orientation", orientation);
    add_texts(call, "body_state", state_name);
    add_numbers(call, "temperature_predicted_C", temperature);
    add_numbers(call, "temperature_steady_C", steady);
    add_numbers(call, "hydration_predicted", hydration);
    add_numbers(call, "temperature_shortfall_C", thermal);
    add_numbers(call, "hydration_shortfall", hydric);
    call->row_count = n;
    call->steps = explanation->steps;
    call->step_count = explanation->step_count;
    call->place = copy_text(arena, describe_choice(&chosen, &climate, &animal.options).chars);
}

extern "C" int ectophys_explain_behaviour(EctophysCall *call, int64_t hour, double temperature_core_C,
                                          double body_mass_kg, const char *microhabitat, double shade_percent,
                                          double water_depth_fraction, double time_since_contact_s)
{
    if (!enter_call(call))
        return 1;
    clear_result(call);
    Arena decision = {}; // the decision's temporary memory: the steps, in the call's arena, outlive it
    explain_behaviour(call, hour, temperature_core_C, body_mass_kg, microhabitat, shade_percent, water_depth_fraction,
                      time_since_contact_s, &decision);
    free_arena(&decision);
    if (failed())
        clear_result(call);
    return leave_call(call);
}

extern "C" int ectophys_parameter_table(EctophysCall *call)
{
    if (!enter_call(call))
        return 1;
    clear_result(call);
    Arena *arena = &call->arena;
    const Parameters defaults = default_parameters();
    const TextList lines = split_text(arena, parameter_table(&defaults, arena), '\n');
    const u64 rows = lines.count - 1; // after the header
    const char *const names[] = {"name", "kind", "type", "group", "default", "description"};
    const char **fields[array_count(names)];
    for (u64 j = 0; j < array_count(names); ++j)
        fields[j] = push_array(arena, const char *, rows);
    for (u64 i = 0; i < rows; ++i)
    {
        // six fields between tabs, the description last (it has no tab)
        const TextList field = split_text(arena, lines.texts[i + 1], '\t');
        assert(field.count == array_count(names));
        for (u64 j = 0; j < array_count(names); ++j)
            fields[j][i] = field.texts[j];
    }
    for (u64 j = 0; j < array_count(names); ++j)
        add_texts(call, names[j], fields[j]);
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
        return;
    const ResultColumn *result = &call->columns[column];
    for (u64 i = 0; i < call->row_count; ++i)
        values[i] = result->texts ? NAN : result->numbers[i * result->stride];
}

extern "C" const char *ectophys_result_text(const EctophysCall *call, uint64_t column, uint64_t row)
{
    if (column >= call->column_count || row >= call->row_count || !call->columns[column].texts)
        return "";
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

extern "C" uint64_t ectophys_explanation_chosen(const EctophysCall *call)
{
    return call->chosen;
}

extern "C" const char *ectophys_explanation_place(const EctophysCall *call)
{
    return call->place;
}
