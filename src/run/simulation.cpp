#include "simulation.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

#include "../animal/animal.h"
#include "../animal/geometry.h"
#include "../balance/heat_water_balance.h"
#include "../behaviour/behaviour.h"
#include "../physics/conduction.h"
#include "../physics/constants.h"
#include "../physiology/drinking.h"
#include "given.h"
#include "output.h"
#include "steady_state.h"
#include "transient.h"

static f64 text_code(SimulationResult *result, const char *text)
{
    for (u64 i = 0; i < result->text_count; ++i)
    {
        if (same_text(result->texts[i], text))
        {
            return (f64)i;
        }
    }
    if (result->text_count == array_count(result->texts))
    {
        fail("a result holds at most %d different texts", (s32)array_count(result->texts));
        return NAN;
    }
    result->texts[result->text_count] = copy_text(result->arena, text);
    return (f64)result->text_count++;
}

static SimulationResult columns_result(const EnvironmentColumns *columns, Arena *arena)
{
    SimulationResult result = {};
    result.arena = arena;
    result.column_count = columns->count;
    const u64 rows = columns->count > 0 ? columns->columns[0].list.count : 0;
    for (u64 j = 0; j < columns->count; ++j)
    {
        result.columns[j] = columns->columns[j].name;
    }
    reserve_rows(&result, rows);
    for (u64 i = 0; i < rows; ++i)
    {
        for (u64 j = 0; j < columns->count; ++j)
        {
            append(arena, &result.cells, columns->columns[j].list.values[i]);
        }
    }
    return result;
}

static SimulationResult run_place_environment(const Parameters *pars, const Microclimate *climate, Arena *arena)
{
    const ModelOptions opts = resolve_options(pars);
    Place place = {};
    place.microhabitat = parse_microhabitat(pars->microhabitat, climate, substrate_depth_index(pars));
    place.shade_percent = pars->shade_percent;
    place.water_depth_fraction = pars->water_depth_fraction;
    if (failed())
    {
        return {};
    }
    const EnvironmentColumns table = place_environment(climate, &place, opts.water_properties, arena);
    if (failed())
    {
        return {};
    }
    return columns_result(&table, arena);
}

static ShortText date_text(f64 seconds)
{
    // the minute, then the day and the minute of the day
    const s64 minutes = (s64)floor(seconds / 60.0 + 0.5);
    const s64 days = minutes >= 0 ? minutes / 1440 : -((-minutes + 1439) / 1440);
    const s64 minute_of_day = minutes - days * 1440;
    // the days since 1970-01-01 as year, month and day (Hinnant's civil_from_days: eras of 400
    // years, each year from 1 March so that the leap day is its last)
    const s64 z = days + 719468;
    const s64 era = (z >= 0 ? z : z - 146096) / 146097;
    const s64 day_of_era = z - era * 146097;
    const s64 year_of_era = (day_of_era - day_of_era / 1460 + day_of_era / 36524 - day_of_era / 146096) / 365;
    const s64 day_of_year = day_of_era - (365 * year_of_era + year_of_era / 4 - year_of_era / 100);
    const s64 month_index = (5 * day_of_year + 2) / 153; // 0 = March
    const s64 day = day_of_year - (153 * month_index + 2) / 5 + 1;
    const s64 month = month_index < 10 ? month_index + 3 : month_index - 9;
    const s64 year = year_of_era + era * 400 + (month <= 2 ? 1 : 0);
    ShortText text;
    snprintf(text.chars, sizeof(text.chars), "%04d-%02d-%02d %02d:%02d", (s32)year, (s32)month, (s32)day,
             (s32)(minute_of_day / 60), (s32)(minute_of_day % 60));
    return text;
}

static const char *cell_text(const SimulationResult *result, u64 row, u64 column, Arena *arena)
{
    const f64 cell = result->cells.values[row * result->column_count + column];
    if (isnan(cell))
    {
        return 0;
    }
    switch (result->column_kinds[column])
    {
        case ColumnKind_number:
        {
            return 0;
        }
        case ColumnKind_text:
        {
            return result->texts[(u64)cell];
        }
        case ColumnKind_date:
        {
            return copy_text(arena, date_text(cell).chars);
        }
    }
    return 0;
}

static EnergyBudget *set_up_budget(const Parameters *pars, EnergyBudget *energy_budget, DebState *state)
{
    *state = default_deb_state();
    if (!pars->deb)
    {
        return 0;
    }
    *energy_budget = make_energy_budget(pars);
    if (failed())
    {
        return 0;
    }
    *state = initial_deb_state(energy_budget);
    return energy_budget;
}

static f64 row_or_default(f64 row_value, f64 default_value)
{
    return isnan(row_value) ? default_value : row_value;
}

static bool drinks(const LifeCycle *cycle, bool at_rate_only)
{
    for (u64 i = 0; i < parameter_set_count(cycle); ++i)
    {
        const char *how = parameter_set(cycle, i)->drinking;
        if (at_rate_only ? same_text(how, drinking_names[Drinking_rate])
                         : !same_text(how, drinking_names[Drinking_none]))
        {
            return true;
        }
    }
    return false;
}
static SimulationResult run_simulation(const LifeCycle *given_cycle, const EnvironmentColumns *columns, Arena *arena)
{
    const Parameters *pars = &given_cycle->stages[0];
    if (pars->thermoregulation || pars->hydroregulation)
    {
        fail("behaviour (regulation) chooses among the places of a microclimate; a table is one place");
        return {};
    }
    const RunMode mode = (RunMode)choose_option("mode", pars->mode, run_mode_names, RunMode_count, "");
    if (failed())
    {
        return {};
    }
    // time is needed by a transient run and mode given; the weather is optional in mode given
    const EnvironmentTable table =
        environment_table(columns, mode != RunMode_steady_state, mode != RunMode_given, arena);
    if (failed())
    {
        return {};
    }
    // the hours of the periods, from the calendar of the table
    LifeCycle resolved = *given_cycle;
    const LifeCycle *cycle = &resolved;
    const Numbers day_of_year = table_column(&table, &Conditions::day_of_year, true, arena);
    const Numbers hour = table_column(&table, &Conditions::hour, true, arena);
    resolve_periods(&resolved, &day_of_year, &hour, table.row_count, arena);
    check_life_cycle(cycle);
    if (failed())
    {
        return {};
    }
    const EnvironmentTable *environment = &table;
    // wet ground with water available has soil water potential 0
    EnvironmentTable with_drinking = {};
    const ModelOptions opts = resolve_options(&cycle->stages[0]);
    const bool wet = opts.wet_ground == WetGround_water_available;
    if (drinks(cycle, false) || wet)
    {
        with_drinking = *environment;
        with_drinking.rows = push_array(arena, Conditions, environment->row_count);
        memcpy(with_drinking.rows, environment->rows, environment->row_count * sizeof(Conditions));
        const Numbers available = table_drinking_water(&cycle->stages[0], &opts, environment, arena);
        if (failed())
        {
            return {};
        }
        for (u64 i = 0; i < with_drinking.row_count; ++i)
        {
            Conditions *row = &with_drinking.rows[i];
            row->drinking_water_available = available.values[i];
            if (wet && available.values[i] > 0.0 && isnan(row->temperature_water_C))
            {
                row->soil_water_potential_J_kg = 0.0;
            }
        }
        environment = &with_drinking;
    }
    SimulationResult result = {};
    result.arena = arena;
    RunEnvironment from_table = {};
    from_table.table = environment;
    switch (mode)
    {
        case RunMode_transient:
        {
            run_transient(cycle, from_table, &result);
            break;
        }
        case RunMode_steady_state:
        {
            run_steady_state(cycle, from_table, &result);
            break;
        }
        case RunMode_given:
        {
            if (cycle_changes(cycle))
            {
                fail("mode given runs one animal: no stages or periods");
                return {};
            }
            run_given(&cycle->stages[0], environment, &result);
            break;
        }
        case RunMode_count:
        {
            assert(false && "not a mode");
            break;
        }
    }
    if (failed())
    {
        return {};
    }
    return result;
}

static SimulationResult run_simulation(const LifeCycle *given_cycle, const Microclimate *microclimate, Arena *arena)
{
    const Parameters *pars = &given_cycle->stages[0];
    const RunMode mode = (RunMode)choose_option("mode", pars->mode, run_mode_names, RunMode_count, "");
    if (failed())
    {
        return {};
    }
    if (mode == RunMode_given)
    {
        fail("a run from a microclimate must be in mode transient or steady_state");
        return {};
    }
    // the hours of the periods, from the calendar of the microclimate
    LifeCycle resolved = *given_cycle;
    const LifeCycle *cycle = &resolved;
    resolve_periods(&resolved, &microclimate->day_of_year, &microclimate->hour, climate_hour_count(microclimate),
                    arena);
    check_life_cycle(cycle);
    if (failed())
    {
        return {};
    }
    SimulationResult result = {};
    result.arena = arena;
    const ModelOptions opts = resolve_options(pars);
    Habitat habitat = make_habitat(microclimate, opts.water_properties, arena);
    habitat.wet_ground = opts.wet_ground;
    if (drinks(cycle, false) || opts.wet_ground == WetGround_water_available)
    {
        habitat.drinking_surface = surface_drinking_water(pars, &opts, &habitat, arena);
        if (failed())
        {
            return {};
        }
    }
    RunEnvironment from_habitat = {};
    from_habitat.habitat = &habitat;
    switch (mode)
    {
        case RunMode_transient:
        {
            run_transient(cycle, from_habitat, &result);
            break;
        }
        case RunMode_steady_state:
        {
            run_steady_state(cycle, from_habitat, &result);
            break;
        }
        case RunMode_given: // refused above
        case RunMode_count:
        {
            assert(false && "not a mode of a run from a microclimate");
            break;
        }
    }
    if (failed())
    {
        return {};
    }
    return result;
}

static DecisionMoment default_decision_moment()
{
#define DECISION_MOMENT_DEFAULT(member, default_value) default_value,
    return DecisionMoment{DECISION_MOMENT_NUMBERS(DECISION_MOMENT_DEFAULT) "surface"};
#undef DECISION_MOMENT_DEFAULT
}

// the hour of the microclimate at a day of the year and an hour of the day
static u64 hour_at(const Microclimate *climate, f64 day_of_year, f64 hour)
{
    if (climate->day_of_year.count == 0 || climate->hour.count == 0)
    {
        fail("the microclimate has no day_of_year and hour to find the hour in");
        return 0;
    }
    for (u64 i = 0; i < climate_hour_count(climate); ++i)
    {
        if (climate->day_of_year.values[i] == day_of_year && climate->hour.values[i] == hour)
        {
            return i;
        }
    }
    fail("no hour of the microclimate at day_of_year %g and hour %g", day_of_year, hour);
    return 0;
}

static SimulationResult explain_decision(const Parameters *pars, const Microclimate *climate, const DecisionMoment *now,
                                         Arena *arena)
{
    SimulationResult result = {};
    result.arena = arena;
    if (isnan(now->day_of_year) || isnan(now->hour) || isnan(now->temperature_core_C))
    {
        fail("a decision to explain needs its day_of_year, hour and temperature_core_C");
        return {};
    }
    const u64 hour = hour_at(climate, now->day_of_year, now->hour);
    const ModelOptions opts = resolve_options(pars);
    const Habitat habitat = make_habitat(climate, opts.water_properties, arena);
    const Animal animal = make_animal(pars, pars->standard_mass_g);
    if (failed())
    {
        return {};
    }
    const BehaviourRules rules = make_behaviour_rules(pars, &animal, &habitat);
    Choice current = {};
    current.place.microhabitat = parse_microhabitat(now->microhabitat, climate, 0);
    current.place.shade_percent = now->shade_percent;
    current.place.water_depth_fraction = now->water_depth_fraction;
    current.posture = animal.default_posture;
    if (failed())
    {
        return {};
    }
    if (hour + 1 >= habitat.times.count)
    {
        fail("the last hour of the microclimate has no hour after it to decide for");
        return {};
    }
    // the decision's temporary memory in an arena of its own; the steps, in the result's, outlive it
    BehaviourExplanation *explanation = push_array(arena, BehaviourExplanation, 1);
    *explanation = {};
    explanation->arena = arena;
    Arena decision = {};
    BehaviourMemory memory = {};
    memory.arena = &decision;
    memory.explanation = explanation;
    ConditionsCache cache = {};
    const BodyInputs inputs = default_body_inputs();
    const Choice chosen =
        make_choice(&rules, &memory, &animal, &inputs, &habitat, &cache, (s32)hour, habitat.times.values[hour],
                    habitat.times.values[hour + 1], now->temperature_core_C, now->hydration * animal.standard_mass_kg,
                    &current, now->time_since_contact_s, &no_node_temperatures);
    free_arena(&decision);
    if (failed())
    {
        return {};
    }
    // the options, a row each; of a place predicted twice, the last prediction is the one chosen
    u64 chosen_row = explanation->option_count;
    for (u64 i = 0; i < explanation->option_count; ++i)
    {
        if (same_choice(&explanation->options[i].option.choice, &chosen))
        {
            chosen_row = i;
        }
    }
    ColumnSink header = {&result, 0};
    option_columns(0, climate, &animal, false, &header);
    reserve_rows(&result, explanation->option_count);
    ColumnSink row = {0, &result};
    for (u64 i = 0; i < explanation->option_count; ++i)
    {
        option_columns(&explanation->options[i], climate, &animal, i == chosen_row, &row);
    }
    result.steps = explanation->steps;
    result.step_count = explanation->step_count;
    add_info(&result, "chosen", describe_choice(&chosen, climate, &animal.options).chars);
    return result;
}

// the geometry of one standard mass, as columns
static void geometry_columns(const Parameters *pars, const ModelOptions *opts, f64 standard_mass_g, ColumnSink *out)
{
    const BodyGeometry geometry = compute_body_geometry(pars, opts, standard_mass_g);
    const f64 cm2 = 1.0 / square_metres_per_square_centimetre;
    add_column(out, "standard_mass_g", standard_mass_g);
    add_column(out, "area_total_cm2", geometry.total_area_m2 * cm2);
    add_column(out, "area_contact_cm2", geometry.contact_area_m2 * cm2);
    add_column(out, "area_exposed_cm2", geometry.exposed_area_m2 * cm2);
    add_column(out, "area_core_cm2", geometry.core_area_m2 * cm2);
    add_column(out, "convection_length_cm", geometry.characteristic_length_m / metres_per_centimetre);
    add_column(out, "silhouette_zenith0_cm2", silhouette_area(pars, opts, &geometry, 0.0) * cm2);
    add_column(out, "silhouette_normal_cm2", geometry.silhouette_normal_m2 * cm2);
    add_column(out, "silhouette_parallel_cm2", geometry.silhouette_parallel_m2 * cm2);
    add_column(out, "volume_cm3", geometry.volume_m3 * 1e6);
    add_column(out, "core_to_skin_W_K", geometry.core_to_skin_conductance_W_K);
    add_column(out, "substrate_to_core_W_K",
               substrate_to_core_conductance(pars, opts, &geometry, pars->substrate_conductivity_W_m_K));
}

static SimulationResult run_body_geometry(const Parameters *pars, const Numbers *standard_masses_g, Arena *arena)
{
    SimulationResult result = {};
    result.arena = arena;
    const ModelOptions opts = resolve_options(pars);
    ColumnSink header = {&result, 0}; // the names, from the first mass
    geometry_columns(pars, &opts, standard_masses_g->count > 0 ? standard_masses_g->values[0] : pars->standard_mass_g,
                     &header);
    reserve_rows(&result, standard_masses_g->count);
    ColumnSink row = {0, &result};
    for (u64 mass_index = 0; mass_index < standard_masses_g->count; ++mass_index)
    {
        geometry_columns(pars, &opts, standard_masses_g->values[mass_index], &row);
    }
    if (failed())
    {
        return {};
    }
    add_info(&result, "calculation", "body_geometry");
    return result;
}

// T_c from the measured skin temperature of one row, as columns (the animal at the row's mass)
static void core_from_skin_columns(Animal *animal, const Conditions *conditions, ColumnSink *out)
{
    const Parameters *pars = &animal->parameters;
    const f64 mass = row_or_default(conditions->standard_mass_g, pars->standard_mass_g);
    const f64 hydration = row_or_default(conditions->hydration, pars->hydration_initial);
    if (mass * kilograms_per_gram != animal->standard_mass_kg)
    {
        set_standard_mass(animal, mass);
    }
    add_column(out, "time_s", conditions->time_s);
    add_column(out, "standard_mass_g", mass);
    add_column(out, "temperature_skin_C", conditions->temperature_skin_C);
    add_column(out, "temperature_substrate_C", conditions->temperature_substrate_C);
    add_column(out, "temperature_core_C",
               core_from_skin(animal, conditions, conditions->temperature_skin_C, hydration, &animal->default_posture));
}

static SimulationResult run_core_from_skin(const Parameters *pars, const EnvironmentTable *environment, Arena *arena)
{
    if (resolve_options(pars).metabolism == Metabolism_deb)
    {
        fail("core_from_skin has no energy budget: deb = none, with metabolism allometric or none");
        return {};
    }
    SimulationResult result = {};
    result.arena = arena;
    for (u64 i = 0; i < environment->row_count; ++i)
    {
        if (isnan(environment->rows[i].temperature_skin_C))
        {
            fail("core_from_skin needs temperature_skin_C in every row");
            return {};
        }
    }
    Animal animal = make_animal(pars, pars->standard_mass_g);
    if (failed())
    {
        return {};
    }
    ColumnSink header = {&result, 0};
    core_from_skin_columns(&animal, &environment->rows[0], &header);
    reserve_rows(&result, environment->row_count);
    ColumnSink row = {0, &result};
    for (u64 i = 0; i < environment->row_count; ++i)
    {
        core_from_skin_columns(&animal, &environment->rows[i], &row);
    }
    if (failed())
    {
        return {};
    }
    add_info(&result, "calculation", "core_from_skin");
    return result;
}
