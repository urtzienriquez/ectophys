#include "simulation.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <math.h>
#include <string.h>

#include "../animal/animal.h"
#include "../animal/body_states.h"
#include "../animal/geometry.h"
#include "../balance/heat_water_balance.h"
#include "../base/csv.h"
#include "../base/text.h"
#include "../behaviour/behaviour.h"
#include "../parameters/prepare.h"
#include "../physics/conduction.h"
#include "../physics/constants.h"
#include "../physiology/drinking.h"
#include "given.h"
#include "output.h"
#include "steady_state.h"
#include "transient.h"

static SimulationResult run_place_environment(const Parameters *pars, const Microclimate *climate, Arena *arena)
{
    const ModelOptions opts = prepare_parameters(pars);
    Place place = {};
    place.microhabitat = parse_microhabitat(pars->microhabitat, climate, substrate_depth_index(pars));
    place.shade_percent = pars->shade_percent;
    place.water_depth_fraction = pars->water_depth_fraction;
    if (failed())
    {
        return {};
    }
    const NamedColumns table = place_environment(climate, &place, opts.on_dry_pond, pars->enters_water_under_ice,
                                                 opts.water_properties, arena);
    if (failed())
    {
        return {};
    }
    return columns_result(&table, arena);
}

static f64 take_row_mass(Animal *animal, f64 row_mass_g, f64 default_g)
{
    const f64 mass_g = row_or_default(row_mass_g, default_g);
    if (mass_g * kilograms_per_gram != animal->standard_mass_kg)
    {
        set_standard_mass(animal, mass_g);
    }
    return mass_g;
}

static EnergyBudget *set_up_budget(const Parameters *pars, const ModelOptions *opts, EnergyBudget *energy_budget,
                                   DebState *state)
{
    *state = default_deb_state();
    if (opts->deb == DebModel_none)
    {
        return 0;
    }
    *energy_budget = make_energy_budget(pars, opts);
    if (failed())
    {
        return 0;
    }
    *state = initial_deb_state(energy_budget);
    return energy_budget;
}

// whether a parameter set of the cycle drinks as `how` (or, with Drinking_count, at all)
static bool drinks_as(const LifeCycle *cycle, Drinking how)
{
    for (u64 i = 0; i < parameter_set_count(cycle); ++i)
    {
        const Drinking drinking = parameter_set_options(cycle, i)->drinking;
        if (how == Drinking_count ? drinking != Drinking_none : drinking == how)
        {
            return true;
        }
    }
    return false;
}

static bool drinks_at_all(const LifeCycle *cycle)
{
    return drinks_as(cycle, Drinking_count);
}

static bool drinks_at_rate(const LifeCycle *cycle)
{
    return drinks_as(cycle, Drinking_rate);
}
// The run of a mode in its environment (a table or a habitat), its rows each of the hour that starts at it
static SimulationResult run_in_mode(RunMode mode, const LifeCycle *cycle, RunEnvironment environment, Arena *arena)
{
    SimulationResult result = {};
    result.arena = arena;
    switch (mode)
    {
        case RunMode_transient:
        {
            run_transient(cycle, environment, &result);
            break;
        }
        case RunMode_steady_state:
        {
            run_steady_state(cycle, environment, &result);
            break;
        }
        case RunMode_given:
        {
            assert(environment.table && "mode given runs from a table (refused from a microclimate)");
            if (cycle_changes(cycle))
            {
                fail("mode given runs one animal: no stages or periods");
                return {};
            }
            run_given(&cycle->stages[0], &cycle->stage_options[0], environment.table, &result);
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
    hour_rows(&result);
    return result;
}

static SimulationResult run_simulation(const LifeCycle *given_cycle, const NamedColumns *columns, Arena *arena)
{
    const Parameters *pars = &given_cycle->stages[0];
    if (pars->thermoregulation || pars->hydroregulation)
    {
        fail("behaviour (regulation) chooses among the places of a microclimate; a table is one place");
        return {};
    }
    // every parameter set prepared, once; the hours of the periods, from the calendar of the table, below
    LifeCycle resolved = *given_cycle;
    const LifeCycle *cycle = &resolved;
    prepare_life_cycle(&resolved);
    if (failed())
    {
        return {};
    }
    const ModelOptions *opts = &cycle->stage_options[0]; // the settings, shared by every set
    const RunMode mode = opts->mode;
    // the water available, by drinking_water, to drink or on wet ground (soil_water_uptake)
    const bool wet = opts->wet_ground == WetGround_water_available;
    const bool water_available = drinks_at_all(cycle) || wet;
    // time is needed by a transient run, mode given, the energy budget (its rows are a time series) and
    // water after rain or dew (for its hours); the weather is optional in mode given
    const bool needs_time = mode != RunMode_steady_state || opts->deb != DebModel_none ||
                            (water_available && (has_option(&opts->drinking_water, DrinkingWater_rain) ||
                                                 has_option(&opts->drinking_water, DrinkingWater_dew)));
    const EnvironmentTable table = environment_table(columns, needs_time, mode != RunMode_given, arena);
    if (failed())
    {
        return {};
    }
    const Numbers day_of_year = table_column(&table, &Conditions::day_of_year, true, arena);
    const Numbers hour = table_column(&table, &Conditions::hour, true, arena);
    resolve_periods(&resolved, &day_of_year, &hour, table.row_count, arena);
    check_life_cycle(cycle);
    if (failed())
    {
        return {};
    }
    const EnvironmentTable *environment = &table;
    EnvironmentTable with_drinking = {};
    if (water_available)
    {
        with_drinking = *environment;
        with_drinking.rows = push_array(arena, Conditions, environment->row_count);
        memcpy(with_drinking.rows, environment->rows, environment->row_count * sizeof(Conditions));
        const Numbers available = table_drinking_water(&cycle->stages[0], opts, environment, arena);
        if (failed())
        {
            return {};
        }
        for (u64 i = 0; i < with_drinking.row_count; ++i)
        {
            Conditions *row = &with_drinking.rows[i];
            row->drinking_water_available = available.values[i];
        }
        environment = &with_drinking;
    }
    RunEnvironment from_table = {};
    from_table.table = environment;
    return run_in_mode(mode, cycle, from_table, arena);
}

// The habitat of a microclimate as a run sees it: with the water to drink at the surface when the
// animal drinks (`drinks`) or the ground is wet.
static Habitat habitat_of_run(const Microclimate *microclimate, const Parameters *pars, const ModelOptions *opts,
                              bool drinks, Arena *arena)
{
    Habitat habitat = make_habitat(microclimate, opts->water_properties, arena);
    if (drinks || opts->wet_ground == WetGround_water_available)
    {
        habitat.drinking_surface = surface_drinking_water(pars, opts, &habitat, arena);
    }
    return habitat;
}

static SimulationResult run_simulation(const LifeCycle *given_cycle, const Microclimate *microclimate, Arena *arena)
{
    const Parameters *pars = &given_cycle->stages[0];
    // every parameter set prepared, once; the hours of the periods, from the calendar of the microclimate
    LifeCycle resolved = *given_cycle;
    const LifeCycle *cycle = &resolved;
    prepare_life_cycle(&resolved);
    if (failed())
    {
        return {};
    }
    const ModelOptions *opts = &cycle->stage_options[0]; // the settings, shared by every set
    const RunMode mode = opts->mode;
    if (mode == RunMode_given)
    {
        fail("a run from a microclimate must be in mode transient or steady_state");
        return {};
    }
    resolve_periods(&resolved, &microclimate->day_of_year, &microclimate->hour, climate_hour_count(microclimate),
                    arena);
    check_life_cycle(cycle);
    if (failed())
    {
        return {};
    }
    Habitat habitat = habitat_of_run(microclimate, pars, opts, drinks_at_all(cycle), arena);
    if (failed())
    {
        return {};
    }
    RunEnvironment from_habitat = {};
    from_habitat.habitat = &habitat;
    return run_in_mode(mode, cycle, from_habitat, arena);
}

static DecisionMoment default_decision_moment()
{
#define DECISION_MOMENT_DEFAULT(member, default_value) default_value,
    return DecisionMoment{DECISION_MOMENT_NUMBERS(DECISION_MOMENT_DEFAULT) "surface", 0, 0};
#undef DECISION_MOMENT_DEFAULT
}

static void set_moment_value(DecisionMoment *now, const char *name, const char *text, Arena *arena)
{
    const char *DecisionMoment::*const texts[] = {&DecisionMoment::microhabitat, &DecisionMoment::orientation,
                                                  &DecisionMoment::body_state};
    const char *const text_names[] = {"microhabitat", "orientation", "body_state"};
    for (u64 i = 0; i < array_count(texts); ++i)
    {
        if (same_text(name, text_names[i]))
        {
            now->*texts[i] = copy_text(arena, text);
            return;
        }
    }
    for (u64 i = 0; i < array_count(decision_moment_number_names); ++i)
    {
        if (same_text(name, decision_moment_number_names[i]))
        {
            if (!read_decimal(text, false, &(now->*decision_moment_numbers[i])))
            {
                fail("the moment's %s must be a number: %s", name, text);
            }
            return;
        }
    }
    fail("unknown value of the moment: %s (day_of_year, hour, temperature_core_C, hydration, microhabitat, "
         "shade_percent, water_depth_fraction, time_since_contact_s, orientation, body_state, recovering, thirsty)",
         name);
}

// the hour of the microclimate at a day of the year and an hour of the day
static u64 hour_at(const Microclimate *climate, f64 day_of_year, f64 hour)
{
    if (climate->day_of_year.count == 0 || climate->hour.count == 0)
    {
        fail("the microclimate has no day_of_year and hour to find the hour in");
        return 0;
    }
    u64 found = 0, found_count = 0;
    for (u64 i = 0; i < climate_hour_count(climate); ++i)
    {
        if (climate->day_of_year.values[i] == day_of_year && climate->hour.values[i] == hour)
        {
            found = found_count++ == 0 ? i : found;
        }
    }
    if (found_count != 1)
    {
        fail(found_count == 0 ? "no hour of the microclimate at day_of_year %g and hour %g"
                              : "day_of_year %g and hour %g are in the microclimate more than once (several years): "
                                "explain a year's microclimate",
             day_of_year, hour);
    }
    return found;
}

static SimulationResult explain_decision(const Parameters *pars, const Microclimate *climate, const DecisionMoment *now,
                                         Arena *arena)
{
    SimulationResult result = {};
    result.arena = arena;
    if (isnan(now->day_of_year) || isnan(now->hour) || isnan(now->temperature_core_C) ||
        !(now->hydration > 0.0 && now->hydration <= 1.0) ||
        !(now->shade_percent >= 0.0 && now->shade_percent <= 100.0) ||
        !(now->water_depth_fraction >= 0.0 && now->water_depth_fraction <= 1.0) ||
        !(now->recovering == 0.0 || now->recovering == 1.0) || !(now->thirsty == 0.0 || now->thirsty == 1.0))
    {
        fail("a decision to explain needs its day_of_year, hour and temperature_core_C, a hydration in (0, 1], a "
             "shade_percent in [0, 100], a water_depth_fraction in [0, 1], and recovering and thirsty 0 or 1");
        return {};
    }
    const u64 hour = hour_at(climate, now->day_of_year, now->hour);
    const ModelOptions opts = prepare_parameters(pars);
    if (failed())
    {
        return {};
    }
    if (opts.deb != DebModel_none)
    {
        fail("explain has no energy budget (its state over the run): deb = none");
        return {};
    }
    const Habitat habitat = habitat_of_run(climate, pars, &opts, opts.drinking != Drinking_none, arena);
    const Animal animal = make_animal(pars, &opts, pars->standard_mass_g);
    if (failed())
    {
        return {};
    }
    const BehaviourRules rules = make_behaviour_rules(pars, &animal, &habitat);
    Choice current = {};
    current.place.microhabitat = parse_microhabitat(now->microhabitat, climate, substrate_depth_index(pars));
    current.place.shade_percent = now->shade_percent;
    current.place.water_depth_fraction = now->water_depth_fraction;
    current.posture = animal.default_posture;
    if (now->orientation)
    {
        current.posture.orientation =
            (Orientation)choose_option("now.orientation", now->orientation, orientation_names, Orientation_count, "");
    }
    if (now->body_state)
    {
        current.posture.body_state = animal.body_state_count;
        for (u64 i = 0; i < animal.body_state_count; ++i)
        {
            if (same_text(animal.body_states[i].name, now->body_state))
            {
                current.posture.body_state = i;
            }
        }
        if (current.posture.body_state == animal.body_state_count)
        {
            fail("now.body_state: %s is not one of the body states", now->body_state);
        }
    }
    if (failed())
    {
        return {};
    }
    if (hour + 1 >= habitat.times_s.count)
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
    memory.recovering = now->recovering == 1.0;
    ConditionsCache cache = {};
    // thirst as a run plans it at the hour, from the thirst of the hour before (now.thirsty)
    BodyInputs inputs = default_body_inputs();
    const bool thirsty = is_thirsty(pars, now->thirsty == 1.0, now->hydration, now->temperature_core_C);
    inputs.drinking = thirsty && opts.drinking == Drinking_rate;
    inputs.refilling = thirsty && opts.drinking == Drinking_refill;
    const InputsByKind inputs_everywhere_now = inputs_everywhere(&inputs); // no energy budget
    const Choice chosen =
        make_choice(&rules, &memory, &animal, &inputs_everywhere_now, &habitat, &cache, (s32)hour,
                    habitat.times_s.values[hour], habitat.times_s.values[hour + 1], now->temperature_core_C,
                    now->hydration * animal.standard_mass_kg, &current, now->time_since_contact_s);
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
    // as the run takes it: a dry pond's bed, where it is when ice closes the pond, the hour's shade (settle_choice)
    Choice settled = chosen;
    BehaviourCounts not_counted = {};
    if (!settle_choice(&rules, &animal, climate, hour, 0.0, &current, &settled, &not_counted))
    {
        add_info(&result, "chosen", "none: the pond is dry and the run stops (on_dry_pond = stop)");
        add_info(&result, "decided", describe_choice(&chosen, climate, &animal).chars);
        return result;
    }
    add_info(&result, "chosen", describe_choice(&settled, climate, &animal).chars);
    if (!same_choice(&settled, &chosen))
    {
        add_info(&result, "decided",
                 describe_choice(&chosen, climate, &animal).chars); // before the pond or the hour's shade settled it
    }
    return result;
}

// the geometry of one standard mass in the usual posture (body_state), as columns
static void geometry_columns(const Parameters *pars, const ModelOptions *opts, const BodyState *body_state,
                             f64 standard_mass_g, ColumnSink *out)
{
    const BodyGeometry geometry = compute_body_geometry(pars, opts, standard_mass_g, body_state);
    const f64 cm2 = 1.0 / square_metres_per_square_centimetre;
    add_column(out, "standard_mass_g", standard_mass_g);
    add_column(out, "area_total_cm2", geometry.total_area_m2 * cm2);
    add_column(out, "area_contact_cm2", geometry.contact_area_m2 * cm2);
    add_column(out, "area_exposed_cm2", geometry.exposed_area_m2 * cm2);
    add_column(out, "area_core_cm2", geometry.core_area_m2 * cm2);
    add_column(out, "convection_length_cm", geometry.characteristic_length_m / metres_per_centimetre);
    add_column(out, "silhouette_zenith0_cm2", silhouette_area(pars, opts, &geometry, opts->orientation, 0.0) * cm2);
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
    const ModelOptions opts = prepare_parameters(pars);
    if (failed())
    {
        return {};
    }
    BodyState body_states[max_body_states] = {};
    u64 default_index = 0, pressed_index = 0;
    read_body_states(pars, body_states, &default_index, &pressed_index);
    const BodyState *body_state = &body_states[default_index];
    ColumnSink header = {&result, 0}; // the names, from the first mass
    geometry_columns(pars, &opts, body_state,
                     standard_masses_g->count > 0 ? standard_masses_g->values[0] : pars->standard_mass_g, &header);
    reserve_rows(&result, standard_masses_g->count);
    ColumnSink row = {0, &result};
    for (u64 mass_index = 0; mass_index < standard_masses_g->count; ++mass_index)
    {
        geometry_columns(pars, &opts, body_state, standard_masses_g->values[mass_index], &row);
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
    const f64 mass = take_row_mass(animal, conditions->standard_mass_g, pars->standard_mass_g);
    const f64 hydration = row_or_default(conditions->hydration, pars->hydration_initial);
    add_column(out, "time_s", conditions->time_s);
    add_column(out, "standard_mass_g", mass);
    add_column(out, "temperature_skin_C", conditions->temperature_skin_C);
    add_column(out, "temperature_substrate_C", conditions->temperature_substrate_C);
    add_column(out, "temperature_core_C",
               core_from_skin(animal, conditions, conditions->temperature_skin_C, hydration, &animal->default_posture));
}

static SimulationResult run_core_from_skin(const Parameters *pars, const EnvironmentTable *environment, Arena *arena)
{
    const ModelOptions opts = prepare_parameters(pars);
    if (opts.deb != DebModel_none)
    {
        fail("core_from_skin has no energy budget: deb = none");
        return {};
    }
    if (opts.appendages == Appendages_limbs)
    {
        fail("core_from_skin has no limbs (appendages = none): they exchange with the environment on their own");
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
    Animal animal = make_animal(pars, &opts, pars->standard_mass_g);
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
