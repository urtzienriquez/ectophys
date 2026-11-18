#include "simulation.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <math.h>

#include "../animal/animal.h"
#include "../animal/body_states.h"
#include "../animal/geometry.h"
#include "../balance/heat_water_balance.h"
#include "../base/text.h"
#include "../behaviour/behaviour.h"
#include "../parameters/prepare.h"
#include "../physics/conduction.h"
#include "../physiology/drinking.h"
#include "given.h"
#include "output.h"
#include "steady_state.h"
#include "transient.h"

static bool given_what_it_takes(const char *calculation, bool takes_microclimate, bool given, bool life_cycle)
{
    if (!given)
    {
        fail("%s takes %s", calculation,
             takes_microclimate ? "a microclimate (a NicheMapR micro output, or a microclimate folder)"
                                : "an environment table");
    }
    else if (life_cycle)
    {
        fail("a life cycle (stages, periods) runs only in a run, not in %s", calculation);
    }
    return given && !life_cycle;
}

static SimulationResult run_place_environment(const Parameters *pars, const Microclimate *climate, Arena *arena)
{
    const ModelOptions opts = prepare_parameters(pars);
    const Place place = usual_place(pars, &opts, climate);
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

// The run of a mode in its environment (a table or a habitat), its rows each of the hour that starts at it
static SimulationResult run_in_mode(RunMode mode, const LifeCycle *cycle, RunEnvironment environment, Arena *arena)
{
    SimulationResult result = {};
    result.arena = arena;
    Arena run_arena = {}; // the run's own memory; the result is in the call's
    switch (mode)
    {
        case RunMode_transient:
        {
            run_transient(cycle, environment, &result, &run_arena);
            break;
        }
        case RunMode_steady_state:
        {
            run_steady_state(cycle, environment, &result, &run_arena);
            break;
        }
        case RunMode_given:
        {
            assert(environment.table && "mode given runs from a table (refused from a microclimate)");
            run_given(&cycle->stages[0], &cycle->stage_options[0], environment.table, &result);
            break;
        }
        case RunMode_count:
        {
            assert(false && "not a mode");
            break;
        }
    }
    free_arena(&run_arena);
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
    const bool water_available = needs_surface_water(drinks_at_all(cycle), opts);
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
    const F64Array day_of_year = table_column(&table, &Conditions::day_of_year, true, arena);
    const F64Array hour = table_column(&table, &Conditions::hour, true, arena);
    resolve_periods(&resolved, &day_of_year, &hour, table.row_count, arena);
    if (failed())
    {
        return {};
    }
    const EnvironmentTable environment =
        water_available ? table_with_drinking_water(&cycle->stages[0], opts, &table, arena) : table;
    if (failed())
    {
        return {};
    }
    RunEnvironment from_table = {};
    from_table.table = &environment;
    return run_in_mode(mode, cycle, from_table, arena);
}

// The habitat of a microclimate as a run sees it: with the water at the surface when it needs it.
static Habitat habitat_of_run(const Microclimate *microclimate, const Parameters *pars, const ModelOptions *opts,
                              bool drinks, Arena *arena)
{
    Habitat habitat = make_habitat(microclimate, opts->water_properties, arena);
    if (needs_surface_water(drinks, opts))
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
    const u64 text_count = array_count(text_names), number_count = array_count(decision_moment_number_names);
    const u64 text_index = index_of_name(name, text_names, text_count);
    const u64 number_index = index_of_name(name, decision_moment_number_names, number_count);
    if (text_index < text_count)
    {
        now->*texts[text_index] = copy_text(arena, text);
    }
    else if (number_index == number_count)
    {
        fail("unknown value of the moment: %s (%s; %s)", name,
             names_text(decision_moment_number_names, number_count, "and").chars,
             names_text(text_names, text_count, "and").chars);
    }
    else if (!parse_decimal(text, false, &(now->*decision_moment_numbers[number_index])))
    {
        fail("the moment's %s must be a number: %s", name, text);
    }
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
    const NamedPlace now_place = parse_place_name(now->microhabitat);
    current.place.microhabitat = place_microhabitat(&now_place, climate, substrate_depth_index(pars));
    current.place.shade_percent = now->shade_percent;
    current.place.water_depth_fraction = now->water_depth_fraction;
    current.posture = animal.usual_posture;
    if (now->orientation)
    {
        current.posture.orientation =
            (Orientation)option_of_text("now.orientation", now->orientation, orientation_names, Orientation_count, "");
    }
    if (now->body_state)
    {
        current.posture.body_state = find_body_state(&animal.options.body_states, now->body_state);
        if (current.posture.body_state == animal.options.body_states.count)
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
    set_drinking_inputs(&inputs, opts.drinking, thirsty, true);
    const InputsByKind inputs_everywhere_now = inputs_everywhere(&inputs); // no energy budget
    const Choice chosen =
        choose_place(&rules, &memory, &animal, &inputs_everywhere_now, &habitat, &cache, (s32)hour,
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

static SimulationResult run_energy_budget(const Parameters *pars, const NamedColumns *columns, Arena *arena)
{
    Parameters budget_alone = *pars;
    set_parameter(&budget_alone, "mode", "given", arena);
    if (same_text(pars->deb, "none"))
    {
        set_parameter(&budget_alone, "deb", "std", arena);
    }
    const LifeCycle cycle = single_set_cycle(&budget_alone);
    return run_simulation(&cycle, columns, arena);
}

// the geometry of one standard mass, as columns
static void body_geometry_row(const Parameters *pars, const ModelOptions *opts, const BodyState *body_state,
                              f64 standard_mass_g, ColumnSink *out)
{
    const BodyGeometry geometry = compute_body_geometry(pars, opts, standard_mass_g, body_state);
    geometry_columns(standard_mass_g, &geometry, silhouette_area(pars, opts, &geometry, opts->orientation, 0.0),
                     substrate_to_core_conductance(pars, opts, &geometry, pars->substrate_conductivity_W_m_K), out);
}

static SimulationResult run_body_geometry(const Parameters *pars, const F64Array *given_masses_g, Arena *arena)
{
    const F64Array standard_masses = given_masses_g->count > 0 ? *given_masses_g : F64Array{&pars->standard_mass_g, 1};
    const F64Array *standard_masses_g = &standard_masses;
    SimulationResult result = {};
    result.arena = arena;
    const ModelOptions opts = prepare_parameters(pars);
    if (failed())
    {
        return {};
    }
    const BodyState *body_state = &opts.body_states.states[opts.body_states.usual_index];
    ColumnSink header = {&result, 0}; // the names, from the first mass
    body_geometry_row(pars, &opts, body_state, standard_masses_g->values[0], &header);
    reserve_rows(&result, standard_masses_g->count);
    ColumnSink row = {0, &result};
    for (u64 mass_index = 0; mass_index < standard_masses_g->count; ++mass_index)
    {
        body_geometry_row(pars, &opts, body_state, standard_masses_g->values[mass_index], &row);
    }
    if (failed())
    {
        return {};
    }
    add_info(&result, "calculation", "body_geometry");
    return result;
}

// T_c from the measured skin temperature of one row, as columns (the animal at the row's mass)
static void core_from_skin_row(Animal *animal, const Conditions *conditions, ColumnSink *out)
{
    const Parameters *pars = &animal->parameters;
    const f64 mass = take_row_mass(animal, conditions->standard_mass_g, pars->standard_mass_g);
    const f64 hydration = row_or_default(conditions->hydration, pars->hydration_initial);
    core_from_skin_columns(
        conditions, mass,
        core_from_skin(animal, conditions, conditions->temperature_skin_C, hydration, &animal->usual_posture), out);
}

static SimulationResult run_core_from_skin(const Parameters *pars, const NamedColumns *columns, Arena *arena)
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
    const EnvironmentTable table = environment_table(columns, false, true, arena);
    if (!failed() && table_column(&table, &Conditions::temperature_skin_C, true, arena).count == 0)
    {
        fail("core_from_skin needs temperature_skin_C in every row");
    }
    if (failed())
    {
        return {};
    }
    const EnvironmentTable *environment = &table;
    SimulationResult result = {};
    result.arena = arena;
    Animal animal = make_animal(pars, &opts, pars->standard_mass_g);
    if (failed())
    {
        return {};
    }
    ColumnSink header = {&result, 0};
    core_from_skin_row(&animal, &environment->rows[0], &header);
    reserve_rows(&result, environment->row_count);
    ColumnSink row = {0, &result};
    for (u64 i = 0; i < environment->row_count; ++i)
    {
        core_from_skin_row(&animal, &environment->rows[i], &row);
    }
    if (failed())
    {
        return {};
    }
    add_info(&result, "calculation", "core_from_skin");
    return result;
}
