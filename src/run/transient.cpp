#include "transient.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <math.h>
#include <string.h>

#include "../animal/animal.h"
#include "../animal/geometry.h"
#include "../balance/heat_water_balance.h"
#include "../balance/skin_balance.h"
#include "../base/arena.h"
#include "../base/numbers.h"
#include "../base/profiler.h"
#include "../base/text.h"
#include "../behaviour/behaviour.h"
#include "../deb/energy_budget.h"
#include "../deb/reproduction.h"
#include "../environment/conditions.h"
#include "../environment/microhabitats.h"
#include "../numerics/ode_solver.h"
#include "../parameters/options.h"
#include "../parameters/parameters.h"
#include "../physics/constants.h"
#include "../physiology/drinking.h"
#include "output.h"

// The times the integration must reach: output and environment times (steps never cross
// them), merged within the time tolerance.
struct IntegrationTargets
{
    f64 *times;
    u8 *is_output; // per time
    u64 count;
    f64 time_tolerance;
    bool start_is_output;
};
// outputs must be sorted
static bool is_output_time(const f64 *outputs, u64 output_count, f64 time_tolerance, f64 t)
{
    const u64 next = first_not_below(outputs, output_count, t - time_tolerance);
    return next < output_count && fabs(outputs[next] - t) < time_tolerance;
}

static IntegrationTargets integration_targets(const f64 *output_times, u64 output_count, const Numbers *breakpoints,
                                              f64 start_time, Arena *arena)
{
    IntegrationTargets targets = {};
    f64 *outputs = push_array(arena, f64, output_count);
    memcpy(outputs, output_times, output_count * sizeof(f64));
    sort_increasing(outputs, output_count);
    const f64 end_time = outputs[output_count - 1];
    const f64 time_tolerance = 1.0e-9 * maximum(1.0, fabs(end_time));
    targets.time_tolerance = time_tolerance;
    f64 *times = push_array(arena, f64, output_count + breakpoints->count);
    u64 count = 0;
    for (u64 t_index = 0; t_index < output_count; ++t_index)
    {
        f64 t = outputs[t_index];
        if (t > start_time + time_tolerance)
            times[count++] = t;
    }
    for (u64 t_index = 0; t_index < breakpoints->count; ++t_index)
    {
        f64 t = breakpoints->values[t_index];
        if (t > start_time + time_tolerance && t < end_time - time_tolerance)
            times[count++] = t;
    }
    sort_increasing(times, count);
    u64 kept = 0;
    for (u64 i = 0; i < count; ++i)
    {
        if (kept == 0 || !(fabs(times[kept - 1] - times[i]) < time_tolerance))
            times[kept++] = times[i];
    }
    targets.times = times;
    targets.count = kept;
    targets.is_output = push_array(arena, u8, kept);
    for (u64 t_index = 0; t_index < kept; ++t_index)
        targets.is_output[t_index] = is_output_time(outputs, output_count, time_tolerance, times[t_index]);
    targets.start_is_output = is_output_time(outputs, output_count, time_tolerance, start_time);
    return targets;
}

// A transient run of one animal (with its life cycle); the functions below advance it.
struct TransientRun
{
    Arena *arena;                      // temporary memory of the integrator and behaviour
    const Parameters *shared_settings; // shared by every stage and period
    RunEnvironment environment;
    EnergyBudget energy_budget;
    EnergyBudget *budget; // &energy_budget with the DEB model, else null
    DebState deb_state;
    LifeAnimals life;
    Animal *animal;                        // of the hour
    const BehaviourRules *behaviour_rules; // or null
    const Parameters *parameters;
    s64 animal_change_count;
    Numbers environment_times; // the times of the environment (not a copy)
    f64 start_time_s;
    IntegrationTargets targets;
    Choice choice;
    ConditionsCache conditions_cache; // the conditions of the place-hours computed last (microhabitats.h)
    f64 contact_start_s;              // when it came onto its soil
    StateLayout layout;
    SkinGuess skin_guess;
    OdeIntegrator integrator;
    BodyInputs inputs; // set by plan_energy_budget() and plan_drinking()
    BehaviourMemory memory;
    DebFlows deb_step; // over the last hour
    f64 deb_seconds, deb_time;
    bool foraging;          // in the hour that ends at the next environment time
    f64 food_f;             // its scaled functional response
    f64 deb_temperature_C;  // the body temperature at its start (kappa(T), romoli)
    bool drinking, thirsty; // any stage drinks; thirsty in the coming hour
    s64 refill_count;
    f64 refill_kg;
    bool rehydrates_at_lethal; // at lethal dehydration (else stop)
    s32 rehydration_event_count;
    s64 full_hydration_event_count;
    f64 rehydration_water_kg;
    F64List event_times;
    f64 hours_surface, hours_retreat, hours_water, hours_active, hours_dry_bed, hours_waiting_ice;
    bool has_output;
    f64 last_output_s;
    bool on_dry_bed;
    s64 place_change_count;
    bool stopped;
    f64 stop_time_s;
    const char *stop_reason; // a text of the code
    NodeColumns node_columns;
    SimulationResult result;
};

static Conditions conditions_now(TransientRun *run, f64 t)
{
    return run->behaviour_rules ? conditions_at(run->environment.habitat, &run->conditions_cache, &run->choice.place, t)
                                : conditions_at(run->environment.table, t);
}
static f64 contact_time(const TransientRun *run, const Conditions *conditions, f64 t)
{
    return run->behaviour_rules ? t - run->contact_start_s
                                : t - row_or_default(conditions->soil_contact_start_s, run->start_time_s);
}

// data: the TransientRun
static void transient_rates(void *data, f64 t, const f64 *y, f64 *dydt)
{
    TimeBlock("derivatives");
    TransientRun *run = (TransientRun *)data;
    const Conditions conditions = conditions_now(run, t);
    body_derivatives(run->animal, &run->inputs, &run->layout, &conditions, contact_time(run, &conditions, t), y,
                     &run->choice.posture, dydt, &run->skin_guess);
}
// Events: lethal dehydration (m / W - hydration_lethal crosses zero) and full hydration
// (1 - m / W crosses a little below zero, so a long step cannot carry the body past m = W,
// where drinking and urination switch).
static f64 hydration_event_margin(void *data, const f64 *y)
{
    const TransientRun *run = (const TransientRun *)data;
    const f64 overfull = 1.0e-9;
    const f64 hydration = y[run->layout.body_mass] / run->animal->standard_mass_kg;
    return minimum(hydration - run->parameters->hydration_lethal, 1.0 + overfull - hydration);
}

// (g) at a rate and in refills
static f64 drunk_g(const TransientRun *run, const f64 *y)
{
    return 1000.0 * ((run->layout.drinking >= 0 ? y[run->layout.drinking] : 0.0) + run->refill_kg);
}

static void record_output(TransientRun *run, f64 t, const f64 *y)
{
    TimeBlock("output row");
    run->has_output = true;
    run->last_output_s = t;
    const StateLayout *layout = &run->layout;
    const Conditions conditions = conditions_now(run, t);
    const NodeTemperatures nodes = node_temperatures_in_state(run->animal, layout, y);
    const Fluxes fluxes_now =
        fluxes(run->animal, &run->inputs, &conditions, contact_time(run, &conditions, t), y[layout->temperature_core],
               y[layout->body_mass], &run->choice.posture, true, 0, &nodes);
    const f64 standard_mass_g = run->animal->standard_mass_kg / kilograms_per_gram;
    const DebOutput deb = {run->budget, &run->deb_state, &run->deb_step, run->deb_seconds, run->foraging};
    const DebOutput *with_deb = run->budget ? &deb : 0;
    const LifeOutput where_in_life = life_output(&run->life, run->budget, &run->deb_state);
    const DrinkingOutput drank = {drunk_g(run, y)};
    const DrinkingOutput *with_drinking = run->drinking ? &drank : 0;
    if (!run->behaviour_rules)
    {
        append_result_row(&run->result, t, standard_mass_g, &fluxes_now, &conditions, y, run->rehydration_event_count,
                          run->rehydration_water_kg * 1000.0, 0, with_deb, &where_in_life, with_drinking,
                          &run->node_columns);
        return;
    }
    const BehaviourOutput where = {
        &run->choice, retreat_depth_cm(run->environment.habitat->microclimate, &run->choice),
        is_active(run->behaviour_rules, run->animal, &run->choice, y[layout->temperature_core], y[layout->body_mass])};
    append_result_row(&run->result, t, standard_mass_g, &fluxes_now, &conditions, y, run->rehydration_event_count,
                      run->rehydration_water_kg * 1000.0, &where, with_deb, &where_in_life, with_drinking,
                      &run->node_columns);
}

static void stop_run(TransientRun *run, f64 t, const char *reason)
{
    if (!(run->has_output && run->last_output_s == t)) // not twice at an output time
        record_output(run, t, run->integrator.state);
    run->stopped = true;
    run->stop_time_s = t;
    run->stop_reason = reason;
}

// Full hydration: m = W. Lethal dehydration: rehydrate, or stop with a last output.
// Returns whether the run goes on.
static bool continue_after_event(TransientRun *run)
{
    const f64 t = run->integrator.time;
    const f64 standard_mass_kg = run->animal->standard_mass_kg;
    f64 y[max_ode_states];
    memcpy(y, run->integrator.state, sizeof(y));
    if (y[run->layout.body_mass] > standard_mass_kg)
    {
        y[run->layout.body_mass] = standard_mass_kg;
        ++run->full_hydration_event_count;
        set_state(&run->integrator, y);
        return true;
    }
    if (!run->rehydrates_at_lethal)
    {
        stop_run(run, t, "lethal dehydration");
        return false;
    }
    ++run->rehydration_event_count;
    append(run->arena, &run->event_times, t);
    run->rehydration_water_kg += standard_mass_kg - y[run->layout.body_mass];
    y[run->layout.body_mass] = standard_mass_kg;
    set_state(&run->integrator, y);
    if (!(hydration_event_margin(run, y) > 0.0)) // rehydrated but still lethal: the same event again, forever
    {
        fail("a rehydrated body is still at lethal dehydration (hydration_lethal %g)",
             run->parameters->hydration_lethal);
        return false;
    }
    return true;
}

// Through the events on the way. Returns whether the run goes on.
static bool advance_to(TransientRun *run, f64 t)
{
    while (advance_to(&run->integrator, t) == IntegrationOutcome_event)
    {
        if (!continue_after_event(run))
            return false;
    }
    return !failed(); // e.g. a step below the minimum
}

// with the DEB stomach; a satiated animal does not forage
static bool is_satiated(const TransientRun *run)
{
    const Parameters *pars = run->shared_settings;
    if (!run->budget || !pars->deb_gut)
        return false;
    const DebState *state = &run->deb_state;
    const f64 volume = state->length_cm * state->length_cm * state->length_cm;
    return state->stomach_J >= pars->deb_stomach_satiation * pars->deb_E_sm * volume;
}

// At every environment time: the place of the coming hour. In a dry pond the animal stops or waits on
// the dry bed (on_dry_pond). Returns whether the run goes on.
static bool choose_for_hour(TransientRun *run, u64 hour_index)
{
    if (!run->behaviour_rules || hour_index + 1 >= run->environment_times.count)
        return true;
    const StateLayout *layout = &run->layout;
    const BehaviourRules *rules = run->behaviour_rules;
    const Microclimate *climate = run->environment.habitat->microclimate;
    run->memory.satiated = is_satiated(run);
    const f64 *y = run->integrator.state;
    const f64 t = run->environment_times.values[hour_index],
              hours = (run->environment_times.values[hour_index + 1] - t) / 3600.0;
    const NodeTemperatures nodes = node_temperatures_in_state(run->animal, layout, y);
    Choice next = egg_stays_put(run->budget, &run->deb_state)
                      ? rules->default_choice
                      : make_choice(rules, &run->memory, run->animal, &run->inputs, run->environment.habitat,
                                    &run->conditions_cache, hour_index, t,
                                    run->environment_times.values[hour_index + 1], y[layout->temperature_core],
                                    y[layout->body_mass], &run->choice, t - run->contact_start_s, &nodes);
    const bool dry = !climate_water_present(climate, hour_index);
    const Choice bed = choice_on_dry_pond(run->animal);
    if (next.place.microhabitat.kind == MicrohabitatKind_water && dry)
    {
        if (run->animal->options.on_dry_pond == OnDryPond_stop)
        {
            stop_run(run, t, "dry pond");
            return false;
        }
        next = bed;
        run->on_dry_bed = true;
    }
    else if (!dry || !same_choice(&next, &bed))
    {
        run->on_dry_bed = false;
    }
    if (run->on_dry_bed)
        run->hours_dry_bed += hours;
    // it does not enter a pond under ice (enters_water_under_ice)
    if (blocked_by_ice(run->animal, climate, hour_index, &run->choice, &next))
        next = run->choice;
    if (blocked_by_ice(run->animal, climate, hour_index, &next, &rules->default_choice))
        run->hours_waiting_ice += hours; // its usual place is the water
    *hours_by_kind(next.place.microhabitat.kind, &run->hours_surface, &run->hours_retreat, &run->hours_water) += hours;
    if (is_active(rules, run->animal, &next, y[layout->temperature_core], y[layout->body_mass]))
        run->hours_active += hours;
    if (same_choice(&next, &run->choice))
        return true;
    if (!same_soil(&next.place, &run->choice.place))
        run->contact_start_s = t;
    run->choice = next;
    ++run->place_change_count;
    set_state(&run->integrator, y); // the derivatives change with the place,
    restart_step(&run->integrator); // and so may the time scale
    return true;
}

// At every environment time: the budget advances by the integrated c_T of the hour, a ready clutch may
// be laid, and W becomes the new wet mass (m / W kept). Stops on starvation (scaled reserve
// below 0.1) or ageing (survival below 0.5, deb_ageing_death = median). Returns whether the
// run goes on.
static bool update_energy_budget(TransientRun *run, f64 t)
{
    const StateLayout *layout = &run->layout;
    const Parameters *animal_pars = run->parameters;
    f64 y[max_ode_states];
    memcpy(y, run->integrator.state, sizeof(y));
    run->deb_seconds = t - run->deb_time;
    update_breeding_season(&run->budget->reproduction, &run->deb_state, conditions_now(run, run->deb_time).day_of_year,
                           run->shared_settings->latitude_deg, run->deb_temperature_C, run->deb_seconds / 3600.0);
    run->deb_step = advance_energy_budget(run->budget, &run->deb_state, y[layout->deb_time], run->foraging,
                                          y[layout->deb_time] / maximum(run->deb_seconds / seconds_per_day, 1.0e-30),
                                          run->food_f, run->deb_temperature_C);
    run->deb_time = t;
    const f64 core = y[layout->temperature_core];
    // a clutch is laid (viviparous: the young are born)
    if (core >= animal_pars->temperature_voluntary_min_C && core <= animal_pars->temperature_voluntary_max_C &&
        has(&run->animal->options.spawning_places, run->choice.place.microhabitat.kind))
    {
        spawn(run->budget, &run->deb_state);
    }
    const f64 standard_mass_kg = body_standard_mass_g(animal_pars, run->budget, &run->deb_state) * kilograms_per_gram;
    y[layout->body_mass] *= standard_mass_kg / run->animal->standard_mass_kg;
    set_standard_mass(run->animal, standard_mass_kg / kilograms_per_gram);
    y[layout->deb_time] = 0.0;
    set_state(&run->integrator, y);
    if (run->deb_state.starved)
    {
        stop_run(run, t, "starvation");
        return false;
    }
    if (died_of_ageing(run->budget, &run->deb_state))
    {
        stop_run(run, t, "ageing");
        return false;
    }
    return true;
}

// For the coming hour: foraging, the food, and the budget's rates at T_ref.
static void plan_energy_budget(TransientRun *run)
{
    const StateLayout *layout = &run->layout;
    const Parameters *animal_pars = run->parameters;
    const f64 *y = run->integrator.state;
    const f64 core = y[layout->temperature_core];
    const MicrohabitatKind kind = run->choice.place.microhabitat.kind;
    const bool born = deb_stage(run->budget, &run->deb_state) >= DebStage_juvenile;
    run->foraging = forages(animal_pars, &run->animal->options, born, kind, core,
                            y[layout->body_mass] / run->animal->standard_mass_kg, is_satiated(run));
    // f = deb_f X / (X + K)
    const Conditions now = conditions_now(run, run->integrator.time);
    run->food_f = functional_response(animal_pars, food_density(animal_pars, &now, kind));
    run->deb_temperature_C = core;
    run->inputs.carrying_embryo = carried_by_mother(run->budget, &run->deb_state);
    const DebFlows rates = deb_flows_per_day(run->budget, &run->deb_state, run->foraging, run->food_f, core);
    set_body_inputs_from_budget(run->shared_settings, run->budget, &rates, &run->inputs);
    set_state(&run->integrator, y); // the derivatives changed
}

// At an environment time: the animal of the hour; a new one keeps m / W.
static void change_animal(TransientRun *run, u64 hour_index)
{
    if (!run->life.cycle_changes || !select_animal(&run->life, hour_index, run->budget, &run->deb_state))
        return;
    const StateLayout *layout = &run->layout;
    f64 y[max_ode_states];
    memcpy(y, run->integrator.state, sizeof(y));
    const f64 hydration = y[layout->body_mass] / run->animal->standard_mass_kg;
    LifeAnimal *next = &run->life.animals[run->life.current_animal];
    if (run->budget)
    {
        set_standard_mass(&next->animal, body_standard_mass_g(run->life.parameters[run->life.current_animal],
                                                              run->budget, &run->deb_state));
    }
    // a node the last animal did not have starts at the core temperature
    if (layout->shell >= 0 && next->animal.has_shell && !run->animal->has_shell)
        y[layout->shell] = y[layout->temperature_core];
    if (layout->limbs >= 0 && next->animal.has_limbs && !run->animal->has_limbs)
        y[layout->limbs] = y[layout->temperature_core];
    y[layout->body_mass] = hydration * next->animal.standard_mass_kg;
    // with behaviour, the same orientation and body state (by name)
    run->choice.posture = run->behaviour_rules ? posture_like(&next->animal, &run->choice.posture, run->animal)
                                               : next->animal.default_posture;
    run->animal = &next->animal;
    run->behaviour_rules = behaviour_of(next);
    run->parameters = run->life.parameters[run->life.current_animal];
    if (!run->behaviour_rules)
        run->choice.place.microhabitat.kind = microhabitat_kind(run->parameters->microhabitat);
    ++run->animal_change_count;
    set_state(&run->integrator, y);
    restart_step(&run->integrator);
}

// At every environment time, before the choice of place (whose predictions include it): thirst.
static void plan_drinking(TransientRun *run)
{
    if (!run->drinking)
        return;
    const StateLayout *layout = &run->layout;
    f64 y[max_ode_states];
    memcpy(y, run->integrator.state, sizeof(y));
    const Drinking how = run->animal->options.drinking;
    run->thirsty = how != Drinking_none &&
                   drinking_thirsty(run->parameters, run->thirsty, y[layout->body_mass] / run->animal->standard_mass_kg,
                                    y[layout->temperature_core]);
    const bool at_rate = run->thirsty && how == Drinking_rate;
    if (at_rate == run->inputs.drinking)
        return;
    run->inputs.drinking = at_rate;
    set_state(&run->integrator, y); // the derivatives changed
}

// After the choice of place: m -> m + a (W - m), a the water available.
static void refill(TransientRun *run, f64 t)
{
    if (!run->drinking || !run->thirsty || run->animal->options.drinking != Drinking_refill)
        return;
    const StateLayout *layout = &run->layout;
    const f64 available = conditions_now(run, t).drinking_water_available;
    f64 y[max_ode_states];
    memcpy(y, run->integrator.state, sizeof(y));
    const f64 deficit = maximum(run->animal->standard_mass_kg - y[layout->body_mass], 0.0);
    const f64 drunk = available > 0.0 ? available * deficit : 0.0;
    if (!(drunk > 0.0))
        return;
    y[layout->body_mass] += drunk;
    run->refill_kg += drunk;
    ++run->refill_count;
    set_state(&run->integrator, y);
    restart_step(&run->integrator);
}

// or -1
static s64 hour_index_at(const TransientRun *run, f64 t)
{
    const f64 tolerance = run->targets.time_tolerance;
    const u64 next = first_not_below(run->environment_times.values, run->environment_times.count, t - tolerance);
    if (next == run->environment_times.count || fabs(run->environment_times.values[next] - t) >= tolerance)
        return -1;
    return (s64)next;
}

// Made in place: the integrator keeps the run's address, so the run never moves.
static void set_up_transient_run(TransientRun *started, const LifeCycle *cycle, RunEnvironment environment)
{
    TransientRun *run = started;
    run->memory.arena = run->arena;
    run->food_f = 1.0;
    run->stop_reason = "none";
    run->skin_guess = no_skin_guess;
    run->inputs = default_body_inputs();
    run->deb_state = default_deb_state();
    const Parameters *pars = &cycle->stages[0];
    run->shared_settings = pars;
    run->environment = environment;
    if (pars->deb)
    {
        run->energy_budget = make_energy_budget(pars);
        run->budget = &run->energy_budget;
        if (failed())
            return;
        run->deb_state = initial_deb_state(run->budget);
    }
    run->life = make_life_animals(cycle, environment.habitat, run->budget, &run->deb_state, run->arena);
    if (failed())
        return;
    run->inputs.budget = run->budget;
    LifeAnimal *first_animal = &run->life.animals[run->life.current_animal];
    run->animal = &first_animal->animal;
    run->behaviour_rules = behaviour_of(first_animal);
    run->parameters = run->life.parameters[run->life.current_animal];
    run->environment_times = run->behaviour_rules ? environment.habitat->times : environment.table->times;
    run->start_time_s = run->environment_times.values[0];
    const f64 end = run->environment_times.values[run->environment_times.count - 1];
    F64List output_times = {};
    if (!(pars->output_interval_s >= 0.0) ||
        (pars->output_interval_s > 0.0 && (end - run->start_time_s) / pars->output_interval_s > 1e7))
    {
        fail("output_interval_s must be 0 (the environment times) or a positive interval giving at most 10 million "
             "outputs: %g",
             pars->output_interval_s);
        return;
    }
    if (pars->output_interval_s > 0.0)
    {
        for (f64 t = run->start_time_s; t < end - 1e-9; t += pars->output_interval_s)
            append(run->arena, &output_times, t);
        append(run->arena, &output_times, end);
    }
    else
    {
        for (u64 k = 0; k < run->environment_times.count; ++k)
            append(run->arena, &output_times, run->environment_times.values[k]);
    }
    // without behaviour, the posture and the place of the parameters: of the place, only its kind
    // (its conditions are the environment table's)
    run->choice = run->behaviour_rules ? run->behaviour_rules->default_choice : Choice{};
    if (!run->behaviour_rules)
    {
        run->choice.posture = run->animal->default_posture;
        run->choice.place.microhabitat.kind = microhabitat_kind(run->parameters->microhabitat);
    }
    run->contact_start_s = run->start_time_s;
    // temperature_initial_C = -999: the first air temperature
    run->drinking = drinks(cycle, false);
    run->node_columns = node_columns(cycle);
    run->layout = state_layout(run->budget != 0, drinks(cycle, true), run->node_columns.shell, run->node_columns.limbs);
    const StateLayout *layout = &run->layout;
    f64 state[max_ode_states] = {};
    const Conditions first = conditions_now(run, run->start_time_s);
    state[layout->temperature_core] =
        pars->temperature_initial_C <= -998.0 ? first.temperature_air_C : pars->temperature_initial_C;
    state[layout->body_mass] = pars->hydration_initial * run->animal->standard_mass_kg;
    if (layout->shell >= 0)
        state[layout->shell] = state[layout->temperature_core];
    if (layout->limbs >= 0)
        state[layout->limbs] = state[layout->temperature_core];

    SolverOptions options = default_solver_options();
    options.method = run->animal->options.solver;
    // the states the rates depend on (the others are totals)
    options.coupled_states[options.coupled_state_count++] = (u64)layout->temperature_core;
    options.coupled_states[options.coupled_state_count++] = (u64)layout->body_mass;
    if (layout->shell >= 0)
        options.coupled_states[options.coupled_state_count++] = (u64)layout->shell;
    if (layout->limbs >= 0)
        options.coupled_states[options.coupled_state_count++] = (u64)layout->limbs;
    const NamedValue settings[] = {{"solver_step_max_s", pars->solver_step_max_s},
                                   {"solver_tolerance", pars->solver_tolerance},
                                   {"solver_tolerance_C", pars->solver_tolerance_C},
                                   {"solver_tolerance_water", pars->solver_tolerance_water}};
    for (u64 setting_index = 0; setting_index < array_count(settings); ++setting_index)
    {
        const NamedValue *setting = &settings[setting_index];
        if (!(setting->value > 0.0))
        {
            fail("%s must be positive", setting->name);
            return;
        }
    }
    options.maximum_step_s = pars->solver_step_max_s;
    // the absolute tolerance is needed because the totals start at 0
    for (u64 i = 0; i < layout->size; ++i)
    {
        options.relative_tolerance[i] = pars->solver_tolerance_water;
        options.absolute_tolerance[i] = pars->solver_tolerance_water * run->animal->standard_mass_kg;
    }
    if (run->budget)
        options.absolute_tolerance[layout->deb_time] = 1.0e-8; // d
    const s64 temperature_nodes[] = {layout->temperature_core, layout->shell, layout->limbs};
    for (u64 node_index = 0; node_index < array_count(temperature_nodes); ++node_index)
    {
        const s64 node = temperature_nodes[node_index];
        if (node < 0)
            continue;
        options.relative_tolerance[node] = pars->solver_tolerance;
        options.absolute_tolerance[node] = pars->solver_tolerance_C;
    }

    run->deb_time = run->start_time_s;
    run->deb_temperature_C = state[layout->temperature_core];
    const DebOutput deb_output = {run->budget, &run->deb_state, &run->deb_step, 0.0, false};
    const LifeOutput first_life = life_output(&run->life, run->budget, &run->deb_state);
    result_column_names(&run->result, run->behaviour_rules != 0, run->budget ? &deb_output : 0, &first_life,
                        run->drinking, &run->node_columns);
    run->result.cells.capacity = (output_times.count + 1) * run->result.column_count;
    run->result.cells.values = push_array(run->result.arena, f64, run->result.cells.capacity);
    run->rehydrates_at_lethal =
        choose_option("on_lethal_dehydration", pars->on_lethal_dehydration, on_lethal_dehydration_names,
                      OnLethalDehydration_count, "") == OnLethalDehydration_rehydrate;
    if (failed())
        return;
    run->targets = integration_targets(output_times.values, output_times.count, &run->environment_times,
                                       run->start_time_s, run->arena);
    options.time_tolerance_s = run->targets.time_tolerance;
    run->integrator = make_ode_integrator(transient_rates, hydration_event_margin, run, state, layout->size,
                                          run->start_time_s, &options, run->arena);
}

// The first hour (an event at once if the animal starts below lethal hydration). Returns
// whether the run goes on.
static bool run_first_hour(TransientRun *run)
{
    if (!advance_to(run, run->start_time_s))
        return false;
    if (run->budget)
        plan_energy_budget(run);
    if (run->targets.start_is_output)
        record_output(run, run->start_time_s, run->integrator.state);
    plan_drinking(run);
    if (!choose_for_hour(run, 0))
        return false;
    refill(run, run->start_time_s);
    if (run->budget)
        plan_energy_budget(run);
    return !failed(); // checked once for the steps above
}

// At target i: the output, and at an environment time the hour's steps in order. Returns whether the run
// goes on.
static bool handle_target(TransientRun *run, u64 i)
{
    const f64 t = run->targets.times[i];
    const bool hourly = run->behaviour_rules || run->budget || run->life.cycle_changes || run->drinking;
    const s64 hour_index = hourly ? hour_index_at(run, t) : -1;
    if (run->budget && hour_index >= 0 && !update_energy_budget(run, t))
        return false;
    if (run->targets.is_output[i])
        record_output(run, t, run->integrator.state);
    if (hour_index < 0)
        return true;
    change_animal(run, (u64)hour_index);
    plan_drinking(run);
    if (!choose_for_hour(run, (u64)hour_index))
        return false;
    refill(run, t);
    if (run->budget)
        plan_energy_budget(run);
    return !failed(); // once for the whole hour
}

static void finish_transient(TransientRun *run, SimulationResult *out)
{
    const OdeIntegrator *integrator = &run->integrator;
    TextBuilder times = make_text_builder(out->arena);
    for (u64 i = 0; i < run->event_times.count; ++i)
        append_format(&times, "%s%.10g", i ? ";" : "", run->event_times.values[i]);
    memcpy(out->columns, run->result.columns, run->result.column_count * sizeof(const char *));
    out->column_count = run->result.column_count;
    out->cells = run->result.cells;
    out->stopped_early = run->stopped;
    out->stop_time_s = run->stopped ? run->stop_time_s : 0.0;
    out->stop_reason = run->stop_reason;
    add_info(out, "mode", "transient");
    add_info(out, "stopped_early", run->stopped ? "true" : "false");
    add_info(out, "stop_time_s", run->stopped ? number_text(run->stop_time_s).chars : "NA");
    add_info(out, "stop_reason", out->stop_reason);
    add_info(out, "rehydration_events", integer_text(run->rehydration_event_count).chars);
    add_info(out, "rehydration_g", number_text(run->rehydration_water_kg * 1000.0).chars);
    add_info(out, "rehydration_times_s", times.chars);
    add_info(out, "steps_accepted", integer_text(integrator->accepted_steps).chars);
    add_info(out, "steps_rejected", integer_text(integrator->rejected_steps).chars);
    add_info(out, "evaluations", integer_text(integrator->evaluations).chars);
    add_info(out, "full_hydration_events", integer_text(run->full_hydration_event_count).chars);
    add_info(out, "steps_rosenbrock", integer_text(integrator->rosenbrock_steps).chars);
    if (run->life.cycle_changes)
        add_info(out, "animal_changes", integer_text(run->animal_change_count).chars);
    if (run->drinking)
    {
        add_info(out, "drinking_g", number_text(drunk_g(run, integrator->state)).chars);
        add_info(out, "drinking_refills", integer_text(run->refill_count).chars);
    }
    if (run->budget)
    {
        add_info(out, "deb_E_0", number_text(run->budget->egg_reserve_J).chars);
        add_info(out, "deb_eggs", number_text(run->deb_state.eggs_laid).chars);
        add_info(out, "deb_clutches", number_text(run->deb_state.clutches_laid).chars);
        if (continuous_reproduction(run->budget))
        {
            add_info(out, "deb_reproduction_released_J", number_text(run->deb_state.reproduction_released_J).chars);
        }
    }
    if (run->behaviour_rules)
    {
        add_info(out, "hours_surface", number_text(run->hours_surface).chars);
        add_info(out, "hours_retreat", number_text(run->hours_retreat).chars);
        add_info(out, "hours_water", number_text(run->hours_water).chars);
        add_info(out, "hours_active", number_text(run->hours_active).chars);
        add_info(out, "place_changes", integer_text(run->place_change_count).chars);
        add_info(out, "predictions", integer_text(run->memory.prediction_count).chars);
        if (climate_has_water(run->environment.habitat->microclimate))
        {
            add_info(out, "hours_dry_bed", number_text(run->hours_dry_bed).chars);
        }
        if (!(run->environment.habitat->microclimate->water_ice_m.count == 0))
            add_info(out, "hours_waiting_ice", number_text(run->hours_waiting_ice).chars);
    }
}

static void run_transient_in(const LifeCycle *cycle, RunEnvironment environment, SimulationResult *out, Arena *arena)
{
    TimeBlock("transient run");
    TransientRun run = {};
    run.arena = arena;
    run.result.arena = out->arena; // the rows outlive the run
    set_up_transient_run(&run, cycle, environment);
    if (failed())
        return;
    bool running = run_first_hour(&run);
    if (failed())
        return;
    for (u64 i = 0; running && !failed() && i < run.targets.count; ++i)
        running = advance_to(&run, run.targets.times[i]) && handle_target(&run, i);
    if (failed())
    {
        add_to_error(" (transient run, at t = %.10g s)", run.integrator.time);
        return;
    }
    finish_transient(&run, out);
}
static void run_transient(const LifeCycle *cycle, RunEnvironment environment, SimulationResult *out)
{
    Arena arena = {};
    run_transient_in(cycle, environment, out, &arena);
    free_arena(&arena);
}
