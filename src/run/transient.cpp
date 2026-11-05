#include "transient.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <math.h>
#include <stdio.h>

#include "../animal/geometry.h"
#include "../animal/life_cycle.h"
#include "../balance/heat_water_balance.h"
#include "../base/arena.h"
#include "../base/numbers.h"
#include "../base/profiler.h"
#include "../base/text.h"
#include "../behaviour/behaviour.h"
#include "../deb/energy_budget.h"
#include "../numerics/ode_solver.h"
#include "../parameters/options.h"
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
static bool is_output_time(const f64 *outputs, u64 output_count, f64 epsilon, f64 t)
{
    const u64 next = first_not_below(outputs, output_count, t - epsilon);
    return next < output_count && fabs(outputs[next] - t) < epsilon;
}

static IntegrationTargets integration_targets(const f64 *output_times, u64 output_count, const Numbers *breakpoints,
                                              f64 start_time, Arena *arena)
{
    IntegrationTargets targets = {};
    f64 *outputs = push_array(arena, f64, output_count);
    memcpy(outputs, output_times, output_count * sizeof(f64));
    sort_increasing(outputs, output_count);
    const f64 end_time = outputs[output_count - 1];
    const f64 epsilon = 1.0e-9 * maximum(1.0, fabs(end_time));
    targets.time_tolerance = epsilon;
    f64 *times = push_array(arena, f64, output_count + breakpoints->count);
    u64 count = 0;
    for (u64 t_index = 0; t_index < output_count; ++t_index)
    {
        f64 t = outputs[t_index];
        if (t > start_time + epsilon)
            times[count++] = t;
    }
    for (u64 t_index = 0; t_index < breakpoints->count; ++t_index)
    {
        f64 t = breakpoints->values[t_index];
        if (t > start_time + epsilon && t < end_time - epsilon)
            times[count++] = t;
    }
    sort_increasing(times, count);
    u64 kept = 0;
    for (u64 i = 0; i < count; ++i)
    {
        if (kept == 0 || !(fabs(times[kept - 1] - times[i]) < epsilon))
            times[kept++] = times[i];
    }
    targets.times = times;
    targets.count = kept;
    targets.is_output = push_array(arena, u8, kept);
    for (u64 t_index = 0; t_index < kept; ++t_index)
        targets.is_output[t_index] = is_output_time(outputs, output_count, epsilon, times[t_index]);
    targets.start_is_output = is_output_time(outputs, output_count, epsilon, start_time);
    return targets;
}

// A transient run of one animal (with its life cycle); the functions below advance it.
struct TransientRun
{
    Arena *arena;               // temporary memory of the integrator and behaviour
    const Parameters *settings; // shared by every stage and period
    RunEnvironment environment;
    EnergyBudget energy_budget;
    EnergyBudget *budget; // &energy_budget with the DEB model, else null
    DebState deb_state;
    LifeAnimals life;
    Animal *animal;                  // of the hour
    const BehaviourRules *behaviour; // or null
    const Parameters *parameters;
    s64 animal_changes;
    Numbers knots; // the times of the environment (not a copy)
    f64 start;
    IntegrationTargets targets;
    Place place;
    PlaceRows place_rows; // the rows of the places evaluated last (microhabitats.h)
    f64 contact_start;    // when it came onto its soil
    StateLayout layout;
    SkinGuess skin_guess;
    OdeIntegrator integrator;
    BodyInputs inputs; // set by plan_energy_budget() and plan_drinking()
    BehaviourMemory memory;
    DebStep deb_step; // over the last hour
    f64 deb_seconds, deb_time;
    bool foraging;          // in the hour that ends at the next knot
    f64 food_f;             // its scaled functional response
    f64 deb_temperature_C;  // the body temperature at its start (kappa(T), romoli)
    bool drinking, thirsty; // any stage drinks; thirsty in the coming hour
    s64 refills;
    f64 refill_kg;
    bool rehydrate; // at lethal dehydration (else stop)
    s32 events;
    s64 full_events;
    f64 rehydration_water_kg;
    F64List event_times;
    f64 hours_surface, hours_retreat, hours_water, hours_active, hours_dry_bed, hours_waiting_ice;
    bool has_output;
    f64 last_output_s;
    bool on_dry_bed;
    s64 place_changes;
    bool stopped;
    f64 stop_time;
    const char *stop_reason; // a text of the code
    NodeColumns nodes;
    SimulationResult out;
};

static Conditions conditions_now(TransientRun *run, f64 t)
{
    return run->behaviour ? conditions_at(run->environment.places, &run->place_rows, &run->place.microhabitat,
                                          position(&run->place), t)
                          : conditions_at(run->environment.table, t);
}
static f64 contact_time(const TransientRun *run, const Conditions *c, f64 t)
{
    return run->behaviour ? t - run->contact_start : t - row_or_default(c->soil_contact_start_s, run->start);
}

// data: the TransientRun
static void transient_rates(void *data, f64 t, const f64 *y, f64 *dydt)
{
    TimeBlock("derivatives");
    TransientRun *run = (TransientRun *)data;
    const Conditions c = conditions_now(run, t);
    derivatives(run->animal, &run->inputs, &run->layout, &c, contact_time(run, &c, t), y, &run->place.posture, dydt,
                &run->skin_guess);
}
// Events: lethal dehydration (m / W - hydration_lethal crosses zero) and full hydration
// (1 - m / W crosses a little below zero, so a long step cannot carry the body past m = W,
// where drinking and urination switch).
static f64 lethal_or_full(void *data, const f64 *y)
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
    const StateLayout *l = &run->layout;
    const Conditions c = conditions_now(run, t);
    const BodyNodes nodes = nodes_in(run->animal, l, y);
    const Fluxes f = fluxes(run->animal, &run->inputs, &c, contact_time(run, &c, t), y[l->temperature_core],
                            y[l->body_mass], &run->place.posture, true, 0, &nodes);
    const f64 standard_mass_g = run->animal->standard_mass_kg / kilograms_per_gram;
    const DebOutput deb = {run->budget, &run->deb_state, &run->deb_step, run->deb_seconds, run->foraging};
    const DebOutput *with_deb = run->budget ? &deb : 0;
    const LifeOutput where_in_life = life_output(&run->life, run->budget, &run->deb_state);
    const DrinkingOutput drank = {drunk_g(run, y)};
    const DrinkingOutput *with_drinking = run->drinking ? &drank : 0;
    if (!run->behaviour)
    {
        flux_row(&run->out, t, standard_mass_g, &f, &c, y, run->events, run->rehydration_water_kg * 1000.0, 0, with_deb,
                 &where_in_life, with_drinking, &run->nodes);
        return;
    }
    const BehaviourOutput where = {
        &run->place, retreat_depth_cm(run->environment.places->climate, &run->place),
        is_active(run->behaviour, run->animal, &run->place, y[l->temperature_core], y[l->body_mass])};
    flux_row(&run->out, t, standard_mass_g, &f, &c, y, run->events, run->rehydration_water_kg * 1000.0, &where,
             with_deb, &where_in_life, with_drinking, &run->nodes);
}

static void stop_run(TransientRun *run, f64 t, const char *reason)
{
    if (!(run->has_output && run->last_output_s == t)) // not twice at an output time
        record_output(run, t, run->integrator.state);
    run->stopped = true;
    run->stop_time = t;
    run->stop_reason = reason;
}

// Full hydration: m = W. Lethal dehydration: rehydrate, or stop with a last output.
// Returns whether the run goes on.
static bool continue_after_event(TransientRun *run)
{
    const f64 t = run->integrator.time;
    const f64 standard_mass_kg = run->animal->standard_mass_kg;
    f64 y[ode_states_most];
    memcpy(y, run->integrator.state, sizeof(y));
    if (y[run->layout.body_mass] > standard_mass_kg)
    {
        y[run->layout.body_mass] = standard_mass_kg;
        ++run->full_events;
        set_state(&run->integrator, y);
        return true;
    }
    if (!run->rehydrate)
    {
        stop_run(run, t, "lethal dehydration");
        return false;
    }
    ++run->events;
    append(run->arena, &run->event_times, t);
    run->rehydration_water_kg += standard_mass_kg - y[run->layout.body_mass];
    y[run->layout.body_mass] = standard_mass_kg;
    set_state(&run->integrator, y);
    if (!(lethal_or_full(run, y) > 0.0)) // rehydrated but still lethal: the same event again, forever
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
static bool satiated(const TransientRun *run)
{
    const Parameters *p = run->settings;
    if (!run->budget || !p->deb_gut)
        return false;
    const DebState *s = &run->deb_state;
    const f64 volume = s->length_cm * s->length_cm * s->length_cm;
    return s->stomach_J >= p->deb_stomach_satiation * p->deb_E_sm * volume;
}

// At every knot: the place of the coming hour. In a dry pond the animal stops or waits on
// the dry bed (on_dry_pond). Returns whether the run goes on.
static bool choose_place(TransientRun *run, u64 knot)
{
    if (!run->behaviour || knot + 1 >= run->knots.count)
        return true;
    const StateLayout *l = &run->layout;
    const BehaviourRules *rules = run->behaviour;
    const Microclimate *climate = run->environment.places->climate;
    run->memory.satiated = satiated(run);
    const f64 *y = run->integrator.state;
    const f64 t = run->knots.values[knot], hours = (run->knots.values[knot + 1] - t) / 3600.0;
    const BodyNodes nodes = nodes_in(run->animal, l, y);
    Place next = egg_stays_put(run->budget, &run->deb_state)
                     ? rules->default_place
                     : choose_place(rules, &run->memory, run->animal, &run->inputs, run->environment.places,
                                    &run->place_rows, knot, t, run->knots.values[knot + 1], y[l->temperature_core],
                                    y[l->body_mass], &run->place, t - run->contact_start, &nodes);
    const bool dry = !climate_water_present(climate, knot);
    const Place bed = dry_bed(run->animal);
    if (next.microhabitat.kind == MicrohabitatKind_water && dry)
    {
        if (run->animal->options.on_dry_pond == OnDryPond_stop)
        {
            stop_run(run, t, "dry pond");
            return false;
        }
        next = bed;
        run->on_dry_bed = true;
    }
    else if (!dry || !same_place(&next, &bed))
    {
        run->on_dry_bed = false;
    }
    if (run->on_dry_bed)
        run->hours_dry_bed += hours;
    // it does not enter a pond under ice (enters_water_under_ice)
    if (blocked_by_ice(run->animal, climate, knot, &run->place, &next))
        next = run->place;
    if (blocked_by_ice(run->animal, climate, knot, &next, &rules->default_place))
        run->hours_waiting_ice += hours; // its usual place is the water
    *hours_by_kind(next.microhabitat.kind, &run->hours_surface, &run->hours_retreat, &run->hours_water) += hours;
    if (is_active(rules, run->animal, &next, y[l->temperature_core], y[l->body_mass]))
        run->hours_active += hours;
    if (same_place(&next, &run->place))
        return true;
    if (!same_soil(&next, &run->place))
        run->contact_start = t;
    run->place = next;
    ++run->place_changes;
    set_state(&run->integrator, y); // the derivatives change with the place,
    restart_step(&run->integrator); // and so may the time scale
    return true;
}

// At every knot: the budget advances by the integrated c_T of the hour, a ready clutch may
// be laid, and W becomes the new wet mass (m / W kept). Stops on starvation (scaled reserve
// below 0.1) or ageing (survival below 0.5, deb_ageing_death = median). Returns whether the
// run goes on.
static bool update_energy_budget(TransientRun *run, f64 t)
{
    const StateLayout *l = &run->layout;
    const Parameters *q = run->parameters;
    f64 y[ode_states_most];
    memcpy(y, run->integrator.state, sizeof(y));
    run->deb_seconds = t - run->deb_time;
    update_breeding_season(&run->budget->reproduction, &run->deb_state, conditions_now(run, run->deb_time).day_of_year,
                           run->settings->latitude_deg, run->deb_temperature_C, run->deb_seconds / 3600.0);
    run->deb_step = advance(run->budget, &run->deb_state, y[l->deb_time], run->foraging,
                            y[l->deb_time] / maximum(run->deb_seconds / seconds_per_day, 1.0e-30), run->food_f,
                            run->deb_temperature_C);
    run->deb_time = t;
    const f64 core = y[l->temperature_core];
    // a clutch is laid (viviparous: the young are born)
    const MicrohabitatKind where = run->behaviour ? run->place.microhabitat.kind : microhabitat_kind(q->microhabitat);
    if (core >= q->temperature_voluntary_min_C && core <= q->temperature_voluntary_max_C &&
        has(&run->animal->options.spawning_places, place_kind(where)))
    {
        spawn(run->budget, &run->deb_state);
    }
    const f64 standard_mass_kg = body_standard_mass_g(q, run->budget, &run->deb_state) * kilograms_per_gram;
    y[l->body_mass] *= standard_mass_kg / run->animal->standard_mass_kg;
    set_standard_mass(run->animal, standard_mass_kg / kilograms_per_gram);
    y[l->deb_time] = 0.0;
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
    const StateLayout *l = &run->layout;
    const Parameters *q = run->parameters;
    const f64 *y = run->integrator.state;
    const f64 core = y[l->temperature_core];
    const MicrohabitatKind kind = run->behaviour ? run->place.microhabitat.kind : microhabitat_kind(q->microhabitat);
    const bool born = life_stage_index(run->budget, &run->deb_state) >= 1;
    run->foraging = forages(q, &run->animal->options, born, kind, core, y[l->body_mass] / run->animal->standard_mass_kg,
                            satiated(run));
    // f = deb_f X / (X + K)
    const Conditions now = conditions_now(run, run->integrator.time);
    run->food_f = functional_response(q, food_density(q, &now, kind));
    run->deb_temperature_C = core;
    run->inputs.carried = carried_by_mother(run->budget, &run->deb_state);
    const DebStep rates = rates_at(run->budget, &run->deb_state, run->foraging, run->food_f, core);
    use_energy_budget_rates(run->settings, run->budget, &rates, &run->inputs);
    set_state(&run->integrator, y); // the derivatives changed
}

// At a knot: the animal of the hour; a new one keeps m / W.
static void change_animal(TransientRun *run, u64 knot)
{
    if (!run->life.changes || !select_animal(&run->life, knot, run->budget, &run->deb_state))
        return;
    const StateLayout *l = &run->layout;
    f64 y[ode_states_most];
    memcpy(y, run->integrator.state, sizeof(y));
    const f64 hydration = y[l->body_mass] / run->animal->standard_mass_kg;
    LifeAnimal *next = &run->life.animals[run->life.current];
    if (run->budget)
    {
        set_standard_mass(&next->animal,
                          body_standard_mass_g(run->life.parameters[run->life.current], run->budget, &run->deb_state));
    }
    // a node the last animal did not have starts at the core temperature
    if (l->shell >= 0 && next->animal.has_shell && !run->animal->has_shell)
        y[l->shell] = y[l->temperature_core];
    if (l->limbs >= 0 && next->animal.has_limbs && !run->animal->has_limbs)
        y[l->limbs] = y[l->temperature_core];
    y[l->body_mass] = hydration * next->animal.standard_mass_kg;
    // with behaviour, the same orientation and body state (by name)
    run->place.posture =
        run->behaviour ? posture_like(&next->animal, &run->place.posture, run->animal) : next->animal.default_posture;
    run->animal = &next->animal;
    run->behaviour = behaviour_of(next);
    run->parameters = run->life.parameters[run->life.current];
    ++run->animal_changes;
    set_state(&run->integrator, y);
    restart_step(&run->integrator);
}

// At every knot, before the choice of place (whose predictions include it): thirst.
static void plan_drinking(TransientRun *run)
{
    if (!run->drinking)
        return;
    const StateLayout *l = &run->layout;
    f64 y[ode_states_most];
    memcpy(y, run->integrator.state, sizeof(y));
    const Drinking how = run->animal->options.drinking;
    run->thirsty = how != Drinking_none &&
                   drinking_thirsty(run->parameters, run->thirsty, y[l->body_mass] / run->animal->standard_mass_kg,
                                    y[l->temperature_core]);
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
    const StateLayout *l = &run->layout;
    const f64 available = conditions_now(run, t).drinking_water_available;
    f64 y[ode_states_most];
    memcpy(y, run->integrator.state, sizeof(y));
    const f64 deficit = maximum(run->animal->standard_mass_kg - y[l->body_mass], 0.0);
    const f64 drunk = available > 0.0 ? available * deficit : 0.0;
    if (!(drunk > 0.0))
        return;
    y[l->body_mass] += drunk;
    run->refill_kg += drunk;
    ++run->refills;
    set_state(&run->integrator, y);
    restart_step(&run->integrator);
}

// or -1
static s64 knot_of(const TransientRun *run, f64 t)
{
    const f64 tolerance = run->targets.time_tolerance;
    const u64 next = first_not_below(run->knots.values, run->knots.count, t - tolerance);
    if (next == run->knots.count || fabs(run->knots.values[next] - t) >= tolerance)
        return -1;
    return (s64)next;
}

// Made in place: the integrator keeps the run's address, so the run never moves.
static void start_transient(TransientRun *started, const LifeCycle *cycle, RunEnvironment environment)
{
    TransientRun *run = started;
    run->memory.arena = run->arena;
    run->food_f = 1.0;
    run->stop_reason = "none";
    run->skin_guess = no_skin_guess;
    run->inputs = default_body_inputs();
    run->deb_state = default_deb_state();
    const Parameters *p = &cycle->stages[0];
    run->settings = p;
    run->environment = environment;
    if (p->deb)
    {
        run->energy_budget = make_energy_budget(p);
        run->budget = &run->energy_budget;
        if (failed())
            return;
        run->deb_state = initial_state(run->budget);
    }
    run->life = make_life_animals(cycle, environment.places, run->budget, &run->deb_state, run->arena);
    if (failed())
        return;
    run->inputs.budget = run->budget;
    LifeAnimal *first_animal = &run->life.animals[run->life.current];
    run->animal = &first_animal->animal;
    run->behaviour = behaviour_of(first_animal);
    run->parameters = run->life.parameters[run->life.current];
    run->knots = run->behaviour ? environment.places->times : environment.table->times;
    run->start = run->knots.values[0];
    const f64 end = run->knots.values[run->knots.count - 1];
    F64List output_times = {};
    if (!(p->output_interval_s >= 0.0) ||
        (p->output_interval_s > 0.0 && (end - run->start) / p->output_interval_s > 1e7))
    {
        fail("output_interval_s must be 0 (the environment times) or a positive interval giving at most 10 million "
             "outputs: %g",
             p->output_interval_s);
        return;
    }
    if (p->output_interval_s > 0.0)
    {
        for (f64 t = run->start; t < end - 1e-9; t += p->output_interval_s)
            append(run->arena, &output_times, t);
        append(run->arena, &output_times, end);
    }
    else
    {
        for (u64 k = 0; k < run->knots.count; ++k)
            append(run->arena, &output_times, run->knots.values[k]);
    }
    run->place = run->behaviour ? run->behaviour->default_place : Place{};
    if (!run->behaviour)
        run->place.posture = run->animal->default_posture;
    run->contact_start = run->start;
    // temperature_initial_C = -999: the first air temperature
    run->drinking = drinks(cycle, false);
    run->nodes = node_columns(cycle);
    run->layout = state_layout(run->budget != 0, drinks(cycle, true), run->nodes.shell, run->nodes.limbs);
    const StateLayout *l = &run->layout;
    f64 state[ode_states_most] = {};
    const Conditions first = conditions_now(run, run->start);
    state[l->temperature_core] =
        p->temperature_initial_C <= -998.0 ? first.temperature_air_C : p->temperature_initial_C;
    state[l->body_mass] = p->hydration_initial * run->animal->standard_mass_kg;
    if (l->shell >= 0)
        state[l->shell] = state[l->temperature_core];
    if (l->limbs >= 0)
        state[l->limbs] = state[l->temperature_core];

    SolverOptions options = default_solver_options();
    options.method = run->animal->options.solver;
    // the states the rates depend on (the others are totals)
    options.coupled_states[options.coupled_state_count++] = (u64)l->temperature_core;
    options.coupled_states[options.coupled_state_count++] = (u64)l->body_mass;
    if (l->shell >= 0)
        options.coupled_states[options.coupled_state_count++] = (u64)l->shell;
    if (l->limbs >= 0)
        options.coupled_states[options.coupled_state_count++] = (u64)l->limbs;
    const NamedValue settings[] = {{"solver_step_max_s", p->solver_step_max_s},
                                   {"solver_tolerance", p->solver_tolerance},
                                   {"solver_tolerance_C", p->solver_tolerance_C},
                                   {"solver_tolerance_water", p->solver_tolerance_water}};
    for (u64 setting_index = 0; setting_index < array_count(settings); ++setting_index)
    {
        const NamedValue *setting = &settings[setting_index];
        if (!(setting->value > 0.0))
        {
            fail("%s must be positive", setting->name);
            return;
        }
    }
    options.maximum_step = p->solver_step_max_s;
    // the absolute tolerance is needed because the totals start at 0
    for (u64 i = 0; i < l->size; ++i)
    {
        options.relative_tolerance[i] = p->solver_tolerance_water;
        options.absolute_tolerance[i] = p->solver_tolerance_water * run->animal->standard_mass_kg;
    }
    if (run->budget)
        options.absolute_tolerance[l->deb_time] = 1.0e-8; // d
    const s64 temperature_nodes[] = {l->temperature_core, l->shell, l->limbs};
    for (u64 node_index = 0; node_index < array_count(temperature_nodes); ++node_index)
    {
        const s64 node = temperature_nodes[node_index];
        if (node < 0)
            continue;
        options.relative_tolerance[node] = p->solver_tolerance;
        options.absolute_tolerance[node] = p->solver_tolerance_C;
    }

    run->deb_time = run->start;
    run->deb_temperature_C = state[l->temperature_core];
    const DebOutput deb_output = {run->budget, &run->deb_state, &run->deb_step, 0.0, false};
    const LifeOutput first_life = life_output(&run->life, run->budget, &run->deb_state);
    flux_column_names(&run->out, run->behaviour != 0, run->budget ? &deb_output : 0, &first_life, run->drinking,
                      &run->nodes);
    run->out.values.capacity = (output_times.count + 1) * run->out.column_count;
    run->out.values.values = push_array(run->out.arena, f64, run->out.values.capacity);
    run->rehydrate = choose("on_lethal_dehydration", p->on_lethal_dehydration, on_lethal_dehydration_names,
                            OnLethalDehydration_count, "") == OnLethalDehydration_rehydrate;
    if (failed())
        return;
    run->targets = integration_targets(output_times.values, output_times.count, &run->knots, run->start, run->arena);
    options.time_tolerance = run->targets.time_tolerance;
    run->integrator =
        make_ode_integrator(transient_rates, lethal_or_full, run, state, l->size, run->start, &options, run->arena);
}

// The first hour (an event at once if the animal starts below lethal hydration). Returns
// whether the run goes on.
static bool begin_transient(TransientRun *run)
{
    if (!advance_to(run, run->start))
        return false;
    if (run->budget)
        plan_energy_budget(run);
    if (run->targets.start_is_output)
        record_output(run, run->start, run->integrator.state);
    plan_drinking(run);
    if (!choose_place(run, 0))
        return false;
    refill(run, run->start);
    if (run->budget)
        plan_energy_budget(run);
    return !failed(); // checked once for the steps above
}

// At target i: the output, and at a knot the hour's steps in order. Returns whether the run
// goes on.
static bool at_target(TransientRun *run, u64 i)
{
    const f64 t = run->targets.times[i];
    const bool hourly = run->behaviour || run->budget || run->life.changes || run->drinking;
    const s64 knot = hourly ? knot_of(run, t) : -1;
    if (run->budget && knot >= 0 && !update_energy_budget(run, t))
        return false;
    if (run->targets.is_output[i])
        record_output(run, t, run->integrator.state);
    if (knot < 0)
        return true;
    change_animal(run, (u64)knot);
    plan_drinking(run);
    if (!choose_place(run, (u64)knot))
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
    memcpy(out->columns, run->out.columns, run->out.column_count * sizeof(const char *));
    out->column_count = run->out.column_count;
    out->values = run->out.values;
    out->stopped_early = run->stopped;
    out->stop_time_s = run->stopped ? run->stop_time : 0.0;
    out->stop_reason = run->stop_reason;
    add_info(out, "mode", "transient");
    add_info(out, "stopped_early", run->stopped ? "true" : "false");
    add_info(out, "stop_time_s", run->stopped ? number_text(run->stop_time).chars : "NA");
    add_info(out, "stop_reason", out->stop_reason);
    add_info(out, "rehydration_events", integer_text(run->events).chars);
    add_info(out, "rehydration_g", number_text(run->rehydration_water_kg * 1000.0).chars);
    add_info(out, "rehydration_times_s", times.chars);
    add_info(out, "steps_accepted", integer_text(integrator->accepted_steps).chars);
    add_info(out, "steps_rejected", integer_text(integrator->rejected_steps).chars);
    add_info(out, "evaluations", integer_text(integrator->evaluations).chars);
    add_info(out, "full_hydration_events", integer_text(run->full_events).chars);
    add_info(out, "steps_rosenbrock", integer_text(integrator->rosenbrock_steps).chars);
    if (run->life.changes)
        add_info(out, "animal_changes", integer_text(run->animal_changes).chars);
    if (run->drinking)
    {
        add_info(out, "drinking_g", number_text(drunk_g(run, integrator->state)).chars);
        add_info(out, "drinking_refills", integer_text(run->refills).chars);
    }
    if (run->budget)
    {
        add_info(out, "deb_E_0", number_text(run->budget->egg_reserve_J).chars);
        add_info(out, "deb_eggs", number_text(run->deb_state.eggs).chars);
        add_info(out, "deb_clutches", number_text(run->deb_state.clutches).chars);
        if (continuous_reproduction(run->budget))
        {
            add_info(out, "deb_reproduction_released_J", number_text(run->deb_state.reproduction_released_J).chars);
        }
    }
    if (run->behaviour)
    {
        add_info(out, "hours_surface", number_text(run->hours_surface).chars);
        add_info(out, "hours_retreat", number_text(run->hours_retreat).chars);
        add_info(out, "hours_water", number_text(run->hours_water).chars);
        add_info(out, "hours_active", number_text(run->hours_active).chars);
        add_info(out, "place_changes", integer_text(run->place_changes).chars);
        add_info(out, "predictions", integer_text(run->memory.predictions).chars);
        if (climate_has_water(run->environment.places->climate))
        {
            add_info(out, "hours_dry_bed", number_text(run->hours_dry_bed).chars);
        }
        if (!(run->environment.places->climate->water_ice_m.count == 0))
            add_info(out, "hours_waiting_ice", number_text(run->hours_waiting_ice).chars);
    }
}

static void run_transient_in(const LifeCycle *cycle, RunEnvironment environment, SimulationResult *out, Arena *arena)
{
    TimeBlock("transient run");
    TransientRun run = {};
    run.arena = arena;
    run.out.arena = out->arena; // the rows outlive the run
    start_transient(&run, cycle, environment);
    if (failed())
        return;
    bool running = begin_transient(&run);
    if (failed())
        return;
    for (u64 i = 0; running && !failed() && i < run.targets.count; ++i)
        running = advance_to(&run, run.targets.times[i]) && at_target(&run, i);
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
