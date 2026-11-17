#include "transient.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <math.h>
#include <string.h>

#include "../animal/animal.h"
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
    f64 *times_s;
    u8 *is_output; // per time
    u64 count;
    f64 time_tolerance_s;
    bool start_is_output;
};
// whether a time is within the tolerance of one of the (sorted) times
static bool is_near(const f64 *times, u64 count, f64 time_tolerance_s, f64 time_s)
{
    const u64 next = first_not_below(times, count, time_s - time_tolerance_s);
    return next < count && fabs(times[next] - time_s) < time_tolerance_s;
}

static IntegrationTargets integration_targets(const f64 *output_times, u64 output_count, const Numbers *breakpoints,
                                              f64 start_time_s, Arena *arena)
{
    IntegrationTargets targets = {};
    f64 *outputs = push_array(arena, f64, output_count);
    memcpy(outputs, output_times, output_count * sizeof(f64));
    sort_increasing(outputs, output_count);
    const f64 end_time_s = outputs[output_count - 1];
    const f64 time_tolerance_s = 1.0e-9 * maximum(1.0, fabs(end_time_s));
    targets.time_tolerance_s = time_tolerance_s;
    f64 *times = push_array(arena, f64, output_count + breakpoints->count);
    u64 count = 0;
    for (u64 t_index = 0; t_index < output_count; ++t_index)
    {
        f64 time_s = outputs[t_index];
        if (time_s > start_time_s + time_tolerance_s)
        {
            times[count++] = time_s;
        }
    }
    for (u64 t_index = 0; t_index < breakpoints->count; ++t_index)
    {
        f64 time_s = breakpoints->values[t_index];
        if (time_s > start_time_s + time_tolerance_s && time_s < end_time_s - time_tolerance_s)
        {
            times[count++] = time_s;
        }
    }
    sort_increasing(times, count);
    u64 kept = 0;
    for (u64 i = 0; i < count; ++i)
    {
        if (kept == 0 || !(fabs(times[kept - 1] - times[i]) < time_tolerance_s))
        {
            times[kept++] = times[i];
        }
        else if (is_near(breakpoints->values, breakpoints->count, time_tolerance_s, times[i]))
        {
            times[kept - 1] = times[i]; // an output a hair from an environment time is at it
        }
    }
    targets.times_s = times;
    targets.count = kept;
    targets.is_output = push_array(arena, u8, kept);
    for (u64 t_index = 0; t_index < kept; ++t_index)
    {
        targets.is_output[t_index] = is_near(outputs, output_count, time_tolerance_s, times[t_index]);
    }
    targets.start_is_output = is_near(outputs, output_count, time_tolerance_s, start_time_s);
    return targets;
}

// A transient run of one animal (with its life cycle); the functions below advance it.
struct TransientRun
{
    Arena *arena;                      // the run's: animals, targets, times, behaviour's memory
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
    BodyInputs inputs;        // of the hour: set by plan_drinking() and take_hour_inputs()
    IntervalPlans hour_plans; // of the coming hour at each kind of place (plan_hour_inputs)
    BehaviourMemory memory;
    f64 deb_start_s;              // the start of the budget's interval
    DebFlows deb_since_output;    // the budget's flows since the last output row, for the next
    f64 deb_since_output_s;       // and the time they cover
    f64 deb_foraging_s;           // of deb_since_output_s, the time spent foraging
    f64 deb_temperature_C;        // the body temperature at its start (kappa(T), romoli)
    bool drinking, thirsty;       // any stage drinks; thirsty in the coming hour
    f64 drinking_water_available; // in the coming hour, held to its end (hold_hour)
    s64 refill_count;
    f64 refill_kg;
    bool rehydrates_at_lethal; // at lethal dehydration (else stop)
    s32 rehydration_event_count;
    s64 full_hydration_event_count;
    f64 rehydration_water_kg;
    F64List event_times;
    BehaviourCounts behaviour_counts;
    BehaviourCounts counts_before_hour; // before the hour planned last, which ends at hour_end_s
    bool posture_forced;                // a new animal without the body state: the hour's change of posture
    f64 hour_start_s, hour_end_s;
    bool has_output;
    f64 last_output_s;
    bool stopped;
    f64 stop_time_s;
    const char *stop_reason; // a text of the code
    NodeColumns node_columns;
    SimulationResult result;
    u64 table_time_hint; // where the last time fell in the table (find_time_interval)
    // the conditions and their terms at the time of the last evaluation, for the next at the same
    // time (the last stages of a step, the columns of a Jacobian); forgotten at every advance
    f64 terms_time_s;
    Conditions terms_conditions;
    ConditionsTerms terms;
};

static Conditions conditions_now(TransientRun *run, f64 time_s)
{
    if (run->behaviour_rules)
    {
        return conditions_at(run->environment.habitat, &run->conditions_cache, &run->choice.place, time_s);
    }
    // a table's water is the surface's: the place of the stage takes its share
    Conditions conditions = conditions_at(run->environment.table, time_s, &run->table_time_hint);
    conditions.drinking_water_available =
        drinking_water_in(run->choice.place.microhabitat.kind, conditions.drinking_water_available);
    return conditions;
}
// Without behaviour, the contact starts when the table says (its column soil_contact_start_s, held
// between rows), else at the start of the run; with behaviour, at each move onto another soil
// (choose_for_hour). A new contact starts the steps again, small: soil uptake falls as 1/sqrt(t).
static void follow_table_contact(TransientRun *run, f64 time_s)
{
    if (run->behaviour_rules)
    {
        return;
    }
    const f64 start_s = row_or_default(conditions_now(run, time_s).soil_contact_start_s, run->start_time_s);
    if (start_s != run->contact_start_s)
    {
        run->contact_start_s = start_s;
        derivatives_changed(&run->integrator);
        restart_step(&run->integrator);
    }
}

// data: the TransientRun
static void transient_rates(void *data, f64 time_s, const f64 *y, f64 *dydt)
{
    TimeBlock("derivatives");
    TransientRun *run = (TransientRun *)data;
    if (!(time_s == run->terms_time_s))
    {
        run->terms_conditions = conditions_now(run, time_s);
        run->terms_conditions.drinking_water_available = run->drinking_water_available;
        run->terms = conditions_terms(run->animal, &run->terms_conditions, &run->choice.posture);
        run->terms_time_s = time_s;
    }
    const Conditions *conditions = &run->terms_conditions;
    body_derivatives(run->animal, &run->inputs, &run->layout, conditions, &run->terms, time_s - run->contact_start_s, y,
                     &run->choice.posture, dydt, &run->skin_guess);
}
// Events: lethal dehydration (m / W - hydration_lethal crosses zero) and full hydration
// (1 - m / W crosses zero, where urination switches on, or uptake off: the step that carries
// the body past m = W is cut there, and a full body, set to m = W, stays there with m_st = 0).
static f64 hydration_event_margin(void *data, const f64 *y)
{
    const TransientRun *run = (const TransientRun *)data;
    const f64 hydration = y[run->layout.body_mass] / run->animal->standard_mass_kg;
    return minimum(hydration - run->parameters->hydration_lethal, 1.0 - hydration);
}

// (g) at a rate and in refills
static f64 drunk_g(const TransientRun *run, const f64 *y)
{
    return 1000.0 * ((run->layout.drinking >= 0 ? y[run->layout.drinking] : 0.0) + run->refill_kg);
}

static void record_output(TransientRun *run, f64 time_s, const f64 *y)
{
    TimeBlock("output row");
    run->has_output = true;
    run->last_output_s = time_s;
    const StateLayout *layout = &run->layout;
    // the row is of the hour that starts at it (or, within an hour, of that hour): its water held
    Conditions conditions = conditions_now(run, time_s);
    conditions.drinking_water_available = run->drinking_water_available;
    const ConditionsTerms terms = conditions_terms(run->animal, &conditions, &run->choice.posture);
    const NodeTemperatures nodes = node_temperatures_in_state(run->animal, layout, y);
    const Fluxes fluxes_now =
        fluxes(run->animal, &run->inputs, &conditions, &terms, time_s - run->contact_start_s,
               y[layout->temperature_core], y[layout->body_mass], &run->choice.posture, true, &no_skin_guess, &nodes);
    const f64 standard_mass_g = run->animal->standard_mass_kg / kilograms_per_gram;
    // the budget's columns: its state now and its flows since the last row (output times are
    // environment times, where it advances), moved by hour_rows to the row where they start
    const DebFlows deb_flows = run->deb_since_output;
    const f64 foraging = run->deb_since_output_s > 0.0 ? run->deb_foraging_s / run->deb_since_output_s : 0.0;
    const DebOutput deb = {run->budget, &run->deb_state, &deb_flows, run->deb_since_output_s, foraging};
    const DebOutput *with_deb = run->budget ? &deb : 0;
    run->deb_since_output = {};
    run->deb_since_output_s = 0.0;
    run->deb_foraging_s = 0.0;
    const LifeOutput where_in_life = life_output(&run->life, run->budget, &run->deb_state);
    const DrinkingOutput drank = {drunk_g(run, y)};
    const DrinkingOutput *with_drinking = run->drinking ? &drank : 0;
    BehaviourOutput where = {};
    if (run->behaviour_rules)
    {
        const bool active = is_active(run->behaviour_rules, run->animal, &run->choice, y[layout->temperature_core],
                                      y[layout->body_mass]);
        where = behaviour_output(&run->choice, run->environment.habitat->microclimate, run->animal, active);
    }
    append_result_row(&run->result, time_s, standard_mass_g, &fluxes_now, &conditions, y, run->rehydration_event_count,
                      run->rehydration_water_kg * 1000.0, run->behaviour_rules ? &where : 0, with_deb, &where_in_life,
                      with_drinking, &run->node_columns);
}

static void advance_energy_budget_to(TransientRun *run, f64 time_s);

// The absolute tolerance of the water states (the body's water and the totals, which start at 0):
// solver_tolerance_water of the standard mass, so it follows the mass as the budget or the life
// cycle changes it. The temperature nodes and the budget's clock keep theirs.
static void set_water_tolerances(SolverOptions *options, const StateLayout *layout, const Parameters *pars,
                                 f64 standard_mass_kg)
{
    for (u64 i = 0; i < layout->size; ++i)
    {
        const s64 state = (s64)i;
        if (state == layout->temperature_core || state == layout->shell || state == layout->limbs ||
            state == layout->deb_time)
        {
            continue;
        }
        options->absolute_tolerance[i] = pars->solver_tolerance_water * standard_mass_kg;
    }
}

static void stop_run(TransientRun *run, f64 time_s, const char *reason)
{
    // within an hour (lethal dehydration): the budget over the part of the hour that passed
    if (run->budget && time_s > run->deb_start_s)
    {
        advance_energy_budget_to(run, time_s);
    }
    if (!(run->has_output && run->last_output_s == time_s)) // not twice at an output time
    {
        record_output(run, time_s, run->integrator.state);
    }
    if (run->behaviour_rules && time_s < run->hour_end_s)
    {
        count_hours_until(&run->behaviour_counts, &run->counts_before_hour,
                          (time_s - run->hour_start_s) / (run->hour_end_s - run->hour_start_s));
    }
    run->stopped = true;
    run->stop_time_s = time_s;
    run->stop_reason = reason;
}

// Full hydration: m = W. Lethal dehydration: rehydrate, or stop with a last output.
// Returns whether the run goes on.
static bool continue_after_event(TransientRun *run)
{
    const f64 time_s = run->integrator.time;
    const f64 standard_mass_kg = run->animal->standard_mass_kg;
    f64 y[max_ode_states];
    memcpy(y, run->integrator.state, sizeof(y));
    if (y[run->layout.body_mass] > standard_mass_kg)
    {
        // a step past full: the water above it voided (or, without urination, not taken up)
        y[run->parameters->urination ? run->layout.urination : run->layout.uptake] +=
            (run->parameters->urination ? 1.0 : -1.0) * (y[run->layout.body_mass] - standard_mass_kg);
        y[run->layout.body_mass] = standard_mass_kg;
        ++run->full_hydration_event_count;
        set_state(&run->integrator, y);
        return true;
    }
    if (!run->rehydrates_at_lethal)
    {
        stop_run(run, time_s, "lethal dehydration");
        return false;
    }
    ++run->rehydration_event_count;
    append(run->arena, &run->event_times, time_s);
    run->rehydration_water_kg += standard_mass_kg - y[run->layout.body_mass];
    y[run->layout.body_mass] = standard_mass_kg;
    set_state(&run->integrator, y);
    return true;
}

// Through the events on the way. Returns whether the run goes on.
static bool advance_to(TransientRun *run, f64 time_s)
{
    run->terms_time_s = NAN; // the place, posture or animal may have changed since
    while (advance_to(&run->integrator, time_s) == IntegrationOutcome_event)
    {
        if (!continue_after_event(run))
        {
            return false;
        }
    }
    return !failed(); // e.g. a step below the minimum
}

// At every environment time: the place of the coming hour. In a dry pond the animal stops or waits on
// the dry bed (on_dry_pond). Returns whether the run goes on.
static bool choose_for_hour(TransientRun *run, u64 hour_index)
{
    if (!run->behaviour_rules)
    {
        return true;
    }
    const StateLayout *layout = &run->layout;
    const BehaviourRules *rules = run->behaviour_rules;
    const Microclimate *climate = run->environment.habitat->microclimate;
    run->memory.satiated = is_satiated(run->budget, &run->deb_state);
    const f64 *y = run->integrator.state;
    const f64 time_s = run->environment_times.values[hour_index],
              hours = (run->environment_times.values[hour_index + 1] - time_s) / 3600.0;
    run->counts_before_hour = run->behaviour_counts;
    run->hour_start_s = time_s;
    run->hour_end_s = run->environment_times.values[hour_index + 1];
    Choice next = egg_stays_put(run->budget, &run->deb_state)
                      ? rules->default_choice
                      : make_choice(rules, &run->memory, run->animal, &run->hour_plans.inputs, run->environment.habitat,
                                    &run->conditions_cache, hour_index, time_s,
                                    run->environment_times.values[hour_index + 1], y[layout->temperature_core],
                                    y[layout->body_mass], &run->choice, time_s - run->contact_start_s);
    if (!settle_choice(rules, run->animal, climate, hour_index, hours, &run->choice, &next, &run->behaviour_counts))
    {
        stop_run(run, time_s, "dry pond");
        return false;
    }
    run->behaviour_counts.hours_by_kind[next.place.microhabitat.kind] += hours;
    if (is_active(rules, run->animal, &next, y[layout->temperature_core], y[layout->body_mass]))
    {
        run->behaviour_counts.hours_active += hours;
    }
    const bool forced = run->posture_forced; // a change of the hour even if the choice stays
    run->posture_forced = false;
    if (same_choice(&next, &run->choice))
    {
        run->behaviour_counts.place_changes += forced ? 1 : 0;
        return true;
    }
    if (!same_soil(&next.place, &run->choice.place))
    {
        run->contact_start_s = time_s;
    }
    run->choice = next;
    ++run->behaviour_counts.place_changes;
    derivatives_changed(&run->integrator); // with the place,
    restart_step(&run->integrator);        // and so may the time scale
    return true;
}

static void add_deb_flows(DebFlows *sum, const DebFlows *add)
{
    sum->assimilation_J += add->assimilation_J;
    sum->food_eaten_J += add->food_eaten_J;
    sum->mobilisation_J += add->mobilisation_J;
    sum->somatic_maintenance_J += add->somatic_maintenance_J;
    sum->maturity_maintenance_J += add->maturity_maintenance_J;
    sum->growth_J += add->growth_J;
    sum->allocation_J += add->allocation_J;
    sum->recycling_J += add->recycling_J;
    sum->reserve_change_J += add->reserve_change_J;
    sum->structure_change_cm3 += add->structure_change_cm3;
    MassFluxes *m = &sum->mass;
    const MassFluxes *a = &add->mass;
    m->food_mol += a->food_mol;
    m->structure_mol += a->structure_mol;
    m->reserve_mol += a->reserve_mol;
    m->faeces_mol += a->faeces_mol;
    m->carbon_dioxide_mol += a->carbon_dioxide_mol;
    m->water_mol += a->water_mol;
    m->oxygen_mol += a->oxygen_mol;
    m->nitrogen_waste_mol += a->nitrogen_waste_mol;
    m->heat_J += a->heat_J;
}

// The budget advanced from its last time to time_s by the integrated c_T, W the new wet mass.
static void advance_energy_budget_to(TransientRun *run, f64 time_s)
{
    const StateLayout *layout = &run->layout;
    const Parameters *animal_pars = run->parameters;
    f64 y[max_ode_states];
    memcpy(y, run->integrator.state, sizeof(y));
    // the plan of the hour at the place chosen (take_hour_inputs): its foraging and food
    const MicrohabitatKind kind = run->choice.place.microhabitat.kind;
    const bool foraging = run->hour_plans.foraging[kind];
    const f64 interval_s = time_s - run->deb_start_s;
    // spawning within the voluntary temperatures, at the interval's body temperature as for the
    // season and kappa(T) (and as the steady state and mode given take theirs)
    const bool can_spawn = within_voluntary_temperatures(animal_pars, run->deb_temperature_C) &&
                           has_option(&run->animal->options.spawning_places, kind);
    const DebFlows step =
        advance_budget_step(run->budget, &run->deb_state, conditions_now(run, run->deb_start_s).day_of_year,
                            run->deb_temperature_C, interval_s / 3600.0, y[layout->deb_time], foraging,
                            y[layout->deb_time] / maximum(interval_s / seconds_per_day, 1.0e-30),
                            run->hour_plans.food_f[kind], run->deb_temperature_C, can_spawn);
    add_deb_flows(&run->deb_since_output, &step);
    run->deb_since_output_s += interval_s;
    run->deb_foraging_s += foraging ? interval_s : 0.0;
    run->deb_start_s = time_s;
    // m / W kept, as a new animal keeps it (change_animal): a full body stays at exactly 1
    const f64 hydration = y[layout->body_mass] / run->animal->standard_mass_kg;
    set_standard_mass(run->animal, body_standard_mass_g(animal_pars, run->budget, &run->deb_state));
    y[layout->body_mass] = hydration * run->animal->standard_mass_kg;
    y[layout->deb_time] = 0.0;
    set_state(&run->integrator, y);
    set_water_tolerances(&run->integrator.options, layout, animal_pars, run->animal->standard_mass_kg);
}

// At every environment time: the budget advances by the integrated c_T of the hour, a ready clutch may
// be laid, and W becomes the new wet mass (m / W kept). Stops on starvation (scaled reserve
// below 0.1) or ageing (survival below 0.5, deb_ageing_death = median). Returns whether the
// run goes on.
static bool update_energy_budget(TransientRun *run, f64 time_s)
{
    advance_energy_budget_to(run, time_s);
    const char *reason = budget_stop_reason(run->budget, &run->deb_state);
    if (reason)
    {
        stop_run(run, time_s, reason);
        return false;
    }
    return true;
}

// Before the choice of place: for the coming hour at each kind of place, foraging, the food and the
// budget's rates at T_ref, from the state at its start; the predictions of the choice take them.
static void plan_hour_inputs(TransientRun *run)
{
    const f64 *y = run->integrator.state;
    const f64 core = y[run->layout.temperature_core];
    if (run->budget)
    {
        run->deb_temperature_C = core;
        run->inputs.carrying_embryo = carried_by_mother(run->budget, &run->deb_state);
    }
    const Conditions now = conditions_now(run, run->integrator.time); // the food of each kind, hourly
    run->hour_plans =
        plan_interval(run->parameters, &run->animal->options, run->shared_settings, run->budget, &run->deb_state, &now,
                      core, y[run->layout.body_mass] / run->animal->standard_mass_kg,
                      is_satiated(run->budget, &run->deb_state), &run->inputs);
}

// After the choice: those of the place chosen, the hour's.
static void take_hour_inputs(TransientRun *run)
{
    if (!run->budget)
    {
        return;
    }
    const MicrohabitatKind kind = run->choice.place.microhabitat.kind;
    run->inputs = run->hour_plans.inputs.of_kind[kind];
    derivatives_changed(&run->integrator);
}

// At an environment time: the animal of the hour; a new one keeps m / W.
static void change_animal(TransientRun *run, u64 hour_index)
{
    if (!run->life.cycle_changes || !select_animal(&run->life, hour_index, run->budget, &run->deb_state))
    {
        return;
    }
    const StateLayout *layout = &run->layout;
    f64 y[max_ode_states];
    memcpy(y, run->integrator.state, sizeof(y));
    const f64 hydration = y[layout->body_mass] / run->animal->standard_mass_kg;
    LifeAnimal *next = &run->life.animals[run->life.current_animal];
    if (run->budget)
    {
        set_standard_mass(&next->animal,
                          body_standard_mass_g(current_parameters(&run->life), run->budget, &run->deb_state));
    }
    // a node the last animal did not have starts at the core temperature
    if (layout->shell >= 0 && next->animal.has_shell && !run->animal->has_shell)
    {
        y[layout->shell] = y[layout->temperature_core];
    }
    if (layout->limbs >= 0 && next->animal.has_limbs && !run->animal->has_limbs)
    {
        y[layout->limbs] = y[layout->temperature_core];
    }
    y[layout->body_mass] = hydration * next->animal.standard_mass_kg;
    run->choice.posture = posture_after(&next->animal, run->animal, &run->choice.posture, run->behaviour_rules != 0,
                                        &run->posture_forced);
    run->animal = &next->animal;
    run->behaviour_rules = behaviour_of(next);
    run->parameters = current_parameters(&run->life);
    ++run->animal_change_count;
    set_state(&run->integrator, y);
    set_water_tolerances(&run->integrator.options, layout, run->parameters, run->animal->standard_mass_kg);
    restart_step(&run->integrator);
}

// At every environment time, before the choice of place (whose predictions include it): thirst.
static void plan_drinking(TransientRun *run)
{
    if (!run->drinking)
    {
        return;
    }
    const StateLayout *layout = &run->layout;
    const f64 *y = run->integrator.state;
    const Drinking how = run->animal->options.drinking;
    run->thirsty = how != Drinking_none &&
                   is_thirsty(run->parameters, run->thirsty, y[layout->body_mass] / run->animal->standard_mass_kg,
                              y[layout->temperature_core]);
    const bool at_rate = run->thirsty && how == Drinking_rate;
    run->inputs.refilling = run->thirsty && how == Drinking_refill; // for the predictions of the choice
    if (at_rate == run->inputs.drinking)
    {
        return;
    }
    run->inputs.drinking = at_rate;
    derivatives_changed(&run->integrator);
}

// After the choice of place: m -> m + a (W - m), a the water available.
static void refill(TransientRun *run)
{
    if (!run->thirsty || run->animal->options.drinking != Drinking_refill) // thirsty only when it drinks
    {
        return;
    }
    const StateLayout *layout = &run->layout;
    const f64 available = run->drinking_water_available;
    f64 y[max_ode_states];
    memcpy(y, run->integrator.state, sizeof(y));
    const f64 deficit = maximum(run->animal->standard_mass_kg - y[layout->body_mass], 0.0);
    const f64 drunk = available * deficit;
    if (!(drunk > 0.0))
    {
        return;
    }
    y[layout->body_mass] += drunk;
    run->refill_kg += drunk;
    ++run->refill_count;
    set_state(&run->integrator, y);
    restart_step(&run->integrator);
}

// or -1
static s64 hour_index_at(const TransientRun *run, f64 time_s)
{
    const f64 tolerance = run->targets.time_tolerance_s;
    const u64 next = first_not_below(run->environment_times.values, run->environment_times.count, time_s - tolerance);
    if (next == run->environment_times.count || fabs(run->environment_times.values[next] - time_s) >= tolerance)
    {
        return -1;
    }
    return (s64)next;
}

// Made in place: the integrator keeps the run's address, so the run never moves.
static void set_up_transient_run(TransientRun *run, const LifeCycle *cycle, RunEnvironment environment)
{
    run->memory.arena = run->arena;
    run->stop_reason = "none";
    run->skin_guess = no_skin_guess;
    run->terms_time_s = NAN; // none kept yet
    run->inputs = default_body_inputs();
    const Parameters *pars = &cycle->stages[0];
    run->shared_settings = pars;
    run->environment = environment;
    run->budget = set_up_budget(pars, &cycle->stage_options[0], &run->energy_budget, &run->deb_state);
    if (failed())
    {
        return;
    }
    run->life = make_life_animals(cycle, environment.habitat, run->budget, &run->deb_state, run->arena);
    if (failed())
    {
        return;
    }
    run->inputs.budget = run->budget;
    LifeAnimal *first_animal = &run->life.animals[run->life.current_animal];
    run->animal = &first_animal->animal;
    run->behaviour_rules = behaviour_of(first_animal);
    run->parameters = current_parameters(&run->life);
    run->environment_times = run->behaviour_rules ? environment.habitat->times_s : environment.table->times_s;
    run->start_time_s = run->environment_times.values[0];
    const f64 end = run->environment_times.values[run->environment_times.count - 1];
    F64List output_times = {};
    if (pars->output_interval_s > 0.0)
    {
        if ((end - run->start_time_s) / pars->output_interval_s > 1e7)
        {
            fail("output_interval_s must give at most 10 million outputs: %g", pars->output_interval_s);
            return;
        }
        for (f64 k = 0.0, time_s = run->start_time_s; time_s < end - 1e-9;
             time_s = run->start_time_s + ++k * pars->output_interval_s)
        {
            append(run->arena, &output_times, time_s);
        }
        append(run->arena, &output_times, end);
        // the budget advances at the environment's times, and its columns are of those times
        for (u64 k = 0, e = 0; run->budget && k < output_times.count; ++k)
        {
            while (e < run->environment_times.count && run->environment_times.values[e] < output_times.values[k] - 1e-6)
            {
                ++e;
            }
            if (e == run->environment_times.count || run->environment_times.values[e] > output_times.values[k] + 1e-6)
            {
                fail("with deb, output_interval_s must give outputs at the environment's times (a multiple of its "
                     "time step): %g s gives one at %g s",
                     pars->output_interval_s, output_times.values[k]);
                return;
            }
        }
    }
    else
    {
        for (u64 k = 0; k < run->environment_times.count; ++k)
        {
            append(run->arena, &output_times, run->environment_times.values[k]);
        }
    }
    // without behaviour, the posture of the parameters (the place's kind: settle_table_place, every hour)
    run->choice = run->behaviour_rules ? run->behaviour_rules->default_choice : Choice{};
    if (!run->behaviour_rules)
    {
        run->choice.posture = run->animal->default_posture;
    }
    run->contact_start_s = run->start_time_s;
    run->drinking = drinks_at_all(cycle);
    run->node_columns = node_columns(cycle);
    run->layout =
        state_layout(run->budget != 0, drinks_at_rate(cycle), run->node_columns.shell, run->node_columns.limbs);
    const StateLayout *layout = &run->layout;
    f64 state[max_ode_states] = {};
    const Conditions first = conditions_now(run, run->start_time_s);
    // temperature_initial_C not given: the first air temperature
    state[layout->temperature_core] =
        isnan(pars->temperature_initial_C) ? first.temperature_air_C : pars->temperature_initial_C;
    state[layout->body_mass] = pars->hydration_initial * run->animal->standard_mass_kg;
    if (layout->shell >= 0)
    {
        state[layout->shell] = state[layout->temperature_core];
    }
    if (layout->limbs >= 0)
    {
        state[layout->limbs] = state[layout->temperature_core];
    }

    SolverOptions options = default_solver_options();
    options.method = run->animal->options.solver;
    // the states the rates depend on (the others are totals)
    options.coupled_states[options.coupled_state_count++] = (u64)layout->temperature_core;
    options.coupled_states[options.coupled_state_count++] = (u64)layout->body_mass;
    if (layout->shell >= 0)
    {
        options.coupled_states[options.coupled_state_count++] = (u64)layout->shell;
    }
    if (layout->limbs >= 0)
    {
        options.coupled_states[options.coupled_state_count++] = (u64)layout->limbs;
    }
    options.max_step = pars->solver_step_max_s;
    for (u64 i = 0; i < layout->size; ++i)
    {
        options.relative_tolerance[i] = pars->solver_tolerance_water;
    }
    set_water_tolerances(&options, layout, pars, run->animal->standard_mass_kg);
    if (run->budget)
    {
        // the budget's clock, the integral of c_T(T_core) over the hour (reset at every hour): not under
        // error control of its own, T_core is (a tolerance on it, tiny at each hour's start, rejected steps)
        options.absolute_tolerance[layout->deb_time] = INFINITY;
        options.relative_tolerance[layout->deb_time] = 0.0;
    }
    const s64 temperature_nodes[] = {layout->temperature_core, layout->shell, layout->limbs};
    for (u64 node_index = 0; node_index < array_count(temperature_nodes); ++node_index)
    {
        const s64 node = temperature_nodes[node_index];
        if (node < 0)
        {
            continue;
        }
        options.relative_tolerance[node] = pars->solver_tolerance;
        options.absolute_tolerance[node] = pars->solver_tolerance_C;
    }

    run->deb_start_s = run->start_time_s;
    run->deb_temperature_C = state[layout->temperature_core];
    const DebOutput deb_output = {run->budget, &run->deb_state, &run->deb_since_output, 0.0, false};
    const LifeOutput first_life = life_output(&run->life, run->budget, &run->deb_state);
    result_column_names(&run->result, run->behaviour_rules != 0, run->budget ? &deb_output : 0, &first_life,
                        run->drinking, &run->node_columns);
    reserve_rows(&run->result, output_times.count + 1);
    run->rehydrates_at_lethal = cycle->stage_options[0].on_lethal_dehydration == OnLethalDehydration_rehydrate;
    if (failed())
    {
        return;
    }
    run->targets = integration_targets(output_times.values, output_times.count, &run->environment_times,
                                       run->start_time_s, run->arena);
    options.time_tolerance_s = run->targets.time_tolerance_s;
    run->integrator = make_ode_integrator(transient_rates, hydration_event_margin, run, state, layout->size,
                                          run->start_time_s, &options);
}

// Without behaviour, the place of the hour from the table's row: that of the stage, a dry pond's
// bed at the surface (microhabitats.h table_place_kind)
static void settle_table_place(TransientRun *run, f64 time_s)
{
    if (run->behaviour_rules)
    {
        return;
    }
    const Conditions row = conditions_at(run->environment.table, time_s, &run->table_time_hint);
    run->choice.place.microhabitat.kind = table_place_kind(microhabitat_kind(run->parameters->microhabitat), &row);
}

// After the choice of place: the water to drink in the hour, held to its end (the solver's last
// stages fall on the next row, whose held values are the next hour's), and the conditions at its
// end, found here, where an error stops the run, and not first in a trial step, which would take
// it for a step too long
static void hold_hour(TransientRun *run, u64 hour_index)
{
    const f64 available = conditions_now(run, run->environment_times.values[hour_index]).drinking_water_available;
    if (!(available == run->drinking_water_available || (isnan(available) && isnan(run->drinking_water_available))))
    {
        derivatives_changed(&run->integrator); // the last rate of the hour before had its water
    }
    run->drinking_water_available = available;
    conditions_now(run, run->environment_times.values[hour_index + 1]);
}

// At every environment time but the last (no hour follows it): the hour's animal, thirst, place,
// water and refill, and the plan of the energy budget. Returns whether the run goes on.
static bool start_hour(TransientRun *run, u64 hour_index)
{
    if (hour_index + 1 >= run->environment_times.count)
    {
        return true;
    }
    change_animal(run, hour_index);
    settle_table_place(run, run->environment_times.values[hour_index]);
    plan_drinking(run);
    plan_hour_inputs(run);
    if (!choose_for_hour(run, hour_index))
    {
        return false;
    }
    hold_hour(run, hour_index);
    refill(run);
    take_hour_inputs(run); // those its choice was predicted with
    return !failed();      // once for the whole hour
}

// The first hour (an event at once if the animal starts below lethal hydration). Returns
// whether the run goes on.
static bool run_first_hour(TransientRun *run)
{
    follow_table_contact(run, run->start_time_s);
    if (!advance_to(run, run->start_time_s))
    {
        return false;
    }
    settle_table_place(run, run->start_time_s);
    if (!start_hour(run, 0))
    {
        return false;
    }
    if (run->targets.start_is_output) // the row of the first hour, once it has started
    {
        record_output(run, run->start_time_s, run->integrator.state);
    }
    return true;
}

// At a target (target_index): at an environment time the hour's steps in order, then the output. Returns whether the
// run goes on.
static bool handle_target(TransientRun *run, u64 target_index)
{
    const f64 time_s = run->targets.times_s[target_index];
    follow_table_contact(run, time_s);
    const s64 hour_index = hour_index_at(run, time_s);
    if (run->budget && hour_index >= 0 && !update_energy_budget(run, time_s))
    {
        return false;
    }
    // the hour that starts here first: the row is of that hour (its place, its inputs)
    if (hour_index >= 0 && !start_hour(run, (u64)hour_index))
    {
        return false;
    }
    if (run->targets.is_output[target_index])
    {
        record_output(run, time_s, run->integrator.state);
    }
    return true;
}

static void finish_transient(TransientRun *run, SimulationResult *result)
{
    const OdeIntegrator *integrator = &run->integrator;
    TextBuilder times = make_text_builder(result->arena);
    for (u64 i = 0; i < run->event_times.count; ++i)
    {
        append_format(&times, "%s%.10g", i ? ";" : "", run->event_times.values[i]);
    }
    *result = run->result; // the columns, their kinds and texts, and the rows (in the arena of out)
    result->stopped_early = run->stopped;
    result->stop_time_s = run->stopped ? run->stop_time_s : 0.0;
    result->stop_reason = run->stop_reason;
    add_info(result, "mode", run_mode_names[RunMode_transient]);
    add_stop_info(result);
    add_info(result, "rehydration_events", integer_text(run->rehydration_event_count).chars);
    add_info(result, "rehydration_g", number_text(run->rehydration_water_kg * 1000.0).chars);
    add_info(result, "rehydration_times_s", times.chars);
    add_info(result, "steps_accepted", integer_text(integrator->accepted_steps).chars);
    add_info(result, "steps_rejected", integer_text(integrator->rejected_steps).chars);
    add_info(result, "evaluations", integer_text(integrator->evaluations).chars);
    add_info(result, "full_hydration_events", integer_text(run->full_hydration_event_count).chars);
    add_info(result, "steps_rosenbrock", integer_text(integrator->rosenbrock_steps).chars);
    if (run->life.cycle_changes)
    {
        add_info(result, "animal_changes", integer_text(run->animal_change_count).chars);
    }
    if (run->drinking)
    {
        add_info(result, "drinking_g", number_text(drunk_g(run, integrator->state)).chars);
        add_info(result, "drinking_refills", integer_text(run->refill_count).chars);
    }
    add_budget_info(result, run->budget, &run->deb_state);
    if (run->behaviour_rules)
    {
        add_behaviour_info(result, &run->behaviour_counts, run->memory.prediction_count,
                           run->environment.habitat->microclimate);
    }
}

static void run_transient_in(const LifeCycle *cycle, RunEnvironment environment, SimulationResult *result, Arena *arena)
{
    TimeBlock("transient run");
    TransientRun run = {};
    run.arena = arena;
    run.result.arena = result->arena; // the rows outlive the run
    set_up_transient_run(&run, cycle, environment);
    if (failed())
    {
        return;
    }
    bool running = run_first_hour(&run);
    if (failed())
    {
        return;
    }
    for (u64 i = 0; running && i < run.targets.count; ++i) // running is false after an error
    {
        running = advance_to(&run, run.targets.times_s[i]) && handle_target(&run, i);
    }
    if (failed())
    {
        add_to_error(" (transient run, at t = %.10g s)", run.integrator.time);
        return;
    }
    finish_transient(&run, result);
}
static void run_transient(const LifeCycle *cycle, RunEnvironment environment, SimulationResult *result)
{
    Arena arena = {};
    run_transient_in(cycle, environment, result, &arena);
    free_arena(&arena);
}
