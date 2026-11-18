#include "steady_state.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <math.h>

#include "../animal/animal.h"
#include "../balance/heat_water_balance.h"
#include "../base/arena.h"
#include "../base/numbers.h"
#include "../base/text.h"
#include "../behaviour/behaviour.h"
#include "../deb/energy_budget.h"
#include "../deb/reproduction.h"
#include "../environment/conditions.h"
#include "../environment/microhabitats.h"
#include "../parameters/options.h"
#include "../parameters/parameters.h"
#include "../physics/constants.h"
#include "../physiology/drinking.h"
#include "output.h"

static void run_steady_state(const LifeCycle *cycle, RunEnvironment environment, SimulationResult *result, Arena *arena)
{
    const Parameters *pars = &cycle->stages[0];
    const Habitat *habitat = environment.habitat;
    const EnvironmentTable *table = environment.table;
    EnergyBudget energy_budget = {};
    DebState deb_state = {};
    EnergyBudget *budget = set_up_budget(pars, &cycle->stage_options[0], &energy_budget, &deb_state); // with DEB
    if (failed())
    {
        return;
    }
    LifeAnimals life = make_life_animals(cycle, habitat, budget, &deb_state, arena);
    if (failed())
    {
        return;
    }
    Animal *animal = &life.animals[life.current_animal].animal;
    BodyInputs inputs = default_body_inputs(); // of the run, not the animal
    inputs.budget = budget;
    const BehaviourRules *behaviour = behaviour_of(&life.animals[life.current_animal]);
    BehaviourMemory memory = {}; // of the run, not the animal
    memory.arena = arena;
    ConditionsCache conditions_cache = {};
    const Parameters *animal_pars = current_parameters(&life);
    s64 animal_changes = 0;
    const F64Array *times = habitat ? &habitat->times_s : &table->times_s; // increasing (environment_table)
    DebFlows deb_step = {};
    f64 deb_interval_s = 0.0;
    bool foraging = false; // over the interval that ended at the row
    const DebOutput deb_output = {budget, &deb_state, &deb_step, 0.0, false};
    const LifeOutput first_life = life_output(&life, budget, &deb_state);
    // the hydration is fixed: the animal drinks at a rate when it makes it thirsty
    const bool drinking = drinks_at_all(cycle);
    const DrinkingOutput drank = {NAN};
    const DrinkingOutput *with_drinking = drinking ? &drank : 0;
    const NodeColumns nodes = node_columns(cycle);
    result_column_names(result, behaviour != 0, budget ? &deb_output : 0, &first_life, drinking, &nodes);
    reserve_rows(result, times->count);
    Choice choice = start_choice(behaviour, animal);
    f64 temperature_core_C = pars->temperature_initial_C;
    BehaviourCounts counts = {};
    bool posture_forced = false; // in the row, by a new animal without the body state
    const char *stop_reason = "none";
    f64 stop_time_s = 0.0;
    const f64 contact_at_equilibrium_s = INFINITY;
    u64 time_index = 0;
    for (; time_index < times->count; ++time_index)
    {
        const f64 time_s = times->values[time_index];
        const f64 next = time_index + 1 < times->count
                             ? times->values[time_index + 1]
                             : time_s + (time_index > 0 ? time_s - times->values[time_index - 1] : seconds_per_hour);
        // the last row ends the run, as in transient: its hour is predicted (the decision) but not
        // counted, and the energy budget does not advance past it
        const bool last_row = time_index + 1 == times->count;
        // the row ends the run (the last, or a stop by starvation or ageing, known from the state now)
        const char *death = budget_stop_reason(budget, &deb_state);
        const bool dies = death != 0;
        const bool ends = last_row || dies;
        const f64 hours_counted = ends ? 0.0 : (next - time_s) / seconds_per_hour;
        posture_forced = false;
        if (change_animal_for_hour(&life, time_index, budget, &deb_state, &choice.posture, &posture_forced))
        {
            animal = &life.animals[life.current_animal].animal;
            behaviour = behaviour_of(&life.animals[life.current_animal]);
            animal_pars = current_parameters(&life);
            ++animal_changes;
        }
        // the coming interval at each kind of place, from the state at the row (the last steady state, or
        // without temperature_initial_C the air temperature; kappa(T), romoli at its temperature), as in a
        // transient run
        const Conditions at_row =
            behaviour ? conditions_at(habitat, &conditions_cache, &choice.place, time_s) : table->rows[time_index];
        const f64 last_core_C = row_or_default(temperature_core_C, at_row.temperature_air_C);
        const bool satiated = is_satiated(budget, &deb_state);
        // the hydration is fixed: the table's, or the parameters'
        const f64 hydration = behaviour ? pars->hydration_initial
                                        : row_or_default(table->rows[time_index].hydration, pars->hydration_initial);
        if (drinking)
        {
            set_drinking_inputs(&inputs, animal->options.drinking,
                                is_thirsty(animal_pars, false, hydration, last_core_C), false);
        }
        if (budget)
        {
            inputs.carrying_embryo = carried_by_mother(budget, &deb_state);
        }
        const IntervalPlans plans = plan_interval(animal_pars, &animal->options, pars, budget, &deb_state, &at_row,
                                                  last_core_C, hydration, satiated, &inputs);
        Conditions conditions = {};
        f64 contact = contact_at_equilibrium_s;
        f64 standard_mass_g = budget ? animal->standard_mass_kg / kilograms_per_gram : animal_pars->standard_mass_g;
        if (behaviour)
        {
            temperature_core_C = last_core_C;
            memory.satiated = satiated;
            Choice chosen =
                egg_stays_put(budget, &deb_state)
                    ? behaviour->usual_choice
                    : choose_place(behaviour, &memory, animal, &plans.inputs, habitat, &conditions_cache, time_index,
                                   time_s, next, temperature_core_C, hydration * animal->standard_mass_kg, &choice,
                                   contact_at_equilibrium_s); // as the steady state applies it
            if (!settle_choice(behaviour, animal, habitat->microclimate, time_index, hours_counted, &choice, &chosen,
                               &counts))
            {
                stop_reason = "dry pond";
                stop_time_s = time_s;
                break;
            }
            const bool same = same_choice(&chosen, &choice);
            count_place_change(&counts, same, posture_forced); // from hour 0, as in transient
            if (!same)
            {
                choice = chosen;
            }
            conditions = conditions_at(habitat, &conditions_cache, &choice.place, time_s);
        }
        else
        {
            conditions = table->rows[time_index];
            choice.place.microhabitat.kind = table_place(animal->options.microhabitat.kind, &conditions);
            if (!budget)
            {
                standard_mass_g = take_row_mass(animal, conditions.standard_mass_g, animal_pars->standard_mass_g);
            }
            if (!isnan(conditions.soil_contact_start_s))
            {
                contact = conditions.time_s - conditions.soil_contact_start_s;
            }
        }
        // the interval of the place chosen: its inputs here, its foraging and food in the budget's step
        const MicrohabitatKind kind = choice.place.microhabitat.kind;
        inputs = plans.inputs.of_kind[kind];
        // searched from the previous steady state (none at the start: from the air temperature)
        Fluxes fluxes = fluxes_at_steady_state(animal, &inputs, &conditions, hydration, contact, &choice.posture,
                                               temperature_core_C);
        // the hour's foraging is decided at its own steady state (the plan above, from the last one, is
        // the choice's); when that changes it, the hour's balance with the inputs of the new plan
        const IntervalPlans own = plan_interval(animal_pars, &animal->options, pars, budget, &deb_state, &conditions,
                                                fluxes.temperature_core_C, hydration, satiated, &inputs);
        if (own.foraging[kind] != plans.foraging[kind])
        {
            inputs = own.inputs.of_kind[kind];
            fluxes = fluxes_at_steady_state(animal, &inputs, &conditions, hydration, contact, &choice.posture,
                                            fluxes.temperature_core_C);
        }
        temperature_core_C = fluxes.temperature_core_C;
        const f64 body_mass_kg = hydration * animal->standard_mass_kg;
        const bool active = behaviour ? is_active(behaviour, animal, &choice, temperature_core_C, body_mass_kg)
                                      : within_voluntary_limits(animal_pars, temperature_core_C, hydration);
        const DebOutput deb = {budget, &deb_state, &deb_step, deb_interval_s, foraging ? 1.0 : 0.0};
        const LifeOutput where_in_life = life_output(&life, budget, &deb_state);
        BehaviourOutput where = {};
        if (behaviour)
        {
            count_hour(&counts, &choice, hours_counted, active);
            where = behaviour_output(&choice, habitat->microclimate, animal, active);
        }
        append_result_row(result, time_s, standard_mass_g, &fluxes, &conditions, 0, NAN, NAN, behaviour ? &where : 0,
                          budget ? &deb : 0, &where_in_life, with_drinking, &nodes);
        // starved or dead of ageing at the row just written: the run stops there (as in given)
        if (dies)
        {
            stop_reason = death;
            stop_time_s = time_s;
            break;
        }
        if (budget && !last_row)
        {
            foraging = own.foraging[kind];
            deb_interval_s = next - time_s;
            const bool spawns = can_spawn(animal_pars, &animal->options, temperature_core_C, kind);
            deb_step = advance_budget_step(budget, &deb_state, conditions.day_of_year, temperature_core_C,
                                           deb_interval_s / seconds_per_hour,
                                           fluxes.temperature_correction * deb_interval_s / seconds_per_day, foraging,
                                           fluxes.temperature_correction, own.food_f[kind], spawns);
            set_standard_mass(animal, body_standard_mass_g(animal_pars, budget, &deb_state));
        }
        if (failed()) // once for the whole hour
        {
            break;
        }
    }
    if (failed())
    {
        add_to_error(" (steady state, at t = %.10g s)", times->values[time_index]);
        return;
    }
    result->stopped_early = !same_text(stop_reason, "none");
    result->stop_time_s = stop_time_s;
    result->stop_reason = stop_reason;
    add_info(result, "mode", run_mode_names[RunMode_steady_state]);
    if (behaviour)
    {
        add_behaviour_info(result, &counts, memory.prediction_count, habitat->microclimate);
    }
    add_stop_info(result);
    if (life.cycle_changes)
    {
        add_info(result, "animal_changes", integer_text(animal_changes).chars);
    }
    add_budget_info(result, budget, &deb_state);
}
