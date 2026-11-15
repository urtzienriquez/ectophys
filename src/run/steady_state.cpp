#include "steady_state.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <math.h>

#include "../animal/animal.h"
#include "../animal/geometry.h"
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

static void run_steady_state_in(const LifeCycle *cycle, RunEnvironment environment, SimulationResult *result,
                                Arena *arena)
{
    const Parameters *pars = &cycle->stages[0];
    const Habitat *habitat = environment.habitat;
    const EnvironmentTable *table = environment.table;
    EnergyBudget energy_budget = {};
    EnergyBudget *budget = 0; // &energy_budget with the DEB model
    DebState deb_state = default_deb_state();
    if (pars->deb)
    {
        energy_budget = make_energy_budget(pars);
        budget = &energy_budget;
        if (failed())
            return;
        deb_state = initial_deb_state(budget);
    }
    LifeAnimals life = make_life_animals(cycle, habitat, budget, &deb_state, arena);
    if (failed())
        return;
    Animal *animal = &life.animals[life.current_animal].animal;
    BodyInputs inputs = default_body_inputs(); // of the run, not the animal
    inputs.budget = budget;
    const BehaviourRules *behaviour = behaviour_of(&life.animals[life.current_animal]);
    BehaviourMemory memory = {}; // of the run, not the animal
    memory.arena = arena;
    ConditionsCache conditions_cache = {};
    const Parameters *animal_pars = current_parameters(&life);
    s64 animal_changes = 0;
    const Numbers *times = habitat ? &habitat->times : &table->times;
    if (budget)
    {
        for (u64 time_index = 1; time_index < times->count; ++time_index)
        {
            if (!(times->values[time_index] > times->values[time_index - 1]))
            {
                fail("with the DEB model the rows are a time series: time_s must increase");
                return;
            }
        }
    }
    DebFlows deb_step = {};
    f64 deb_seconds = 0.0;
    bool foraging = false; // over the interval that ended at the row
    f64 food_f = budget ? budget->constant_food_f : 1.0;
    const DebOutput deb_output = {budget, &deb_state, &deb_step, 0.0, false};
    const LifeOutput first_life = life_output(&life, budget, &deb_state);
    // the hydration is fixed: the animal drinks at a rate when it makes it thirsty
    const bool drinking = drinks(cycle, false);
    const DrinkingOutput drank = {NAN};
    const DrinkingOutput *with_drinking = drinking ? &drank : 0;
    const NodeColumns nodes = node_columns(cycle);
    result_column_names(result, behaviour != 0, budget ? &deb_output : 0, &first_life, drinking, &nodes);
    // without behaviour, the posture and the place of the parameters: of the place, only its kind
    // (its conditions are the environment table's)
    Choice choice = behaviour ? behaviour->default_choice : Choice{};
    if (!behaviour)
    {
        choice.posture = animal->default_posture;
        choice.place.microhabitat.kind = microhabitat_kind(animal_pars->microhabitat);
    }
    f64 temperature_core_C = pars->temperature_initial_C;
    f64 contact_start = times->values[0];
    f64 hours_by_kind[MicrohabitatKind_count] = {}; // in each kind of place
    f64 hours_active = 0.0, hours_dry_bed = 0.0;
    f64 hours_waiting_ice = 0.0;
    bool on_dry_bed = false;
    s64 place_changes = 0;
    const char *stop_reason = "none";
    f64 stop_time = 0.0;
    const f64 equilibrium = INFINITY;
    u64 time_index = 0;
    for (; time_index < times->count; ++time_index)
    {
        const f64 time_s = times->values[time_index];
        const f64 next = time_index + 1 < times->count
                             ? times->values[time_index + 1]
                             : time_s + (time_index > 0 ? time_s - times->values[time_index - 1] : 3600.0);
        // the last row ends the run, as in transient: its hour is predicted (the decision) but not
        // counted, and the energy budget does not advance past it
        const bool last_row = time_index + 1 == times->count;
        const f64 hours_counted = last_row ? 0.0 : (next - time_s) / 3600.0;
        if (life.cycle_changes && select_animal(&life, time_index, budget, &deb_state))
        {
            const Animal *previous_animal = animal;
            animal = &life.animals[life.current_animal].animal;
            behaviour = behaviour_of(&life.animals[life.current_animal]);
            choice.posture =
                behaviour ? posture_like(animal, &choice.posture, previous_animal) : animal->default_posture;
            animal_pars = current_parameters(&life);
            if (!behaviour)
                choice.place.microhabitat.kind = microhabitat_kind(animal_pars->microhabitat);
            if (budget)
                set_standard_mass(animal, body_standard_mass_g(animal_pars, budget, &deb_state));
            ++animal_changes;
        }
        // temperature_initial_C = -999: the air temperature
        f64 last_core_C = temperature_core_C;
        if (last_core_C <= -998.0)
        {
            last_core_C = behaviour ? conditions_at(habitat, &conditions_cache, &choice.place, time_s).temperature_air_C
                                    : table->rows[time_index].temperature_air_C;
        }
        const bool satiated = is_satiated(pars, budget, &deb_state);
        if (budget)
        {
            // at the last hour's body temperature (kappa(T), romoli)
            inputs.carrying_embryo = carried_by_mother(budget, &deb_state);
            const DebFlows rates = deb_flows_per_day(budget, &deb_state, foraging, food_f, last_core_C);
            set_body_inputs_from_budget(pars, budget, &rates, &inputs);
        }
        Conditions conditions = {};
        f64 hydration = pars->hydration_initial, contact = equilibrium;
        f64 standard_mass_g = budget ? animal->standard_mass_kg / kilograms_per_gram : animal_pars->standard_mass_g;
        if (behaviour)
        {
            if (temperature_core_C <= -998.0)
            {
                temperature_core_C = conditions_at(habitat, &conditions_cache, &choice.place, time_s).temperature_air_C;
            }
            memory.satiated = satiated;
            if (drinking)
                inputs.drinking = animal->options.drinking == Drinking_rate &&
                                  is_thirsty(animal_pars, false, hydration, temperature_core_C);
            Choice chosen = egg_stays_put(budget, &deb_state)
                                ? behaviour->default_choice
                                : make_choice(behaviour, &memory, animal, &inputs, habitat, &conditions_cache,
                                              time_index, time_s, next, temperature_core_C,
                                              hydration * animal->standard_mass_kg, &choice, time_s - contact_start, 0);
            const bool dry = !pond_has_water(habitat->microclimate, time_index);
            const Choice bed = choice_on_dry_pond(animal);
            if (chosen.place.microhabitat.kind == MicrohabitatKind_water && dry)
            {
                if (animal->options.on_dry_pond == OnDryPond_stop)
                {
                    stop_reason = "dry pond";
                    stop_time = time_s;
                    break;
                }
                chosen = bed;
                on_dry_bed = true;
            }
            else if (!dry || !same_choice(&chosen, &bed))
            {
                on_dry_bed = false;
            }
            if (on_dry_bed)
                hours_dry_bed += hours_counted;
            if (blocked_by_ice(animal, habitat->microclimate, time_index, &choice, &chosen))
                chosen = choice;
            if (blocked_by_ice(animal, habitat->microclimate, time_index, &chosen, &behaviour->default_choice))
                hours_waiting_ice += hours_counted; // its usual place is the water
            if (!same_choice(&chosen, &choice))
            {
                if (!same_soil(&chosen.place, &choice.place))
                    contact_start = time_s;
                ++place_changes; // from hour 0, as in transient
                choice = chosen;
            }
            conditions = conditions_at(habitat, &conditions_cache, &choice.place, time_s);
        }
        else
        {
            conditions = table->rows[time_index];
            hydration = row_or_default(conditions.hydration, pars->hydration_initial);
            if (!budget)
            {
                standard_mass_g = row_or_default(conditions.standard_mass_g, animal_pars->standard_mass_g);
                if (standard_mass_g * kilograms_per_gram != animal->standard_mass_kg)
                    set_standard_mass(animal, standard_mass_g);
            }
            if (!isnan(conditions.soil_contact_start_s))
                contact = conditions.time_s - conditions.soil_contact_start_s;
            if (drinking)
                inputs.drinking =
                    animal->options.drinking == Drinking_rate && is_thirsty(animal_pars, false, hydration, last_core_C);
        }
        // searched from the previous steady state
        const Fluxes fluxes = fluxes_at_steady_state(animal, &inputs, &conditions, hydration, contact, &choice.posture,
                                                     temperature_core_C <= -998.0 ? NAN : temperature_core_C);
        temperature_core_C = fluxes.temperature_core_C;
        const f64 body_mass_kg = hydration * animal->standard_mass_kg;
        const bool active = behaviour ? is_active(behaviour, animal, &choice, temperature_core_C, body_mass_kg)
                                      : within_voluntary_limits(animal_pars, temperature_core_C, hydration);
        const DebOutput deb = {budget, &deb_state, &deb_step, deb_seconds, foraging};
        const LifeOutput where_in_life = life_output(&life, budget, &deb_state);
        if (behaviour)
        {
            hours_by_kind[choice.place.microhabitat.kind] += hours_counted;
            if (active)
                hours_active += hours_counted;
            const BehaviourOutput where = behaviour_output(&choice, habitat->microclimate, animal, active);
            append_result_row(result, time_s, standard_mass_g, &fluxes, &conditions, 0, NAN, NAN, &where,
                              budget ? &deb : 0, &where_in_life, with_drinking, &nodes);
        }
        else
        {
            append_result_row(result, conditions.time_s, standard_mass_g, &fluxes, &conditions, 0, NAN, NAN, 0,
                              budget ? &deb : 0, &where_in_life, with_drinking, &nodes);
        }
        if (budget && !last_row)
        {
            const MicrohabitatKind kind = choice.place.microhabitat.kind;
            foraging = forages(animal_pars, &animal->options, deb_stage(budget, &deb_state) >= DebStage_juvenile, kind,
                               temperature_core_C, hydration, satiated);
            // f = deb_f X / (X + K)
            food_f = functional_response(animal_pars, food_density(animal_pars, &conditions, kind));
            deb_seconds = next - time_s;
            update_breeding_season(&budget->reproduction, &deb_state, conditions.day_of_year, pars->latitude_deg,
                                   temperature_core_C, deb_seconds / 3600.0);
            deb_step =
                advance_energy_budget(budget, &deb_state, fluxes.temperature_correction * deb_seconds / seconds_per_day,
                                      foraging, fluxes.temperature_correction, food_f, temperature_core_C);
            if (within_voluntary_temperatures(animal_pars, temperature_core_C) &&
                has_option(&animal->options.spawning_places, kind))
            {
                spawn(budget, &deb_state);
            }
            set_standard_mass(animal, body_standard_mass_g(animal_pars, budget, &deb_state));
            if (deb_state.starved || died_of_ageing(budget, &deb_state))
            {
                stop_reason = deb_state.starved ? "starvation" : "ageing";
                stop_time = next;
                break;
            }
        }
        if (failed()) // once for the whole hour
            break;
    }
    if (failed())
    {
        add_to_error(" (steady state, at t = %.10g s)", times->values[time_index]);
        return;
    }
    const bool stopped = !same_text(stop_reason, "none");
    result->stopped_early = stopped;
    result->stop_time_s = stop_time;
    result->stop_reason = stop_reason;
    add_info(result, "mode", run_mode_names[RunMode_steady_state]);
    if (behaviour)
    {
        for (u64 kind = 0; kind < MicrohabitatKind_count; ++kind)
            add_info(result, hours_names[kind], number_text(hours_by_kind[kind]).chars);
        add_info(result, "hours_active", number_text(hours_active).chars);
        add_info(result, "place_changes", integer_text(place_changes).chars);
        add_info(result, "predictions", integer_text(memory.prediction_count).chars);
        if (climate_has_water(habitat->microclimate))
            add_info(result, "hours_dry_bed", number_text(hours_dry_bed).chars);
        if (!(habitat->microclimate->water_ice_m.count == 0))
            add_info(result, "hours_waiting_ice", number_text(hours_waiting_ice).chars);
    }
    if (budget || stopped)
    {
        add_info(result, "stopped_early", stopped ? "true" : "false");
        add_info(result, "stop_time_s", stopped ? number_text(stop_time).chars : "NA");
        add_info(result, "stop_reason", result->stop_reason);
    }
    if (life.cycle_changes)
        add_info(result, "animal_changes", integer_text(animal_changes).chars);
    if (budget)
    {
        add_info(result, "deb_E_0", number_text(budget->egg_reserve_J).chars);
        add_info(result, "deb_eggs", number_text(deb_state.eggs_laid).chars);
        add_info(result, "deb_clutches", number_text(deb_state.clutches_laid).chars);
        if (continuous_reproduction(budget))
        {
            add_info(result, "deb_reproduction_released_J", number_text(deb_state.reproduction_released_J).chars);
        }
    }
}
static void run_steady_state(const LifeCycle *cycle, RunEnvironment environment, SimulationResult *result)
{
    Arena arena = {};
    run_steady_state_in(cycle, environment, result, &arena);
    free_arena(&arena);
}
