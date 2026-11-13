#include "given.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <math.h>

#include "../animal/animal.h"
#include "../balance/heat_water_balance.h"
#include "../base/numbers.h"
#include "../base/text.h"
#include "../deb/energy_budget.h"
#include "../deb/reproduction.h"
#include "../environment/conditions.h"
#include "../environment/microhabitats.h"
#include "../parameters/options.h"
#include "../parameters/parameters.h"
#include "../physics/constants.h"
#include "../physiology/drinking.h"
#include "output.h"

static void run_given(const Parameters *pars, const EnvironmentTable *environment, SimulationResult *out)
{
    const u64 rows = environment->row_count;
    u64 with_weather = 0;
    for (u64 i = 0; i < rows; ++i)
    {
        const Conditions *conditions = &environment->rows[i];
        if (isnan(conditions->temperature_core_C))
        {
            fail("mode given needs temperature_core_C in every row");
            return;
        }
        if (conditions->foraging != 0.0 && conditions->foraging != 1.0)
        {
            fail("foraging must be 0 (no) or 1 (yes)");
            return;
        }
        if (i > 0 && !(conditions->time_s > environment->rows[i - 1].time_s))
        {
            fail("time_s must increase");
            return;
        }
        if (!isnan(conditions->temperature_air_C) && !isnan(conditions->humidity_air_percent) &&
            !isnan(conditions->wind_speed_m_s))
        {
            ++with_weather;
        }
    }
    if (with_weather != 0 && with_weather != rows)
    {
        fail("mode given: the weather columns (temperature_air_C, humidity_air_percent, "
             "wind_speed_m_s) must be in every row or in none");
        return;
    }
    const bool with_fluxes = with_weather == rows;
    if (!with_fluxes && !pars->deb)
    {
        fail("mode given computes the heat and water fluxes at the given body temperature "
             "(needs the weather columns) or the energy budget (deb = std or romoli)");
        return;
    }
    EnergyBudget energy_budget = {};
    EnergyBudget *budget = 0; // &energy_budget with the DEB model
    DebState state = default_deb_state();
    if (pars->deb)
    {
        energy_budget = make_energy_budget(pars);
        budget = &energy_budget;
        if (failed())
            return;
        state = initial_deb_state(budget);
    }
    Animal given_animal = {};
    Animal *animal = 0; // &given_animal, with the weather columns
    const ModelOptions opts = resolve_options(pars);
    const bool spawns_there = has(&opts.spawning_places, microhabitat_kind(pars->microhabitat));
    BodyInputs inputs = default_body_inputs();
    if (with_fluxes)
    {
        if (budget && deb_stage(budget, &state) == DebStage_embryo)
        {
            fail("mode given with the weather columns starts the DEB model at birth or later; "
                 "without them it also runs eggs");
            return;
        }
        given_animal = make_animal(pars, budget ? deb_masses(budget, &state).total_g : pars->standard_mass_g);
        animal = &given_animal;
        inputs.budget = budget;
    }
    DebFlows step = {};
    f64 seconds = 0.0;
    bool foraging = environment->rows[0].foraging == 1.0; // over the interval that ended at the row
    const MicrohabitatKind given_place = microhabitat_kind(pars->microhabitat);
    f64 food_f = functional_response(pars, food_density(pars, &environment->rows[0], given_place));
    const DebOutput deb_output = {budget, &state, &step, 0.0, false};
    const bool drinking = with_fluxes && !same_text(pars->drinking, drinking_names[Drinking_none]);
    const DrinkingOutput drank = {missing};
    if (with_fluxes)
    {
        NodeColumns nodes = {};
        add_node_columns(pars, &nodes);
        result_column_names(out, false, budget ? &deb_output : 0, 0, drinking, &nodes);
    }
    else
    {
        const Conditions no_conditions = {};
        const DebOutput deb_row = {budget, &state, &step, seconds, foraging};
        ColumnSink sink = {out, 0};
        budget_columns(&deb_row, &no_conditions, food_f, &sink);
    }
    const f64 contact_equilibrium = INFINITY;
    bool stopped = false;
    for (u64 i = 0; i < rows && !failed(); ++i)
    {
        const Conditions *conditions = &environment->rows[i];
        if (i > 0)
        {
            const Conditions *previous = &environment->rows[i - 1];
            seconds = conditions->time_s - previous->time_s;
            foraging = previous->foraging == 1.0;
            food_f = functional_response(pars, food_density(pars, previous, given_place));
            if (budget)
            {
                const f64 correction = temperature_correction(budget, previous->temperature_core_C);
                update_breeding_season(&budget->reproduction, &state, previous->day_of_year, pars->latitude_deg,
                                       previous->temperature_core_C, seconds / 3600.0);
                step = advance_energy_budget(budget, &state, correction * seconds / seconds_per_day, foraging,
                                             correction, food_f, previous->temperature_core_C);
                if (previous->temperature_core_C >= pars->temperature_voluntary_min_C &&
                    previous->temperature_core_C <= pars->temperature_voluntary_max_C && spawns_there)
                {
                    spawn(budget, &state);
                }
            }
        }
        if (with_fluxes)
        {
            if (budget)
            {
                set_standard_mass(animal, deb_masses(budget, &state).total_g);
                const DebFlows rates =
                    deb_flows_per_day(budget, &state, foraging, food_f, conditions->temperature_core_C);
                set_body_inputs_from_budget(pars, budget, &rates, &inputs);
            }
            else
            {
                const f64 mass = row_or_default(conditions->standard_mass_g, pars->standard_mass_g);
                if (mass * kilograms_per_gram != animal->standard_mass_kg)
                    set_standard_mass(animal, mass);
            }
            const f64 hydration = row_or_default(conditions->hydration, pars->hydration_initial);
            const f64 contact = isnan(conditions->soil_contact_start_s)
                                    ? contact_equilibrium
                                    : conditions->time_s - conditions->soil_contact_start_s;
            if (drinking)
            {
                inputs.drinking = animal->options.drinking == Drinking_rate &&
                                  drinking_thirsty(pars, false, hydration, conditions->temperature_core_C);
            }
            const Fluxes fluxes_now =
                fluxes(animal, &inputs, conditions, contact, conditions->temperature_core_C,
                       hydration * animal->standard_mass_kg, &animal->default_posture, true, 0, 0);
            const DebOutput deb = {budget, &state, &step, seconds, foraging};
            NodeColumns nodes = {};
            add_node_columns(pars, &nodes);
            append_result_row(out, conditions->time_s, animal->standard_mass_kg / kilograms_per_gram, &fluxes_now,
                              conditions, 0, missing, missing, 0, budget ? &deb : 0, 0, drinking ? &drank : 0, &nodes);
        }
        else
        {
            const DebOutput deb_row = {budget, &state, &step, seconds, foraging};
            ColumnSink sink = {0, out};
            budget_columns(&deb_row, conditions, food_f, &sink);
        }
        if (budget && (state.starved || died_of_ageing(budget, &state)))
        {
            stopped = true;
            out->stopped_early = true;
            out->stop_time_s = conditions->time_s;
            out->stop_reason = state.starved ? "starvation" : "ageing";
            break;
        }
    }
    add_info(out, "mode", "given");
    if (budget)
    {
        add_info(out, "stopped_early", stopped ? "true" : "false");
        add_info(out, "stop_time_s", stopped ? number_text(out->stop_time_s).chars : "NA");
        add_info(out, "stop_reason", stopped ? out->stop_reason : "none");
        add_info(out, "deb_E_0", number_text(budget->egg_reserve_J).chars);
        add_info(out, "deb_eggs", number_text(state.eggs_laid).chars);
        add_info(out, "deb_clutches", number_text(state.clutches_laid).chars);
        if (continuous_reproduction(budget))
        {
            add_info(out, "deb_reproduction_released_J", number_text(state.reproduction_released_J).chars);
        }
    }
}
