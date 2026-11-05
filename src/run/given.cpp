#include "given.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <math.h>
#include <stdio.h>

#include "../animal/geometry.h"
#include "../animal/life_cycle.h"
#include "../balance/heat_water_balance.h"
#include "../base/numbers.h"
#include "../base/text.h"
#include "../deb/energy_budget.h"
#include "../parameters/options.h"
#include "../physics/constants.h"
#include "../physiology/drinking.h"
#include "output.h"

static void run_given(const Parameters *p, const EnvironmentTable *environment, SimulationResult *out)
{
    const u64 rows = environment->row_count;
    u64 with_weather = 0;
    for (u64 i = 0; i < rows; ++i)
    {
        const Conditions *c = &environment->rows[i];
        if (isnan(c->temperature_core_C))
        {
            fail("mode given needs temperature_core_C in every row");
            return;
        }
        if (c->foraging != 0.0 && c->foraging != 1.0)
        {
            fail("foraging must be 0 (no) or 1 (yes)");
            return;
        }
        if (i > 0 && !(c->time_s > environment->rows[i - 1].time_s))
        {
            fail("time_s must increase");
            return;
        }
        if (!isnan(c->temperature_air_C) && !isnan(c->humidity_air_percent) && !isnan(c->wind_speed_m_s))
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
    if (!with_fluxes && !p->deb)
    {
        fail("mode given computes the heat and water fluxes at the given body temperature "
             "(needs the weather columns) or the energy budget (deb = std or romoli)");
        return;
    }
    EnergyBudget energy_budget = {};
    EnergyBudget *budget = 0; // &energy_budget with the DEB model
    DebState s = default_deb_state();
    if (p->deb)
    {
        energy_budget = make_energy_budget(p);
        budget = &energy_budget;
        if (failed())
            return;
        s = initial_state(budget);
    }
    Animal given_animal = {};
    Animal *animal = 0; // &given_animal, with the weather columns
    const ModelOptions spawning_options = resolve_options(p);
    const bool spawns_there = has(&spawning_options.spawning_places, place_kind(microhabitat_kind(p->microhabitat)));
    BodyInputs inputs = default_body_inputs();
    if (with_fluxes)
    {
        if (budget && life_stage_index(budget, &s) == 0)
        {
            fail("mode given with the weather columns starts the DEB model at birth or later; "
                 "without them it also runs eggs");
            return;
        }
        given_animal = make_animal(p, budget ? masses(budget, &s).total_g : p->standard_mass_g);
        animal = &given_animal;
        inputs.budget = budget;
    }
    DebStep step = {};
    f64 seconds = 0.0;
    bool foraging = environment->rows[0].foraging == 1.0; // over the interval that ended at the row
    const MicrohabitatKind given_place = microhabitat_kind(p->microhabitat);
    f64 food_f = functional_response(p, food_density(p, &environment->rows[0], given_place));
    const DebOutput deb_output = {budget, &s, &step, 0.0, false};
    const bool drinking = with_fluxes && !same_text(p->drinking, drinking_names[Drinking_none]);
    const DrinkingOutput drank = {missing_value};
    if (with_fluxes)
    {
        NodeColumns nodes = {};
        add_node_columns(p, &nodes);
        flux_column_names(out, false, budget ? &deb_output : 0, 0, drinking, &nodes);
    }
    else
    {
        const Conditions no_conditions = {};
        const DebOutput deb_row = {budget, &s, &step, seconds, foraging};
        ColumnSink sink = {out, 0};
        budget_columns(&deb_row, &no_conditions, food_f, &sink);
    }
    const f64 contact_equilibrium = INFINITY;
    bool stopped = false;
    for (u64 i = 0; i < rows && !failed(); ++i)
    {
        const Conditions *c = &environment->rows[i];
        if (i > 0)
        {
            const Conditions *previous = &environment->rows[i - 1];
            seconds = c->time_s - previous->time_s;
            foraging = previous->foraging == 1.0;
            food_f = functional_response(p, food_density(p, previous, given_place));
            if (budget)
            {
                const f64 correction = temperature_correction(budget, previous->temperature_core_C);
                update_breeding_season(&budget->reproduction, &s, previous->day_of_year, p->latitude_deg,
                                       previous->temperature_core_C, seconds / 3600.0);
                step = advance(budget, &s, correction * seconds / seconds_per_day, foraging, correction, food_f,
                               previous->temperature_core_C);
                if (previous->temperature_core_C >= p->temperature_voluntary_min_C &&
                    previous->temperature_core_C <= p->temperature_voluntary_max_C && spawns_there)
                {
                    spawn(budget, &s);
                }
            }
        }
        if (with_fluxes)
        {
            if (budget)
            {
                set_standard_mass(animal, masses(budget, &s).total_g);
                const DebStep rates = rates_at(budget, &s, foraging, food_f, c->temperature_core_C);
                use_energy_budget_rates(p, budget, &rates, &inputs);
            }
            else
            {
                const f64 mass = row_or_default(c->standard_mass_g, p->standard_mass_g);
                if (mass * kilograms_per_gram != animal->standard_mass_kg)
                    set_standard_mass(animal, mass);
            }
            const f64 hydration = row_or_default(c->hydration, p->hydration_initial);
            const f64 contact =
                isnan(c->soil_contact_start_s) ? contact_equilibrium : c->time_s - c->soil_contact_start_s;
            if (drinking)
            {
                inputs.drinking = animal->options.drinking == Drinking_rate &&
                                  drinking_thirsty(p, false, hydration, c->temperature_core_C);
            }
            const Fluxes f = fluxes(animal, &inputs, c, contact, c->temperature_core_C,
                                    hydration * animal->standard_mass_kg, &animal->default_posture, true, 0, 0);
            const DebOutput deb = {budget, &s, &step, seconds, foraging};
            NodeColumns nodes = {};
            add_node_columns(p, &nodes);
            flux_row(out, c->time_s, animal->standard_mass_kg / kilograms_per_gram, &f, c, 0, missing_value,
                     missing_value, 0, budget ? &deb : 0, 0, drinking ? &drank : 0, &nodes);
        }
        else
        {
            const DebOutput deb_row = {budget, &s, &step, seconds, foraging};
            ColumnSink sink = {0, out};
            budget_columns(&deb_row, c, food_f, &sink);
        }
        if (budget && (s.starved || died_of_ageing(budget, &s)))
        {
            stopped = true;
            out->stopped_early = true;
            out->stop_time_s = c->time_s;
            out->stop_reason = s.starved ? "starvation" : "ageing";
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
        add_info(out, "deb_eggs", number_text(s.eggs).chars);
        add_info(out, "deb_clutches", number_text(s.clutches).chars);
        if (continuous_reproduction(budget))
        {
            add_info(out, "deb_reproduction_released_J", number_text(s.reproduction_released_J).chars);
        }
    }
}
