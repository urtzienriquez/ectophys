#include "given.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <math.h>

#include "../animal/animal.h"
#include "../balance/heat_water_balance.h"
#include "../balance/skin_balance.h"
#include "../base/numbers.h"
#include "../base/text.h"
#include "../behaviour/behaviour.h"
#include "../deb/energy_budget.h"
#include "../deb/reproduction.h"
#include "../environment/microhabitats.h"
#include "../parameters/prepare.h"
#include "../physics/constants.h"
#include "../physiology/drinking.h"
#include "output.h"
#include "simulation.h"

static void run_given(const Parameters *pars, const ModelOptions *opts, const EnvironmentTable *environment,
                      SimulationResult *result)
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
    if (!with_fluxes && opts->deb == DebModel_none)
    {
        fail("mode given computes the heat and water fluxes at the given body temperature "
             "(needs the weather columns) or the energy budget (deb = std or romoli)");
        return;
    }
    EnergyBudget energy_budget = {};
    DebState state = {};
    EnergyBudget *budget = set_up_budget(pars, opts, &energy_budget, &state); // &energy_budget with the DEB model
    if (failed())
    {
        return;
    }
    Animal given_animal = {};
    Animal *animal = 0; // &given_animal, with the weather columns
    BodyInputs inputs = default_body_inputs();
    if (with_fluxes)
    {
        if (budget && deb_stage(budget, &state) == DebStage_embryo)
        {
            fail("mode given with the weather columns starts the DEB model at birth or later; "
                 "without them it also runs eggs");
            return;
        }
        given_animal = make_animal(pars, opts, budget ? deb_masses(budget, &state).total_g : pars->standard_mass_g);
        animal = &given_animal;
        inputs.budget = budget;
    }
    DebFlows deb_step = {};
    f64 interval_s = 0.0;
    // the hour that starts at a row: its foraging (the table's) and food give the budget's rates at the row
    // and its step to the next row; a row's DebOutput is of the hour that ended (moved by hour_rows)
    bool foraging = false;
    f64 food_f = 0.0;
    const MicrohabitatKind given_place = microhabitat_kind(pars->microhabitat);
    MicrohabitatKind kind = given_place; // of the row before (its hour's spawning place)
    const DebOutput deb_output = {budget, &state, &deb_step, 0.0, false};
    const bool drinking = with_fluxes && opts->drinking != Drinking_none;
    const DrinkingOutput drank = {NAN};
    NodeColumns nodes = {}; // the columns of the body's nodes, with the fluxes
    add_node_columns(pars, opts, &nodes);
    if (with_fluxes)
    {
        result_column_names(result, false, budget ? &deb_output : 0, 0, drinking, &nodes);
    }
    else
    {
        const Conditions no_conditions = {};
        const DebFlows no_rates = {};
        ColumnSink sink = {result, 0};
        budget_columns(&deb_output, &no_conditions, &no_rates, &sink);
    }
    reserve_rows(result, rows);
    result->stop_reason = "none";
    for (u64 i = 0; i < rows; ++i)
    {
        // a table's water is the surface's: the animal's place takes its share
        Conditions row = environment->rows[i];
        const MicrohabitatKind kind_now = table_place_kind(given_place, &row);
        row.drinking_water_available = drinking_water_in(kind_now, row.drinking_water_available);
        const Conditions *conditions = &row;
        if (i > 0)
        {
            const Conditions *previous = &environment->rows[i - 1];
            interval_s = conditions->time_s - previous->time_s;
            if (budget)
            {
                const f64 correction = temperature_correction(budget, previous->temperature_core_C);
                deb_step = advance_budget_step(budget, &state, previous->day_of_year, previous->temperature_core_C,
                                               interval_s / 3600.0, correction * interval_s / seconds_per_day, foraging,
                                               correction, food_f, previous->temperature_core_C,
                                               within_voluntary_temperatures(pars, previous->temperature_core_C) &&
                                                   has_option(&opts->spawning_places, kind));
            }
        }
        const bool foraging_now = conditions->foraging == 1.0;
        const f64 food_now = functional_response(pars, food_density(pars, conditions, kind_now));
        const DebFlows rates =
            budget ? deb_flows_per_day(budget, &state, foraging_now, food_now, conditions->temperature_core_C)
                   : DebFlows{};
        const DebOutput deb = {budget, &state, &deb_step, interval_s, foraging ? 1.0 : 0.0}; // the hour that ended
        if (with_fluxes)
        {
            if (budget)
            {
                set_standard_mass(animal, deb_masses(budget, &state).total_g);
                set_body_inputs_from_budget(pars, budget, &rates, &inputs);
            }
            else
            {
                take_row_mass(animal, conditions->standard_mass_g, pars->standard_mass_g);
            }
            const f64 hydration = row_or_default(conditions->hydration, pars->hydration_initial);
            // on the soil since the start of the table, as in a transient run, unless it says otherwise
            const f64 contact =
                conditions->time_s - row_or_default(conditions->soil_contact_start_s, environment->rows[0].time_s);
            if (drinking)
            {
                inputs.drinking = animal->options.drinking == Drinking_rate &&
                                  is_thirsty(pars, false, hydration, conditions->temperature_core_C);
            }
            const ConditionsTerms terms = conditions_terms(animal, conditions, &animal->default_posture);
            // the shell and the limbs at their steady state with the given core (as a steady state run)
            const Fluxes fluxes_now =
                fluxes_nodes_steady(animal, &inputs, conditions, &terms, contact, conditions->temperature_core_C,
                                    hydration * animal->standard_mass_kg, &animal->default_posture, true);
            append_result_row(result, conditions->time_s, animal->standard_mass_kg / kilograms_per_gram, &fluxes_now,
                              conditions, 0, NAN, NAN, 0, budget ? &deb : 0, 0, drinking ? &drank : 0, &nodes);
        }
        else
        {
            ColumnSink sink = {0, result};
            budget_columns(&deb, conditions, &rates, &sink);
        }
        foraging = foraging_now;
        food_f = food_now;
        kind = kind_now;
        const char *death = budget_stop_reason(budget, &state);
        if (death)
        {
            result->stopped_early = true;
            result->stop_time_s = conditions->time_s;
            result->stop_reason = death;
            break;
        }
        if (failed())
        {
            add_to_error(" (given, at t = %.10g s)", conditions->time_s);
            break;
        }
    }
    add_info(result, "mode", run_mode_names[RunMode_given]);
    if (budget)
    {
        add_stop_info(result);
    }
    add_budget_info(result, budget, &state);
}
