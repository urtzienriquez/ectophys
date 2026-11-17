#include "output.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <assert.h>
#include <stdio.h>

#include "../base/arena.h"
#include "../base/csv.h"
#include "../base/files.h"
#include "../base/profiler.h"
#include "../base/text.h"
#include "../deb/mass_balance.h"
#include "../parameters/options.h"
#include "../physics/constants.h"
#include "../physics/radiation.h"

// the code of a text in the result's texts (added, copied into its arena, the first time)
static f64 text_code(SimulationResult *result, const char *text)
{
    for (u64 i = 0; i < result->text_count; ++i)
    {
        if (same_text(result->texts[i], text))
        {
            return (f64)i;
        }
    }
    if (result->text_count == array_count(result->texts))
    {
        fail("a result holds at most %d different texts", (s32)array_count(result->texts));
        return NAN;
    }
    result->texts[result->text_count] = copy_text(result->arena, text);
    return (f64)result->text_count++;
}

static SimulationResult columns_result(const NamedColumns *columns, Arena *arena)
{
    SimulationResult result = {};
    result.arena = arena;
    result.column_count = columns->count;
    const u64 rows = columns->count > 0 ? columns->columns[0].list.count : 0;
    for (u64 j = 0; j < columns->count; ++j)
    {
        result.columns[j] = columns->columns[j].name;
    }
    reserve_rows(&result, rows);
    for (u64 i = 0; i < rows; ++i)
    {
        for (u64 j = 0; j < columns->count; ++j)
        {
            append(arena, &result.cells, columns->columns[j].list.values[i]);
        }
    }
    return result;
}

// "2015-07-01 13:00" of seconds since 1970-01-01 (the proleptic Gregorian calendar, no time zones)
static ShortText date_text(f64 seconds)
{
    // the minute, then the day and the minute of the day
    const s64 minutes = (s64)floor(seconds / 60.0 + 0.5);
    const s64 days = minutes >= 0 ? minutes / 1440 : -((-minutes + 1439) / 1440);
    const s64 minute_of_day = minutes - days * 1440;
    // the days since 1970-01-01 as year, month and day (Hinnant's civil_from_days: eras of 400
    // years, each year from 1 March so that the leap day is its last)
    const s64 z = days + 719468;
    const s64 era = (z >= 0 ? z : z - 146096) / 146097;
    const s64 day_of_era = z - era * 146097;
    const s64 year_of_era = (day_of_era - day_of_era / 1460 + day_of_era / 36524 - day_of_era / 146096) / 365;
    const s64 day_of_year = day_of_era - (365 * year_of_era + year_of_era / 4 - year_of_era / 100);
    const s64 month_index = (5 * day_of_year + 2) / 153; // 0 = March
    const s64 day = day_of_year - (153 * month_index + 2) / 5 + 1;
    const s64 month = month_index < 10 ? month_index + 3 : month_index - 9;
    const s64 year = year_of_era + era * 400 + (month <= 2 ? 1 : 0);
    ShortText text;
    snprintf(text.chars, sizeof(text.chars), "%04d-%02d-%02d %02d:%02d", (s32)year, (s32)month, (s32)day,
             (s32)(minute_of_day / 60), (s32)(minute_of_day % 60));
    return text;
}

static const char *cell_text(const SimulationResult *result, u64 row, u64 column, Arena *arena)
{
    const f64 cell = result->cells.values[row * result->column_count + column];
    if (isnan(cell))
    {
        return 0;
    }
    switch (result->column_kinds[column])
    {
        case ColumnKind_number:
        {
            return 0;
        }
        case ColumnKind_text:
        {
            return result->texts[(u64)cell];
        }
        case ColumnKind_date:
        {
            return copy_text(arena, date_text(cell).chars);
        }
    }
    return 0;
}

static BehaviourOutput behaviour_output(const Choice *choice, const Microclimate *climate, const Animal *animal,
                                        bool active)
{
    BehaviourOutput where = {};
    where.choice = choice;
    where.retreat_depth_cm = choice->place.microhabitat.kind == MicrohabitatKind_retreat
                                 ? climate->depths_cm.values[choice->place.microhabitat.soil_depth_index]
                                 : NAN;
    where.active = active;
    where.microhabitat = microhabitat_name(&choice->place.microhabitat, climate);
    where.body_state = animal->options.body_states.states[choice->posture.body_state].name;
    return where;
}

// a column of a kind: its name in the header, its cell in a row
static void add_cell(ColumnSink *out, const char *name, ColumnKind kind, f64 cell)
{
    if (out->header_into)
    {
        SimulationResult *header = out->header_into;
        assert(header->column_count < array_count(header->columns));
        header->column_kinds[header->column_count] = kind;
        header->columns[header->column_count++] = name;
    }
    if (out->row_into)
    {
        append(out->row_into->arena, &out->row_into->cells, cell);
    }
}
// a column of numbers: its name in the header, or its value in the row
static void add_column(ColumnSink *out, const char *name, f64 value)
{
    add_cell(out, name, ColumnKind_number, value);
}
// a column of the interval that ended at the row (written so by every mode), and its value at the
// last row once hour_rows() has moved it
static void add_interval_column(ColumnSink *out, const char *name, f64 value, f64 last_value)
{
    add_cell(out, name, ColumnKind_number, value);
    if (out->header_into)
    {
        const u64 column = out->header_into->column_count - 1;
        out->header_into->column_is_interval[column] = true;
        out->header_into->column_last_value[column] = last_value;
    }
}
static void hour_rows(SimulationResult *result)
{
    if (result->cells.count == 0)
    {
        return;
    }
    const u64 columns = result->column_count;
    const u64 rows = result->cells.count / columns;
    for (u64 column = 0; column < columns; ++column)
    {
        if (!result->column_is_interval[column])
        {
            continue;
        }
        f64 *cells = result->cells.values;
        for (u64 row = 0; row + 1 < rows; ++row)
        {
            cells[row * columns + column] = cells[(row + 1) * columns + column];
        }
        cells[(rows - 1) * columns + column] = result->column_last_value[column];
    }
}
static void add_text_column(ColumnSink *out, const char *name, const char *text)
{
    add_cell(out, name, ColumnKind_text, out->row_into ? text_code(out->row_into, text) : 0.0);
}
// where the animal is and how it holds its body: the place (shade at the surface; a retreat's
// depth and ground) and the posture
static void place_columns(const Choice *choice, const char *microhabitat, f64 retreat_depth_cm, const char *body_state,
                          ColumnSink *out)
{
    const bool retreat = choice->place.microhabitat.kind == MicrohabitatKind_retreat;
    const bool in_water = choice->place.microhabitat.kind == MicrohabitatKind_water;
    add_text_column(out, "microhabitat", microhabitat);
    add_column(out, "shade_percent", retreat || in_water ? NAN : choice->place.shade_percent);
    add_column(out, "retreat_depth_cm", retreat ? retreat_depth_cm : NAN);
    add_column(out, "retreat_shaded", retreat ? (choice->place.microhabitat.shaded_ground ? 1.0 : 0.0) : NAN);
    add_text_column(out, "orientation", orientation_names[choice->posture.orientation]);
    add_text_column(out, "body_state", body_state);
}

// the calendar of a row: the date (when the environment has dates), the day of the year and the hour
static void calendar_columns(const Conditions *conditions, ColumnSink *out)
{
    add_cell(out, "date", ColumnKind_date, conditions->date_s);
    add_column(out, "day_of_year", conditions->day_of_year);
    add_column(out, "hour", conditions->hour);
}

// state, wet masses, and the mean powers and mass fluxes of the interval that ended at the row (moved
// by hour_rows to the row where it starts)
static void deb_columns(const DebOutput *deb, ColumnSink *out)
{
    const EnergyBudget *budget = deb->budget;
    const DebState *state = deb->state;
    const DebFlows *flows = deb->step;
    const Parameters *pars = &budget->parameters;
    const MassBalance *balance = &budget->mass_balance;
    const DebMasses masses = deb_masses(budget, state);
    const f64 volume = state->length_cm * state->length_cm * state->length_cm;
    const f64 per_s = deb->interval_s > 0.0 ? 1.0 / deb->interval_s : NAN; // totals -> rates
    const f64 per_min = per_s * seconds_per_minute;
    add_column(out, "stage", (f64)budget_phase(budget, state));
    add_column(out, "structure_cm3", volume);
    add_column(out, "length_mm", state->length_cm / pars->deb_del_M * 10.0); // L / delta_M
    add_column(out, "reserve_J", state->reserve_J);
    add_column(out, "reserve_scaled",
               volume > 0.0 ? scaled_reserve_density(budget, state->reserve_J, state->length_cm) : NAN);
    add_column(out, "maturity_J", state->maturity_J);
    add_column(out, "reproduction_J", state->reproduction_J);
    add_column(out, "stomach_J", state->stomach_J);
    add_column(out, "eggs", state->eggs_laid);
    add_column(out, "clutches", state->clutches_laid);
    if (reproduces_continuously(budget))
    {
        add_column(out, "reproduction_released_J", state->reproduction_released_J);
    }
    if (has_batch(budget))
    {
        add_column(out, "batch_J", state->batch_J);
    }
    if (is_viviparous(budget))
    {
        add_column(out, "pregnant", state->pregnant ? 1.0 : 0.0);
        add_column(out, "litter_J", state->litter_J);
        add_column(out, "young_maturity_J", state->pregnant ? state->young_maturity_J : NAN);
    }
    add_column(out, "mass_structure_g", masses.structure_g);
    add_column(out, "mass_reserve_g", masses.reserve_g);
    add_column(out, "mass_reproduction_g", masses.reproduction_g);
    add_column(out, "mass_stomach_g", masses.stomach_g);
    add_column(out, "hazard_per_d", state->hazard_per_d);
    add_column(out, "survival", state->survival);
    add_interval_column(out, "foraging", deb->foraging, 0.0);
    add_interval_column(out, "assimilation_W", flows->assimilation_J * per_s, NAN);
    add_interval_column(out, "mobilisation_W", flows->mobilisation_J * per_s, NAN);
    add_interval_column(out, "somatic_maintenance_W", flows->somatic_maintenance_J * per_s, NAN);
    add_interval_column(out, "maturity_maintenance_W", flows->maturity_maintenance_J * per_s, NAN);
    add_interval_column(out, "growth_W", flows->growth_J * per_s, NAN);
    add_interval_column(out, "allocation_W", flows->allocation_J * per_s, NAN);
    if (budget->model == DebModel_romoli)
    {
        add_interval_column(out, "recycling_W", flows->recycling_J * per_s, NAN); // dE/dt = p_A - p_C + recycling
    }
    const MassAmounts amounts = mass_amounts(balance, &flows->mass);
    add_interval_column(out, "oxygen_ml_min", amounts.oxygen_ml * per_min, NAN);
    add_interval_column(out, "carbon_dioxide_ml_min", amounts.carbon_dioxide_ml * per_min, NAN);
    add_interval_column(out, "water_metabolic_g_min", amounts.water_metabolic_g * per_min, NAN);
    add_interval_column(
        out, "food_eaten_g_min",
        wet_mass_g(flows->food_eaten_J, pars->deb_mu_X, balance->molar_mass_food, pars->deb_d_X) * per_min, NAN);
    add_interval_column(out, "food_processed_dry_g_min", amounts.food_dry_g * per_min, NAN);
    add_interval_column(out, "faeces_dry_g_min", amounts.faeces_dry_g * per_min, NAN);
    add_interval_column(out, "nitrogen_waste_g_min", amounts.nitrogen_waste_dry_g * per_min, NAN);
}

static void add_node_columns(const Parameters *pars, const ModelOptions *opts, NodeColumns *columns)
{
    columns->shell = columns->shell || opts->thermal_layers == ThermalLayers_core_shell;
    columns->blood = columns->blood || pars->blood_flow_heating_g_kg_s > 0.0 || pars->blood_flow_cooling_g_kg_s > 0.0;
    columns->limbs = columns->limbs || opts->appendages == Appendages_limbs;
}

static NodeColumns node_columns(const LifeCycle *cycle)
{
    NodeColumns columns = {};
    for (u64 i = 0; i < parameter_set_count(cycle); ++i)
    {
        add_node_columns(parameter_set(cycle, i), parameter_set_options(cycle, i), &columns);
    }
    return columns;
}

// the water exchanged since the start (g)
static f64 total_g(const f64 *state, s32 index)
{
    return state ? state[index] * 1000.0 : NAN;
}

static void flux_columns(f64 time_s, f64 standard_mass_g, const Fluxes *fluxes, const Conditions *conditions,
                         const f64 *state, f64 rehydration_events, f64 rehydration_g, const BehaviourOutput *behaviour,
                         const DebOutput *deb, const LifeOutput *life, const DrinkingOutput *drinking,
                         const NodeColumns *nodes, ColumnSink *out)
{
    const f64 g_per_min = 1000.0 * seconds_per_minute; // kg/s -> g/min
    const AbsorbedRadiation *radiation = &fluxes->skin.radiation;
    calendar_columns(conditions, out);
    add_column(out, "time_s", time_s);
    // the animal's own: a carried embryo's, not its mother's, whose body the heat budget takes
    const bool carried = deb && carried_by_mother(deb->budget, deb->state);
    add_column(out, "standard_mass_g", carried ? deb_masses(deb->budget, deb->state).total_g : standard_mass_g);
    add_column(out, "temperature_core_C", fluxes->temperature_core_C);
    add_column(out, "temperature_skin_C", fluxes->temperature_skin_C);
    add_column(out, "body_mass_g", fluxes->body_mass_g);
    add_column(out, "hydration", fluxes->hydration);
    add_column(out, "water_potential_J_kg", fluxes->water_potential_J_kg);
    add_column(out, "humidity_skin_percent", fluxes->skin.humidity_skin_percent);
    // heat (W): skin balance, Eq. 6 (radiation_absorbed + core_to_skin + water_to_skin =
    // longwave_emitted + convection + evaporation), then the core balance, Eq. 7
    add_column(out, "radiation_absorbed_W", radiation->total_W);
    add_column(out, "solar_direct_W", radiation->solar_direct_W);
    add_column(out, "solar_scattered_W", radiation->solar_scattered_W);
    add_column(out, "solar_reflected_W", radiation->solar_reflected_W);
    add_column(out, "longwave_sky_W", radiation->longwave_sky_W);
    add_column(out, "longwave_ground_W", radiation->longwave_ground_W);
    add_column(out, "longwave_emitted_W", fluxes->skin.longwave_emitted_W);
    add_column(out, "convection_W", fluxes->skin.convection_W);
    add_column(out, "evaporation_W", fluxes->skin.evaporation_W);
    add_column(out, "core_to_skin_W", fluxes->core_to_skin_W);
    add_column(out, "water_to_skin_W", fluxes->skin.water_to_skin_W);
    add_column(out, "substrate_to_core_W", fluxes->substrate_to_core_W);
    add_column(out, "metabolism_W", fluxes->metabolism_W);
    add_column(out, "respiration_W", fluxes->respiration_W);
    if (nodes->shell)
    {
        add_column(out, "temperature_shell_C", fluxes->temperature_shell_C);
        add_column(out, "core_to_shell_W", fluxes->core_to_shell_W);
    }
    if (nodes->shell || nodes->blood)
    {
        add_column(out, nodes->shell ? "blood_to_shell_W" : "blood_to_skin_W", fluxes->blood_to_shell_W);
    }
    if (nodes->limbs)
    {
        add_column(out, "temperature_limbs_C", fluxes->temperature_limbs_C);
        add_column(out, "core_to_limbs_W", fluxes->core_to_limbs_W);
        add_column(out, "blood_to_limbs_W", fluxes->blood_to_limbs_W);
        add_column(out, "limbs_radiation_absorbed_W", fluxes->limbs_surface.radiation_absorbed_W);
        add_column(out, "limbs_longwave_emitted_W", fluxes->limbs_surface.longwave_emitted_W);
        add_column(out, "limbs_convection_W", fluxes->limbs_surface.convection_W);
        add_column(out, "limbs_evaporation_W", fluxes->limbs_surface.evaporation_W);
        add_column(out, "limbs_water_to_skin_W", fluxes->limbs_surface.water_to_skin_W);
        add_column(out, "limbs_evaporation_g_min",
                   fluxes->limbs_surface.evaporation_kg_s * 1000.0 * seconds_per_minute);
    }
    // water (g/min): Eq. 1, storage = uptake - evaporation - eyes - respiration - urination
    add_column(out, "evaporation_g_min", fluxes->evaporation_kg_s * g_per_min);
    add_column(out, "eyes_g_min", fluxes->eyes_kg_s * g_per_min);
    add_column(out, "respiration_g_min", fluxes->respiration_kg_s * g_per_min);
    add_column(out, "uptake_g_min", fluxes->uptake_kg_s * g_per_min);
    add_column(out, "uptake_equilibrium_g_min", fluxes->uptake_equilibrium_kg_s * g_per_min);
    add_column(out, "soil_conductivity_kg_s_per_m3", fluxes->soil_conductivity_kg_s_per_m3);
    add_column(out, "soil_diffusivity_m2_s", fluxes->soil_diffusivity_m2_s);
    add_column(out, "urination_g_min", fluxes->urination_kg_s * g_per_min);
    add_column(out, "storage_g_min", fluxes->storage_kg_s * g_per_min);
    const StateLayout totals =
        state_layout(false, false, false, false); // the totals have the same place in every layout
    add_column(out, "evaporation_g", total_g(state, totals.evaporation));
    add_column(out, "eyes_g", total_g(state, totals.eyes));
    add_column(out, "respiration_g", total_g(state, totals.respiration));
    add_column(out, "uptake_g", total_g(state, totals.uptake));
    add_column(out, "urination_g", total_g(state, totals.urination));
    add_column(out, "rehydration_events", rehydration_events);
    add_column(out, "rehydration_g", rehydration_g);
    if (drinking)
    {
        add_column(out, "drinking_water_available", conditions->drinking_water_available);
        add_column(out, "drinking_g_min", fluxes->drinking_kg_s * g_per_min);
        add_column(out, "drinking_g", drinking->total_g);
    }
    add_column(out, "heat_transfer_W_m2_K", fluxes->skin.convection.heat_transfer_coefficient_W_m2_K);
    add_column(out, "mass_transfer_m_s", fluxes->skin.convection.mass_transfer_coefficient_m_s);
    add_column(out, "reynolds", fluxes->skin.convection.reynolds);
    add_column(out, "time_constant_min", fluxes->time_constant_s / seconds_per_minute);
    add_column(out, "temperature_air_C", conditions->temperature_air_C);
    add_column(out, "humidity_air_percent", conditions->humidity_air_percent);
    add_column(out, "wind_speed_m_s", conditions->wind_speed_m_s);
    add_column(out, "temperature_substrate_C", conditions->temperature_substrate_C);
    if (deb)
    {
        add_column(out, "temperature_correction", fluxes->temperature_correction);
        add_column(out, "food_water_g_min", fluxes->food_water_kg_s * g_per_min);
        deb_columns(deb, out);
    }
    if (life && life->has_stage_column)
    {
        add_text_column(out, "life_stage", life->stage);
    }
    if (life && life->has_period_column)
    {
        add_text_column(out, "period", life->period);
    }
    if (!behaviour)
    {
        return;
    }
    const Choice *choice = behaviour->choice;
    const bool in_water = choice->place.microhabitat.kind == MicrohabitatKind_water;
    place_columns(choice, behaviour->microhabitat.chars, behaviour->retreat_depth_cm, behaviour->body_state, out);
    add_column(out, "active", behaviour->active ? 1.0 : 0.0);
    add_column(out, "in_water", in_water ? 1.0 : 0.0);
    add_column(out, "water_depth_fraction", in_water ? choice->place.water_depth_fraction : NAN);
    add_column(out, "temperature_water_C", in_water ? conditions->temperature_water_C : NAN);
}

static void reserve_rows(SimulationResult *result, u64 row_count)
{
    result->cells.capacity = row_count * result->column_count;
    result->cells.values = push_array(result->arena, f64, result->cells.capacity);
}

static void result_column_names(SimulationResult *result, bool with_behaviour, const DebOutput *deb,
                                const LifeOutput *life, bool with_drinking, const NodeColumns *nodes)
{
    const Choice choice = {};
    const BehaviourOutput behaviour = {&choice, 0.0, false, {}, ""};
    const DrinkingOutput drinking = {0.0};
    const Fluxes no_fluxes = {};
    const Conditions no_conditions = {};
    ColumnSink out = {result, 0};
    flux_columns(0.0, 0.0, &no_fluxes, &no_conditions, 0, 0.0, 0.0, with_behaviour ? &behaviour : 0, deb, life,
                 with_drinking ? &drinking : 0, nodes, &out);
}

static void append_result_row(SimulationResult *result, f64 time_s, f64 standard_mass_g, const Fluxes *fluxes,
                              const Conditions *conditions, const f64 *state, f64 rehydration_events, f64 rehydration_g,
                              const BehaviourOutput *behaviour, const DebOutput *deb, const LifeOutput *life,
                              const DrinkingOutput *drinking, const NodeColumns *nodes)
{
    ColumnSink out = {0, result};
    flux_columns(time_s, standard_mass_g, fluxes, conditions, state, rehydration_events, rehydration_g, behaviour, deb,
                 life, drinking, nodes, &out);
}

static LifeOutput life_output(const LifeAnimals *life, const EnergyBudget *budget, const DebState *state)
{
    const bool stages = budget != 0 && life->cycle_changes;
    return LifeOutput{stages, life->cycle->period_count > 0, stages ? stage_names[life_stage(budget, state)] : "",
                      life->current_set >= Stage_count ? life->cycle->periods[life->current_set - Stage_count].name
                                                       : ""};
}

static void option_columns(const BehaviourExplanation::Predicted *option, const Microclimate *climate,
                           const Animal *animal, bool chosen, ColumnSink *out)
{
    const PredictedChoice none = {};
    const PredictedChoice *predicted = option ? &option->option : &none;
    const Choice *choice = &predicted->choice;
    const BehaviourOutput where = behaviour_output(choice, climate, animal, false);
    add_text_column(out, "step", option ? option->step : "");
    place_columns(choice, where.microhabitat.chars, where.retreat_depth_cm, where.body_state, out);
    add_column(out, "water_depth_fraction",
               choice->place.microhabitat.kind == MicrohabitatKind_water ? choice->place.water_depth_fraction : NAN);
    add_column(out, "temperature_predicted_C", predicted->temperature_predicted_C);
    add_column(out, "temperature_steady_C", predicted->temperature_steady_C);
    add_column(out, "hydration_predicted", predicted->hydration_predicted);
    // the threshold rules have no targets, so no shortfalls
    const bool targets = animal->options.behaviour_active != BehaviourActive_thresholds;
    add_column(out, "temperature_shortfall_C", targets ? predicted->temperature_shortfall_C : NAN);
    add_column(out, "hydration_shortfall", targets ? predicted->hydration_shortfall : NAN);
    add_column(out, "chosen", chosen ? 1.0 : 0.0);
}

static void budget_columns(const DebOutput *deb, const Conditions *conditions, const DebFlows *rates, ColumnSink *out)
{
    const f64 correction = temperature_correction(deb->budget, conditions->temperature_core_C);
    calendar_columns(conditions, out);
    add_column(out, "time_s", conditions->time_s);
    add_column(out, "temperature_core_C", conditions->temperature_core_C);
    add_column(out, "temperature_correction", correction);
    add_column(out, "standard_mass_g", deb_masses(deb->budget, deb->state).total_g);
    add_column(out, "metabolism_W", rates->mass.heat_J / seconds_per_day * correction);
    deb_columns(deb, out);
}

static void add_behaviour_info(SimulationResult *result, const BehaviourCounts *counts, s64 predictions,
                               const Microclimate *climate)
{
    for (u64 kind = 0; kind < MicrohabitatKind_count; ++kind)
    {
        add_info(result, hours_names[kind], number_text(counts->hours_by_kind[kind]).chars);
    }
    add_info(result, "hours_active", number_text(counts->hours_active).chars);
    add_info(result, "place_changes", integer_text(counts->place_changes).chars);
    add_info(result, "predictions", integer_text(predictions).chars);
    if (climate_has_water(climate))
    {
        add_info(result, "hours_dry_bed", number_text(counts->hours_dry_bed).chars);
    }
    if (climate->water_ice_m.count > 0)
    {
        add_info(result, "hours_waiting_ice", number_text(counts->hours_waiting_ice).chars);
    }
}

static void add_stop_info(SimulationResult *result)
{
    add_info(result, "stopped_early", result->stopped_early ? "true" : "false");
    add_info(result, "stop_time_s", result->stopped_early ? number_text(result->stop_time_s).chars : "NA");
    add_info(result, "stop_reason", result->stop_reason);
    if (result->stopped_early) // the notice every front end shows
    {
        char notice[256];
        snprintf(notice, sizeof(notice), "the run stopped at %s at t = %.1f h%s", result->stop_reason,
                 result->stop_time_s / seconds_per_hour,
                 same_text(result->stop_reason, "lethal dehydration")
                     ? "; use on_lethal_dehydration = \"rehydrate\" in the settings to continue"
                     : "");
        add_info(result, "stop_notice", notice);
    }
}

static void add_budget_info(SimulationResult *result, const EnergyBudget *budget, const DebState *state)
{
    if (!budget)
    {
        return;
    }
    add_info(result, "deb_E_0", number_text(budget->egg_reserve_J).chars);
    add_info(result, "deb_eggs", number_text(state->eggs_laid).chars);
    add_info(result, "deb_clutches", number_text(state->clutches_laid).chars);
    if (reproduces_continuously(budget))
    {
        add_info(result, "deb_reproduction_released_J", number_text(state->reproduction_released_J).chars);
    }
}

static void geometry_columns(f64 standard_mass_g, const BodyGeometry *geometry, f64 silhouette_zenith0_m2,
                             f64 substrate_to_core_W_K, ColumnSink *out)
{
    const f64 cm2 = 1.0 / square_metres_per_square_centimetre;
    add_column(out, "standard_mass_g", standard_mass_g);
    add_column(out, "area_total_cm2", geometry->total_area_m2 * cm2);
    add_column(out, "area_contact_cm2", geometry->contact_area_m2 * cm2);
    add_column(out, "area_exposed_cm2", geometry->exposed_area_m2 * cm2);
    add_column(out, "area_core_cm2", geometry->core_area_m2 * cm2);
    add_column(out, "convection_length_cm", geometry->characteristic_length_m / metres_per_centimetre);
    add_column(out, "silhouette_zenith0_cm2", silhouette_zenith0_m2 * cm2);
    add_column(out, "silhouette_normal_cm2", geometry->silhouette_normal_m2 * cm2);
    add_column(out, "silhouette_parallel_cm2", geometry->silhouette_parallel_m2 * cm2);
    add_column(out, "volume_cm3", geometry->volume_m3 * 1e6);
    add_column(out, "core_to_skin_W_K", geometry->core_to_skin_conductance_W_K);
    add_column(out, "substrate_to_core_W_K", substrate_to_core_W_K);
}

static void core_from_skin_columns(const Conditions *conditions, f64 standard_mass_g, f64 temperature_core_C,
                                   ColumnSink *out)
{
    add_column(out, "time_s", conditions->time_s);
    add_column(out, "standard_mass_g", standard_mass_g);
    add_column(out, "temperature_skin_C", conditions->temperature_skin_C);
    add_column(out, "temperature_substrate_C", conditions->temperature_substrate_C);
    add_column(out, "temperature_core_C", temperature_core_C);
}

// ---- the result as files (the command line) ----

// The output CSV: numbers with 10 significant digits, NA for a missing value.
static void write_csv(FileWriter *out, const SimulationResult *result, Arena *arena)
{
    const u64 columns = result->column_count, rows = result_rows(result);
    for (u64 j = 0; j < columns; ++j)
    {
        write_text(out, j ? "," : "");
        write_text(out, result->columns[j]);
    }
    write_text(out, "\n");
    const f64 *values = result->cells.values;
    for (u64 i = 0; i < rows; ++i)
    {
        const TemporaryMemory row_texts = begin_temporary_memory(arena); // the texts of its cells
        for (u64 j = 0; j < columns; ++j)
        {
            write_text(out, j ? "," : "");
            if (result->column_kinds[j] == ColumnKind_number)
            {
                write_csv_number(out, values[i * columns + j], 10);
                continue;
            }
            const char *cell = cell_text(result, i, j, arena);
            write_text(out, cell ? cell : "NA");
        }
        write_text(out, "\n");
        end_temporary_memory(row_texts);
    }
}

static void write_info(const char *output_path, const Parameters *pars, const SimulationResult *result, Arena *arena)
{
    TextBuilder path = make_text_builder(arena);
    append_format(&path, "%s.info", output_path);
    TextBuilder text = make_text_builder(arena);
    for (u64 item_index = 0; item_index < result->info_count; ++item_index)
    {
        const InfoItem *item = &result->info[item_index];
        append_format(&text, "%s = %s\n", item->name, item->value);
    }
    for (u64 i = 0; i < result->step_count; ++i)
    {
        append_format(&text, "step = %s\n", result->steps[i]);
    }
    append_text(&text, "# parameters used\n");
    append_text(&text, describe_parameters(pars, 0, false, arena));
    if (!write_entire_file(path.chars, text.chars))
    {
        fail("cannot write the information file: %s", path.chars);
    }
}

inline void write_result_files(const char *path, const Parameters *pars, const SimulationResult *result, Arena *arena)
{
    TimeBlock("write output");
    FileWriter out = {};
    if (!begin_file_writer(&out, path, arena))
    {
        fail("cannot write output file: %s", path);
        return;
    }
    write_csv(&out, result, arena);
    if (!end_file_writer(&out))
    {
        fail("cannot write output file: %s", path);
        return;
    }
    write_info(path, pars, result, arena);
}
