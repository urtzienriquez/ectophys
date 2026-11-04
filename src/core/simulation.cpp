#include "simulation.h"
#include "types.h"
#include "errors.h"

#include <math.h>
#include <stdio.h>
#include <string>
#include <vector>

#include "../behaviour/behaviour.h"
#include "../body/geometry.h"
#include "animal.h"
#include "life_cycle.h"
#include "numbers.h"
#include "options.h"
#include "profiler.h"
#include "../deb/energy_budget.h"
#include "../numerics/ode_solver.h"
#include "../physics/conduction.h"
#include "../physics/constants.h"
#include "../physiology/drinking.h"

const f64 missing_value = NAN;

// Where the animal is and whether it is active, for the outputs of runs with behaviour.
struct BehaviourOutput
{
    const Place *place;
    f64 retreat_depth_cm; // of the soil node, in a retreat
    bool active;
};
// the depth of the soil node of a retreat (NaN elsewhere)
static f64 retreat_depth_cm(const Microclimate *climate, const Place *place)
{
    return place->microhabitat.kind == MicrohabitatKind_retreat ? climate->depths_cm[place->microhabitat.node] : NAN;
}

// The energy budget, for the outputs of runs with the DEB model: the state at the time of
// a row, and what happened over the interval that ended there (totals over `seconds` of
// real time, 0 at the start), including whether the animal foraged.
struct DebOutput
{
    const EnergyBudget *budget;
    const DebState *state;
    const DebStep *step;
    f64 seconds;
    bool foraging;
};

// Where the columns of an output go: their names (the header) or their values (a row). A
// function that writes columns writes each with add_column, its name and its value on one
// line, so that names and values cannot get out of step.
struct ColumnSink
{
    std::vector<std::string> *names;
    std::vector<f64> *values;
};
static void add_column(ColumnSink *out, const char *name, f64 value)
{
    if (out->names)
        out->names->push_back(name);
    if (out->values)
        out->values->push_back(value);
}

// The columns of the energy budget (DebOutput): state, wet masses, and the mean powers
// and mass fluxes of the interval that ended at the row.
static void deb_columns(const DebOutput *d, ColumnSink *out)
{
    const EnergyBudget &budget = *d->budget;
    const DebState &s = *d->state;
    const DebStep &x = *d->step;
    const Parameters &p = budget.parameters;
    const MassBalance &m = budget.mass_balance;
    const DebMasses w = masses(&budget, &s);
    const f64 volume = s.length_cm * s.length_cm * s.length_cm;
    const f64 per_s = d->seconds > 0.0 ? 1.0 / d->seconds : missing_value; // totals -> rates
    const f64 per_min = per_s * seconds_per_minute;
    add_column(out, "stage", life_stage_index(&budget, &s));
    add_column(out, "structure_cm3", volume);
    add_column(out, "length_mm", s.length_cm / p.deb_del_M * 10.0); // physical length L / delta_M
    add_column(out, "reserve_J", s.reserve_J);
    add_column(out, "reserve_scaled",
               volume > 0.0 ? s.reserve_J / (budget.reserve_density_max * volume) : missing_value);
    add_column(out, "maturity_J", s.maturity_J);
    add_column(out, "reproduction_J", s.reproduction_J);
    add_column(out, "stomach_J", s.stomach_J);
    add_column(out, "eggs", s.eggs);
    add_column(out, "clutches", s.clutches);
    if (continuous_reproduction(&budget))
        add_column(out, "reproduction_released_J", s.reproduction_released_J);
    if (has_batch(&budget))
        add_column(out, "batch_J", s.batch_J);
    if (viviparous(&budget))
    {
        add_column(out, "pregnant", s.pregnant ? 1.0 : 0.0);
        add_column(out, "litter_J", s.litter_J);
        add_column(out, "young_maturity_J", s.pregnant ? s.young_maturity_J : missing_value);
    }
    add_column(out, "mass_structure_g", w.structure_g);
    add_column(out, "mass_reserve_g", w.reserve_g);
    add_column(out, "mass_reproduction_g", w.reproduction_g);
    add_column(out, "mass_stomach_g", w.stomach_g);
    add_column(out, "hazard_per_d", s.hazard_per_d);
    add_column(out, "survival", s.survival);
    add_column(out, "foraging", d->foraging ? 1.0 : 0.0);
    // the powers (W) and mass fluxes (per minute) of the last interval
    add_column(out, "assimilation_W", x.assimilation_J * per_s);
    add_column(out, "mobilisation_W", x.mobilisation_J * per_s);
    add_column(out, "somatic_maintenance_W", x.somatic_maintenance_J * per_s);
    add_column(out, "maturity_maintenance_W", x.maturity_maintenance_J * per_s);
    add_column(out, "growth_W", x.growth_J * per_s);
    add_column(out, "allocation_W", x.allocation_J * per_s);
    add_column(out, "oxygen_ml_min", -x.mass.oxygen_mol * millilitres_per_mol_gas * per_min);
    add_column(out, "carbon_dioxide_ml_min", x.mass.carbon_dioxide_mol * millilitres_per_mol_gas * per_min);
    add_column(out, "water_metabolic_g_min", x.mass.water_mol * grams_per_mol_water * per_min);
    add_column(out, "food_eaten_g_min", x.food_eaten_J / p.deb_mu_X * m.molar_mass_food / p.deb_d_X * per_min);
    add_column(out, "food_processed_dry_g_min", -x.mass.food_mol * m.molar_mass_food * per_min); // dry food assimilated
    add_column(out, "faeces_dry_g_min", x.mass.faeces_mol * m.molar_mass_faeces * per_min);
    add_column(out, "nitrogen_waste_g_min", x.mass.nitrogen_waste_mol * m.molar_mass_nitrogen_waste * per_min);
}

// Drinking (physiology/drinking.h), for the outputs: the water drunk since the start (g;
// NaN at steady state, where the hydration is fixed).
struct DrinkingOutput
{
    f64 total_g;
};

// Where the animal is in its life cycle: its stage (1 embryo, 2 larva, 3 juvenile, 4 adult;
// with the energy budget) and its period (0 none, 1 the first, ...; with periods).
struct LifeOutput
{
    bool stages, periods; // which columns there are
    f64 stage, period;
};

// The columns of the other nodes of the body (Tracy 1982), when any stage has them: the
// shell, blood flow to the shell or skin, and the limbs.
struct NodeColumns
{
    bool shell, blood, limbs;
};
static void add_node_columns(const Parameters *s, NodeColumns *n)
{
    n->shell = n->shell || s->thermal_layers == thermal_layers_names[ThermalLayers_core_shell];
    n->blood = n->blood || s->blood_flow_heating_g_kg_s > 0.0 || s->blood_flow_cooling_g_kg_s > 0.0;
    n->limbs = n->limbs || s->appendages == appendages_names[Appendages_limbs];
}
static NodeColumns node_columns(const LifeCycle *cycle)
{
    NodeColumns n = {};
    for (u64 i = 0; i < parameter_set_count(cycle); ++i)
        add_node_columns(parameter_set(cycle, i), &n);
    return n;
}

// the water exchanged since the start (g), from the cumulative states
static f64 total_g(const std::vector<f64> *state, s32 index)
{
    return state ? (*state)[index] * 1000.0 : missing_value;
}

// The output columns, in order.
static void flux_columns(f64 time_s, f64 standard_mass_g, const Fluxes *f, const Conditions *c,
                         const std::vector<f64> *state, f64 rehydration_events, f64 rehydration_g,
                         const BehaviourOutput *behaviour, const DebOutput *deb, const LifeOutput *life,
                         const DrinkingOutput *drinking, const NodeColumns *nodes, ColumnSink *out)
{
    const f64 g_per_min = 1000.0 * seconds_per_minute; // kg/s -> g/min
    const AbsorbedRadiation &q = f->skin.radiation;
    add_column(out, "time_s", time_s);
    add_column(out, "standard_mass_g", standard_mass_g);
    // state
    add_column(out, "temperature_core_C", f->temperature_core_C);
    add_column(out, "temperature_skin_C", f->temperature_skin_C);
    add_column(out, "body_mass_g", f->body_mass_g);
    add_column(out, "hydration", f->hydration);
    add_column(out, "water_potential_J_kg", f->water_potential_J_kg);
    add_column(out, "humidity_skin_percent", f->skin.humidity_skin_percent);
    // heat (W): the skin balance, Eq. 6 (radiation_absorbed + core_to_skin + water_to_skin =
    // longwave_emitted + convection + evaporation), then the core balance, Eq. 7
    add_column(out, "radiation_absorbed_W", q.total);
    add_column(out, "solar_direct_W", q.solar_direct);
    add_column(out, "solar_scattered_W", q.solar_scattered);
    add_column(out, "solar_reflected_W", q.solar_reflected);
    add_column(out, "longwave_sky_W", q.longwave_sky);
    add_column(out, "longwave_ground_W", q.longwave_ground);
    add_column(out, "longwave_emitted_W", f->skin.longwave_emitted_W);
    add_column(out, "convection_W", f->skin.convection_W);
    add_column(out, "evaporation_W", f->skin.evaporation_W);
    add_column(out, "core_to_skin_W", f->core_to_skin_W);
    add_column(out, "water_to_skin_W", f->skin.water_to_skin_W);
    add_column(out, "substrate_to_core_W", f->substrate_to_core_W);
    add_column(out, "metabolism_W", f->metabolism_W);
    add_column(out, "respiration_W", f->respiration_W);
    if (nodes && nodes->shell)
    {
        // the shell: T_sh, the heat from the core (tissue and blood) and the blood's part
        add_column(out, "temperature_shell_C", f->temperature_shell_C);
        add_column(out, "core_to_shell_W", f->core_to_shell_W);
    }
    if (nodes && (nodes->shell || nodes->blood))
        add_column(out, nodes->shell ? "blood_to_shell_W" : "blood_to_skin_W", f->blood_to_shell_W);
    if (nodes && nodes->limbs)
    {
        // the limbs: T_l, the heat from the core (tissue and blood), the blood's part, and the
        // terms of the energy balance of their surface
        add_column(out, "temperature_limbs_C", f->temperature_limbs_C);
        add_column(out, "core_to_limbs_W", f->core_to_limbs_W);
        add_column(out, "blood_to_limbs_W", f->blood_to_limbs_W);
        add_column(out, "limbs_radiation_absorbed_W", f->limbs.radiation_absorbed_W);
        add_column(out, "limbs_longwave_emitted_W", f->limbs.longwave_emitted_W);
        add_column(out, "limbs_convection_W", f->limbs.convection_W);
        add_column(out, "limbs_evaporation_W", f->limbs.evaporation_W);
        add_column(out, "limbs_water_to_skin_W", f->limbs.water_to_skin_W);
        add_column(out, "limbs_evaporation_g_min", f->limbs.evaporation_kg_s * 1000.0 * seconds_per_minute);
    }
    // water (g/min): Eq. 1, storage = uptake - evaporation - eyes - respiration - urination
    add_column(out, "evaporation_g_min", f->evaporation_kg_s * g_per_min);
    add_column(out, "eyes_g_min", f->eyes_kg_s * g_per_min);
    add_column(out, "respiration_g_min", f->respiration_kg_s * g_per_min);
    add_column(out, "uptake_g_min", f->uptake_kg_s * g_per_min);
    add_column(out, "uptake_equilibrium_g_min", f->uptake_equilibrium_kg_s * g_per_min);
    add_column(out, "soil_conductivity_kg_s_m3", f->soil_conductivity_kg_s_m3);
    add_column(out, "soil_diffusivity_m2_s", f->soil_diffusivity_m2_s);
    add_column(out, "urination_g_min", f->urination_kg_s * g_per_min);
    add_column(out, "storage_g_min", f->storage_kg_s * g_per_min);
    // water since the start (g)
    const StateLayout totals =
        state_layout(false, false, false, false); // the water totals are at the same place in every layout
    add_column(out, "evaporation_g", total_g(state, totals.evaporation));
    add_column(out, "eyes_g", total_g(state, totals.eyes));
    add_column(out, "respiration_g", total_g(state, totals.respiration));
    add_column(out, "uptake_g", total_g(state, totals.uptake));
    add_column(out, "urination_g", total_g(state, totals.urination));
    add_column(out, "rehydration_events", rehydration_events);
    add_column(out, "rehydration_g", rehydration_g);
    if (drinking)
    {
        // the water to drink where the animal is (0-1), the rate it drinks and what it drank
        add_column(out, "drinking_water_available", c->drinking_water_available);
        add_column(out, "drinking_g_min", f->drinking_kg_s * g_per_min);
        add_column(out, "drinking_g", drinking->total_g);
    }
    // transfer
    add_column(out, "heat_transfer_W_m2_K", f->skin.convection.heat_transfer_coefficient);
    add_column(out, "mass_transfer_m_s", f->skin.convection.mass_transfer_coefficient);
    add_column(out, "reynolds", f->skin.convection.reynolds);
    add_column(out, "time_constant_min", f->time_constant_s / seconds_per_minute);
    // environment
    add_column(out, "temperature_air_C", c->temperature_air_C);
    add_column(out, "humidity_air_percent", c->humidity_air_percent);
    add_column(out, "wind_speed_m_s", c->wind_speed_m_s);
    add_column(out, "temperature_substrate_C", c->temperature_substrate_C);
    if (deb)
    {
        add_column(out, "temperature_correction", f->temperature_correction);
        add_column(out, "food_water_g_min", f->food_water_kg_s * g_per_min);
        deb_columns(deb, out);
    }
    if (life && life->stages)
        add_column(out, "life_stage", life->stage);
    if (life && life->periods)
        add_column(out, "period", life->period);
    if (!behaviour)
        return;
    // behaviour: where the animal is
    const Place &place = *behaviour->place;
    const bool retreat = place.microhabitat.kind == MicrohabitatKind_retreat;
    const bool in_water = place.microhabitat.kind == MicrohabitatKind_water;
    add_column(out, "shade_percent", retreat || in_water ? missing_value : place.shade_percent);
    add_column(out, "retreat_depth_cm", retreat ? behaviour->retreat_depth_cm : missing_value);
    add_column(out, "retreat_shaded", retreat ? (place.microhabitat.shaded_ground ? 1.0 : 0.0) : missing_value);
    // 1 normal to the sun, 2 parallel, 0 in between
    const Orientation orientation = place.posture.orientation;
    add_column(out, "orientation",
               orientation == Orientation_normal_to_sun     ? 1.0
               : orientation == Orientation_parallel_to_sun ? 2.0
                                                            : 0.0);
    // the body state, its index in body_states with 0 the usual body (R gives its name)
    add_column(out, "body_state", (f64)place.posture.body_state);
    add_column(out, "active", behaviour->active ? 1.0 : 0.0);
    add_column(out, "in_water", in_water ? 1.0 : 0.0);
    add_column(out, "water_depth_fraction", in_water ? place.water_depth_fraction : missing_value);
    add_column(out, "temperature_water_C", in_water ? c->temperature_water_C : missing_value);
}

static std::vector<std::string> flux_column_names(bool with_behaviour, const DebOutput *deb, const LifeOutput *life,
                                                  bool with_drinking, const NodeColumns *nodes)
{
    std::vector<std::string> names;
    const Place place = {};
    const BehaviourOutput behaviour = {&place, 0.0, false};
    const DrinkingOutput drinking = {0.0};
    const Fluxes no_fluxes = {};
    const Conditions no_conditions = {};
    ColumnSink out = {&names, nullptr};
    flux_columns(0.0, 0.0, &no_fluxes, &no_conditions, nullptr, 0.0, 0.0, with_behaviour ? &behaviour : nullptr, deb,
                 life, with_drinking ? &drinking : nullptr, nodes, &out);
    return names;
}

// one row of the output columns, added at the end of the values of a result
static void flux_row(SimulationResult *result, f64 time_s, f64 standard_mass_g, const Fluxes *f, const Conditions *c,
                     const std::vector<f64> *state, f64 rehydration_events, f64 rehydration_g,
                     const BehaviourOutput *behaviour, const DebOutput *deb, const LifeOutput *life,
                     const DrinkingOutput *drinking, const NodeColumns *nodes)
{
    ColumnSink out = {nullptr, &result->values};
    flux_columns(time_s, standard_mass_g, f, c, state, rehydration_events, rehydration_g, behaviour, deb, life,
                 drinking, nodes, &out);
}

// The times the integration must reach: every output time, and every environment time
// (steps never cross them), with times closer than the time tolerance merged.
struct IntegrationTargets
{
    std::vector<f64> times;
    std::vector<char> is_output; // per time
    f64 time_tolerance;
    bool start_is_output;
};
// whether t is one of the output times (sorted), within epsilon
static bool is_output_time(const std::vector<f64> *outputs, f64 epsilon, f64 t)
{
    const u64 next = first_not_below(outputs->data(), outputs->size(), t - epsilon);
    return next < outputs->size() && fabs((*outputs)[next] - t) < epsilon;
}

static IntegrationTargets integration_targets(std::vector<f64> outputs, const std::vector<f64> *breakpoints,
                                              f64 start_time)
{
    IntegrationTargets targets = {};
    sort_increasing(outputs.data(), outputs.size());
    const f64 end_time = outputs.back();
    const f64 epsilon = 1.0e-9 * maximum(1.0, fabs(end_time));
    targets.time_tolerance = epsilon;
    for (f64 t : outputs)
        if (t > start_time + epsilon)
            targets.times.push_back(t);
    for (f64 t : *breakpoints)
        if (t > start_time + epsilon && t < end_time - epsilon)
            targets.times.push_back(t);
    sort_increasing(targets.times.data(), targets.times.size());
    // times closer than epsilon to the last one kept are merged into it
    u64 kept = 0;
    for (u64 i = 0; i < targets.times.size(); ++i)
    {
        if (kept == 0 || !(fabs(targets.times[kept - 1] - targets.times[i]) < epsilon))
            targets.times[kept++] = targets.times[i];
    }
    targets.times.resize(kept);
    for (f64 t : targets.times)
        targets.is_output.push_back(is_output_time(&outputs, epsilon, t));
    targets.start_is_output = is_output_time(&outputs, epsilon, start_time);
    return targets;
}

// the counter of the hours spent in a kind of microhabitat
static f64 *hours_by_kind(MicrohabitatKind kind, f64 *surface, f64 *retreat, f64 *water)
{
    return &(kind == MicrohabitatKind_surface ? *surface : kind == MicrohabitatKind_water ? *water : *retreat);
}

static f64 row_or_default(f64 row_value, f64 default_value)
{
    return isnan(row_value) ? default_value : row_value;
}

// the kind of place of a microhabitat (foraging_places, spawning_places)
static PlaceKind place_kind(MicrohabitatKind kind)
{
    return kind == MicrohabitatKind_surface   ? PlaceKind_surface
           : kind == MicrohabitatKind_retreat ? PlaceKind_retreat
                                              : PlaceKind_water;
}

// The food density of the hour where the animal is: that of the place in the conditions
// (hourly), else the environment condition of the kind of place, else deb_X.
static f64 food_density(const Parameters *p, const Conditions *c, MicrohabitatKind kind)
{
    if (!isnan(c->deb_X))
        return c->deb_X;
    const f64 place = kind == MicrohabitatKind_surface   ? p->deb_X_surface
                      : kind == MicrohabitatKind_retreat ? p->deb_X_retreat
                                                         : p->deb_X_water;
    return place >= 0.0 ? place : p->deb_X;
}

// Whether the animal forages: born (an embryo does not feed), in a kind of place where it
// can (foraging_places), within its voluntary temperatures and above its voluntary minimum
// hydration, and not satiated.
static bool forages(const Parameters *p, const ModelOptions *o, bool born, MicrohabitatKind kind,
                    f64 temperature_core_C, f64 hydration, bool satiated)
{
    const bool can = has(&o->foraging_places, place_kind(kind));
    return born && can && !satiated && temperature_core_C >= p->temperature_voluntary_min_C &&
           temperature_core_C <= p->temperature_voluntary_max_C && hydration >= p->hydration_voluntary_min;
}

// The metabolism of the energy budget for an animal (BodyInputs, core/animal.h)
// from the rates of the budget at T_ref (per physiological day): heat, oxygen (as the
// metabolic heat it supports, 20.1 J/ml O2 at 22414 ml/mol) and the water (g) of the food
// processed (wet less dry), of metabolism, of faeces and of urine. The water of the food
// becomes body water when the food is processed, as in NicheMapR's DEB model: until then it is in the
// stomach, whose wet mass is part of the standard mass.
static void use_energy_budget_rates(const Parameters *p, const EnergyBudget *budget, const DebStep *rates,
                                    BodyInputs *inputs)
{
    const MassBalance &m = budget->mass_balance;
    const f64 oxygen_W = -rates->mass.oxygen_mol * millilitres_per_mol_gas * 20.1;
    const f64 food_dry_g = -rates->mass.food_mol * m.molar_mass_food;
    const f64 faeces_dry_g = rates->mass.faeces_mol * m.molar_mass_faeces;
    const f64 urine_dry_g = rates->mass.nitrogen_waste_mol * m.molar_mass_nitrogen_waste;
    const f64 water_g = food_dry_g * (1.0 / p->deb_d_X - 1.0) + rates->mass.water_mol * grams_per_mol_water -
                        faeces_dry_g * p->deb_faeces_water / (1.0 - p->deb_faeces_water) -
                        urine_dry_g * p->deb_urine_water / (1.0 - p->deb_urine_water);
    // the respiratory quotient of the budget, CO2 produced / O2 consumed (the parameter when
    // no oxygen is consumed)
    const f64 quotient = rates->mass.oxygen_mol < 0.0 ? rates->mass.carbon_dioxide_mol / -rates->mass.oxygen_mol
                                                      : p->respiratory_quotient;
    inputs->heat_reference_W = rates->mass.heat_J / seconds_per_day;
    inputs->oxygen_reference_W = oxygen_W / seconds_per_day;
    inputs->water_reference_kg_s = water_g * kilograms_per_gram / seconds_per_day;
    inputs->respiratory_quotient = quotient;
}

// Drinking (physiology/drinking.h): whether any stage or period of a life cycle drinks,
// and drinks at a rate (then the water drunk is one more state of the integration).
static bool drinks(const LifeCycle *cycle, bool at_rate_only)
{
    for (u64 i = 0; i < parameter_set_count(cycle); ++i)
    {
        const std::string &how = parameter_set(cycle, i)->drinking;
        if (at_rate_only ? how == drinking_names[Drinking_rate] : how != drinking_names[Drinking_none])
            return true;
    }
    return false;
}

// the vector of a column of the table when every row gives it (else empty)
static std::vector<f64> table_column(const EnvironmentTable *table, f64 Conditions::*member, bool every_row)
{
    std::vector<f64> values;
    bool any = false;
    for (u64 i = 0; i < table->rows.size(); ++i)
    {
        const f64 value = table->rows[i].*member;
        if (isnan(value) && every_row)
            return {};
        any = any || !isnan(value);
        values.push_back(value);
    }
    return any ? values : std::vector<f64>{};
}

// The water to drink of every row of a table (its usual place: the surface by the patterns
// of drinking_water, the water 1, a retreat 0), the ground being the substrate.
static std::vector<f64> table_drinking_water(const Parameters *p, const EnvironmentTable *table)
{
    const MicrohabitatKind kind = microhabitat_kind(p->microhabitat.c_str());
    if (kind != MicrohabitatKind_surface)
        return std::vector<f64>(table->rows.size(), kind == MicrohabitatKind_water ? 1.0 : 0.0);
    DrinkingWeather w = {};
    w.time_s = table->times;
    w.rainfall_mm = table_column(table, &Conditions::rainfall_mm, true);
    w.dew_mm_h = table_column(table, &Conditions::dew_mm_h, true);
    w.temperature_ground_C = table_column(table, &Conditions::temperature_substrate_C, true);
    w.temperature_air_C = table_column(table, &Conditions::temperature_air_C, true);
    w.humidity_air_percent = table_column(table, &Conditions::humidity_air_percent, true);
    w.available = table_column(table, &Conditions::drinking_water_available, false);
    const ModelOptions o = resolve_options(p);
    return drinking_water_by_hour(p, &o, &w);
}

// The water to drink at the surface of every hour of a microclimate (the ground: the soil
// surface under minimum shade).
static std::vector<f64> surface_drinking_water(const Parameters *p, const Microclimate *m)
{
    DrinkingWeather w = {};
    for (u64 i = 0; i < climate_hours(m); ++i)
        w.time_s.push_back((f64)i * 3600.0);
    w.rainfall_mm = m->rainfall_mm;
    w.dew_mm_h = m->dew_mm_h;
    const NodeTable &ground = m->open_soil.temperature_C;
    if (ground.nodes > 0) // the surface node
        w.temperature_ground_C.assign(ground.values.begin(), ground.values.begin() + ground.hours);
    w.temperature_air_C = m->open.temperature_air_C;
    w.humidity_air_percent = m->open.humidity_air_percent;
    w.available = m->drinking_water_available;
    const ModelOptions o = resolve_options(p);
    return drinking_water_by_hour(p, &o, &w);
}

// The animals of a life cycle (life_cycle.h), built once: one animal (with a microclimate,
// with the rules of its behaviour) per distinct parameter set, and the set of the current
// hour. A life cycle that does not change has one animal. What the body brings to an
// evaluation (BodyInputs: the metabolism of the energy budget, drinking) and what behaviour
// carries from hour to hour (BehaviourMemory) belong to the run, not to an animal: the
// budget is one for the whole cycle, so a new stage starts with its rates, and with the
// hydration target (recovering) and the counts of the run so far.
struct LifeAnimal
{
    Animal animal;
    BehaviourRules rules; // with a microclimate (has_behaviour)
    bool has_behaviour;
};
struct LifeAnimals
{
    const LifeCycle *cycle;
    bool changes;
    std::vector<u64> animal_of_set; // per parameter set
    // made once, when the run starts, and never added to: the animal of the hour is a
    // pointer into it
    std::vector<LifeAnimal> animals;
    std::vector<const Parameters *> parameters; // per animal
    u64 current, set;                           // the animal and the parameter set of the hour
};

// The standard mass of the body (g): the wet mass of the energy budget, or for an embryo
// carried by its mother (viviparous) the mother's, standard_mass_g of her parameters p.
static f64 body_standard_mass_g(const Parameters *p, const EnergyBudget *budget, const DebState *s)
{
    return carried_by_mother(budget, s) ? p->standard_mass_g : masses(budget, s).total_g;
}

// An egg (an embryo of an oviparous species) stays at its usual place: behaviour does not
// move it, as it does not feed.
static bool egg_stays_put(const EnergyBudget *budget, const DebState *s)
{
    return budget && life_stage_index(budget, s) == 0 && !viviparous(budget);
}

// the behaviour rules of an animal of the life cycle, or null without a microclimate
static const BehaviourRules *behaviour_of(const LifeAnimal *animal)
{
    return animal->has_behaviour ? &animal->rules : nullptr;
}

// the set of an hour; true when the animal changed
static bool select_animal(LifeAnimals *life, u64 hour, const EnergyBudget *budget, const DebState *state)
{
    life->set = select_set(life->cycle, hour, budget, state);
    const u64 next = life->animal_of_set[life->set];
    if (next == life->current)
        return false;
    life->current = next;
    return true;
}

static LifeAnimals make_life_animals(const LifeCycle *cycle, const PlaceConditions *places, const EnergyBudget *budget,
                                     const DebState *state)
{
    LifeAnimals life = {};
    life.cycle = cycle;
    life.changes = changes(cycle);
    life.animals.reserve(parameter_set_count(cycle));
    for (u64 i = 0; i < parameter_set_count(cycle); ++i)
    {
        u64 same = life.animals.size();
        for (u64 j = 0; j < i && life.changes; ++j)
        {
            if (first_difference(parameter_set(cycle, i), parameter_set(cycle, j), every).empty())
            {
                same = life.animal_of_set[j];
                break;
            }
        }
        if (!life.changes && i > 0)
            same = 0;
        life.animal_of_set.push_back(same);
        if (same < life.animals.size())
            continue;
        const Parameters &p = *parameter_set(cycle, i);
        life.animals.push_back({});
        LifeAnimal &one = life.animals.back();
        one.animal = make_animal(&p, budget ? body_standard_mass_g(&p, budget, state) : p.standard_mass_g);
        if (failed())
            return {};
        one.has_behaviour = places != nullptr;
        if (places)
            one.rules = make_behaviour_rules(&p, &one.animal, places);
        life.parameters.push_back(&p);
    }
    select_animal(&life, 0, budget, state);
    return life;
}

// the outputs of the hour: stage and period
static LifeOutput life_output(const LifeAnimals *life, const EnergyBudget *budget, const DebState *state)
{
    const bool stages = budget != nullptr && life->changes;
    return LifeOutput{stages, !life->cycle->periods.empty(),
                      stages ? (f64)life_stage(budget, state) + 1.0 : missing_value,
                      life->set >= Stage_count ? (f64)(life->set - Stage_count + 1) : 0.0};
}

// The environment of a transient run: a table, or the places of a microclimate among
// which behaviour chooses every hour.
struct RunEnvironment
{
    const EnvironmentTable *table;
    const PlaceConditions *places;
};

// A transient run of one animal (with its life cycle), as data: what it is, and everything
// that changes from one time to the next. The functions below advance it, and
// run_transient() calls them in order. (Several animals in one environment would be several
// of these, advanced together from knot to knot.)
struct TransientRun
{
    // what is run: the settings and the energy budget are those of every stage and period
    const Parameters *settings;
    RunEnvironment environment;
    // the energy budget (deb) sets the standard mass, which grows, the metabolism and the stage;
    // budget points at energy_budget with the DEB model, and is null without
    EnergyBudget energy_budget;
    EnergyBudget *budget;
    DebState deb_state;
    // the animals of the life cycle, and that of the hour (its stage or period) with its parameters
    LifeAnimals life;
    Animal *animal;
    const BehaviourRules *behaviour; // with behaviour
    const Parameters *parameters;
    s64 animal_changes;
    // the times: the knots (the input times, hours of a microclimate), and every time the
    // integration must reach (knots and outputs)
    std::vector<f64> knots;
    f64 start;
    IntegrationTargets targets;
    // where the animal is (without behaviour, its usual place) and since when on its soil
    Place place;
    // the rows of the places evaluated last (microhabitats.h), for the integration and behaviour
    PlaceRows place_rows;
    f64 contact_start;
    // the integration: the layout of the state, the start of each skin balance and the
    // integrator (whose derivatives read this run)
    StateLayout layout;
    SkinGuess skin_guess;
    OdeIntegrator integrator;
    // what the body brings to an evaluation, whichever the animal of the hour: the metabolism
    // of the energy budget (plan_energy_budget()) and whether it drinks (plan_drinking())
    BodyInputs inputs;
    // with behaviour, what it carries from hour to hour, whichever the animal of the hour
    BehaviourMemory memory;
    // the energy budget over the last hour (for the outputs) and for the coming one
    DebStep deb_step;
    f64 deb_seconds, deb_time;
    bool foraging;         // in the hour that ends at the next knot
    f64 food_f;            // and the scaled functional response there
    f64 deb_temperature_C; // and the body temperature at its start (kappa(T), romoli)
    // drinking: whether any stage drinks, thirsty in the coming hour, and the water of refills
    bool drinking, thirsty;
    s64 refills;
    f64 refill_kg;
    // events: lethal dehydration (rehydrate or stop) and full hydration
    bool rehydrate;
    s32 events;
    s64 full_events;
    f64 rehydration_water_kg;
    std::vector<f64> event_times;
    // behaviour: the hours in each kind of place, and on a dry pond's bed
    f64 hours_surface, hours_retreat, hours_water, hours_active, hours_dry_bed, hours_waiting_ice;
    bool has_output; // and the time of the last row written, last_output_s
    f64 last_output_s;
    bool on_dry_bed;
    s64 place_changes;
    // how it ended, and the outputs
    bool stopped;
    f64 stop_time;
    std::string stop_reason;
    NodeColumns nodes;
    SimulationResult out;
};

// the conditions where the animal is at time t, and the time since it came onto its soil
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

// the derivatives of the animal of the hour, where it is (data: the TransientRun)
static void transient_rates(void *data, f64 t, const std::vector<f64> *y, std::vector<f64> *dydt)
{
    TimeBlock("derivatives");
    TransientRun *run = (TransientRun *)data;
    const Conditions c = conditions_now(run, t);
    dydt->resize(y->size());
    derivatives(run->animal, &run->inputs, &run->layout, &c, contact_time(run, &c, t), y->data(), &run->place.posture,
                dydt->data(), &run->skin_guess);
}
// the events: lethal dehydration, where m / W - hydration_lethal crosses zero, and full
// hydration: the body cannot hold more water than its standard mass. Drinking and
// urination switch there, and a long step could carry the body past it, so where
// 1 - m / W crosses a little below zero the step stops (located as lethal dehydration)
// and the body is set to full hydration, m = W
static f64 lethal_or_full(void *data, const std::vector<f64> *y)
{
    const TransientRun *run = (const TransientRun *)data;
    const f64 overfull = 1.0e-9;
    const f64 hydration = (*y)[run->layout.body_mass] / run->animal->standard_mass_kg;
    return minimum(hydration - run->parameters->hydration_lethal, 1.0 + overfull - hydration);
}

// the water drunk since the start (g), at a rate and in refills
static f64 drunk_g(const TransientRun *run, const std::vector<f64> *y)
{
    return 1000.0 * ((run->layout.drinking >= 0 ? (*y)[run->layout.drinking] : 0.0) + run->refill_kg);
}

// one output row at time t of the state y
static void record_output(TransientRun *run, f64 t, const std::vector<f64> *y)
{
    TimeBlock("output row");
    run->has_output = true;
    run->last_output_s = t;
    const StateLayout &l = run->layout;
    const Conditions c = conditions_now(run, t);
    const BodyNodes nodes = nodes_in(run->animal, &l, y->data());
    const Fluxes f = fluxes(run->animal, &run->inputs, &c, contact_time(run, &c, t), (*y)[l.temperature_core],
                            (*y)[l.body_mass], &run->place.posture, true, nullptr, &nodes);
    const f64 standard_mass_g = run->animal->standard_mass_kg / kilograms_per_gram;
    const DebOutput deb = {run->budget, &run->deb_state, &run->deb_step, run->deb_seconds, run->foraging};
    const DebOutput *with_deb = run->budget ? &deb : nullptr;
    const LifeOutput where_in_life = life_output(&run->life, run->budget, &run->deb_state);
    const DrinkingOutput drank = {drunk_g(run, y)};
    const DrinkingOutput *with_drinking = run->drinking ? &drank : nullptr;
    if (!run->behaviour)
    {
        flux_row(&run->out, t, standard_mass_g, &f, &c, y, run->events, run->rehydration_water_kg * 1000.0, nullptr,
                 with_deb, &where_in_life, with_drinking, &run->nodes);
        return;
    }
    const BehaviourOutput where = {
        &run->place, retreat_depth_cm(run->environment.places->climate, &run->place),
        is_active(run->behaviour, run->animal, &run->place, (*y)[l.temperature_core], (*y)[l.body_mass])};
    flux_row(&run->out, t, standard_mass_g, &f, &c, y, run->events, run->rehydration_water_kg * 1000.0, &where,
             with_deb, &where_in_life, with_drinking, &run->nodes);
}

static void stop_run(TransientRun *run, f64 t, const char *reason)
{
    if (!(run->has_output && run->last_output_s == t)) // not twice at a target that is an output time
        record_output(run, t, &run->integrator.state);
    run->stopped = true;
    run->stop_time = t;
    run->stop_reason = reason;
}

// At an event of the integration. Full hydration: the body is set to its standard mass.
// Lethal dehydration: rehydrate and continue, or stop the run with a last output at the
// event. Returns whether the run goes on.
static bool continue_after_event(TransientRun *run)
{
    const f64 t = run->integrator.time;
    const f64 standard_mass_kg = run->animal->standard_mass_kg;
    std::vector<f64> y = run->integrator.state;
    if (y[run->layout.body_mass] > standard_mass_kg)
    { // full hydration
        y[run->layout.body_mass] = standard_mass_kg;
        ++run->full_events;
        set_state(&run->integrator, &y);
        return true;
    }
    if (!run->rehydrate)
    {
        stop_run(run, t, "lethal dehydration");
        return false;
    }
    ++run->events;
    run->event_times.push_back(t);
    run->rehydration_water_kg += standard_mass_kg - y[run->layout.body_mass];
    y[run->layout.body_mass] = standard_mass_kg;
    set_state(&run->integrator, &y);
    return true;
}

// Integrates to time t, through the events on the way. Returns whether the run goes on.
static bool advance_to(TransientRun *run, f64 t)
{
    while (advance_to(&run->integrator, t) == IntegrationOutcome_event)
    {
        if (!continue_after_event(run))
            return false;
    }
    return !failed(); // the integration can fail (a step below the minimum)
}

// with the DEB stomach, whether the animal is satiated (it does not forage)
static bool satiated(const TransientRun *run)
{
    const Parameters &p = *run->settings;
    if (!run->budget || !p.deb_gut)
        return false;
    const DebState &s = run->deb_state;
    const f64 volume = s.length_cm * s.length_cm * s.length_cm;
    return s.stomach_J >= p.deb_stomach_satiation * p.deb_E_sm * volume;
}

// Behaviour, at the start of every hour (knot): the place of the coming hour. An animal in
// the water when the pond is dry dies (stop) or waits on the dry bed until the water
// returns. Returns whether the run goes on.
static bool choose_place(TransientRun *run, u64 knot)
{
    if (!run->behaviour || knot + 1 >= run->knots.size())
        return true;
    const StateLayout &l = run->layout;
    const BehaviourRules &rules = *run->behaviour;
    const Microclimate &climate = *run->environment.places->climate;
    run->memory.satiated = satiated(run);
    const std::vector<f64> &y = run->integrator.state;
    const f64 t = run->knots[knot], hours = (run->knots[knot + 1] - t) / 3600.0;
    const BodyNodes nodes = nodes_in(run->animal, &l, y.data());
    Place next = egg_stays_put(run->budget, &run->deb_state)
                     ? rules.default_place
                     : choose_place(&rules, &run->memory, run->animal, &run->inputs, run->environment.places,
                                    &run->place_rows, knot, t, run->knots[knot + 1], y[l.temperature_core],
                                    y[l.body_mass], &run->place, t - run->contact_start, &nodes);
    const bool dry = !climate_water_present(&climate, knot);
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
    // an animal elsewhere does not enter a pond under ice (enters_water_under_ice): it stays
    // where it is until the ice melts
    if (blocked_by_ice(run->animal, &climate, knot, &run->place, &next))
        next = run->place;
    if (blocked_by_ice(run->animal, &climate, knot, &next, &rules.default_place))
        run->hours_waiting_ice += hours; // its usual place is the water
    *hours_by_kind(next.microhabitat.kind, &run->hours_surface, &run->hours_retreat, &run->hours_water) += hours;
    if (is_active(&rules, run->animal, &next, y[l.temperature_core], y[l.body_mass]))
        run->hours_active += hours;
    if (same_place(&next, &run->place))
        return true;
    if (!same_soil(&next, &run->place))
        run->contact_start = t;
    run->place = next;
    ++run->place_changes;
    set_state(&run->integrator, &y); // the derivatives change with the place,
    restart_step(&run->integrator);  // and so may the time scale
    return true;
}

// The energy budget, every hour (knot): the budget advances by the physiological time of
// the hour (the integrated c_T), with the foraging decided at its start; a clutch ready is
// laid if the body temperature is in the voluntary range; the standard mass becomes the
// new wet mass (the hydration m / W is kept); an animal whose reserve density fell below
// 0.1 dies of starvation, and with deb_ageing_death = median an animal whose survival fell
// below 0.5 dies of ageing. Returns whether the run goes on.
static bool update_energy_budget(TransientRun *run, f64 t)
{
    const StateLayout &l = run->layout;
    const Parameters &q = *run->parameters;
    std::vector<f64> y = run->integrator.state;
    run->deb_seconds = t - run->deb_time;
    // the breeding season of the hour (deb/reproduction.h), from its day and the body
    // temperature at its start
    update_breeding_season(&run->budget->reproduction, &run->deb_state, conditions_now(run, run->deb_time).day_of_year,
                           run->settings->latitude_deg, run->deb_temperature_C, run->deb_seconds / 3600.0);
    run->deb_step = advance(run->budget, &run->deb_state, y[l.deb_time], run->foraging,
                            y[l.deb_time] / maximum(run->deb_seconds / seconds_per_day, 1.0e-30), run->food_f,
                            run->deb_temperature_C);
    run->deb_time = t;
    const f64 core = y[l.temperature_core];
    // a clutch is laid (viviparous: the young are born) where the animal can spawn
    // (spawning_places), in its voluntary temperatures
    const MicrohabitatKind where =
        run->behaviour ? run->place.microhabitat.kind : microhabitat_kind(q.microhabitat.c_str());
    if (core >= q.temperature_voluntary_min_C && core <= q.temperature_voluntary_max_C &&
        has(&run->animal->options.spawning_places, place_kind(where)))
    {
        spawn(run->budget, &run->deb_state);
    }
    const f64 standard_mass_kg = body_standard_mass_g(&q, run->budget, &run->deb_state) * kilograms_per_gram;
    y[l.body_mass] *= standard_mass_kg / run->animal->standard_mass_kg;
    set_standard_mass(run->animal, standard_mass_kg / kilograms_per_gram);
    y[l.deb_time] = 0.0;
    set_state(&run->integrator, &y);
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

// For the coming hour: whether the animal forages (forages(): where it is, its temperature
// and hydration, satiation), the food where it is, and the metabolic heat and oxygen
// consumption at T_ref from the rates of the budget.
static void plan_energy_budget(TransientRun *run)
{
    const StateLayout &l = run->layout;
    const Parameters &q = *run->parameters;
    const std::vector<f64> &y = run->integrator.state;
    const f64 core = y[l.temperature_core];
    // where the animal is: its place (behaviour) or the microhabitat of the parameters
    const MicrohabitatKind kind =
        run->behaviour ? run->place.microhabitat.kind : microhabitat_kind(q.microhabitat.c_str());
    const bool born = life_stage_index(run->budget, &run->deb_state) >= 1;
    run->foraging = forages(&q, &run->animal->options, born, kind, core, y[l.body_mass] / run->animal->standard_mass_kg,
                            satiated(run));
    // the food of the hour where the animal is: f = deb_f X / (X + K)
    const Conditions now = conditions_now(run, run->integrator.time);
    run->food_f = functional_response(&q, food_density(&q, &now, kind));
    run->deb_temperature_C = core;
    run->inputs.carried = carried_by_mother(run->budget, &run->deb_state);
    const DebStep rates = rates_at(run->budget, &run->deb_state, run->foraging, run->food_f, core);
    use_energy_budget_rates(run->settings, run->budget, &rates, &run->inputs);
    set_state(&run->integrator, &y); // the derivatives changed
}

// At a knot: the animal of the hour (its stage, set by the energy budget, or its period).
// When it changes, the new animal has the same hydration m / W (with the budget's standard
// mass) and the behaviour memory of the run goes on.
static void change_animal(TransientRun *run, u64 knot)
{
    if (!run->life.changes || !select_animal(&run->life, knot, run->budget, &run->deb_state))
        return;
    const StateLayout &l = run->layout;
    std::vector<f64> y = run->integrator.state;
    const f64 hydration = y[l.body_mass] / run->animal->standard_mass_kg;
    LifeAnimal &next = run->life.animals[run->life.current];
    if (run->budget)
    {
        set_standard_mass(&next.animal,
                          body_standard_mass_g(run->life.parameters[run->life.current], run->budget, &run->deb_state));
    }
    // a node the last stage did not have starts at the core temperature
    if (l.shell >= 0 && next.animal.has_shell && !run->animal->has_shell)
        y[l.shell] = y[l.temperature_core];
    if (l.limbs >= 0 && next.animal.has_limbs && !run->animal->has_limbs)
        y[l.limbs] = y[l.temperature_core];
    y[l.body_mass] = hydration * next.animal.standard_mass_kg;
    // the posture of the new animal: with behaviour, the same orientation and body state
    // (by name); without, its own usual posture
    run->place.posture =
        run->behaviour ? posture_like(&next.animal, &run->place.posture, run->animal) : next.animal.default_posture;
    run->animal = &next.animal;
    run->behaviour = behaviour_of(&next);
    run->parameters = run->life.parameters[run->life.current];
    ++run->animal_changes;
    set_state(&run->integrator, &y);
    restart_step(&run->integrator);
}

// Drinking, at every hour (knot): before the choice of place, whether the animal is
// thirsty (drinking_thirsty()) and so drinks in the coming hour at a rate (the predictions
// of the choice then include it).
static void plan_drinking(TransientRun *run)
{
    if (!run->drinking)
        return;
    const StateLayout &l = run->layout;
    std::vector<f64> y = run->integrator.state;
    const Drinking how = run->animal->options.drinking;
    run->thirsty =
        how != Drinking_none && drinking_thirsty(run->parameters, run->thirsty,
                                                 y[l.body_mass] / run->animal->standard_mass_kg, y[l.temperature_core]);
    const bool at_rate = run->thirsty && how == Drinking_rate;
    if (at_rate == run->inputs.drinking)
        return;
    run->inputs.drinking = at_rate;
    set_state(&run->integrator, &y); // the derivatives changed
}

// After the choice of place, a thirsty animal that refills drinks a fraction a of its
// deficit at once where it is: m -> m + a (W - m).
static void refill(TransientRun *run, f64 t)
{
    if (!run->drinking || !run->thirsty || run->animal->options.drinking != Drinking_refill)
        return;
    const StateLayout &l = run->layout;
    const f64 available = conditions_now(run, t).drinking_water_available;
    std::vector<f64> y = run->integrator.state;
    const f64 deficit = maximum(run->animal->standard_mass_kg - y[l.body_mass], 0.0);
    const f64 drunk = available > 0.0 ? available * deficit : 0.0;
    if (!(drunk > 0.0))
        return;
    y[l.body_mass] += drunk;
    run->refill_kg += drunk;
    ++run->refills;
    set_state(&run->integrator, &y);
    restart_step(&run->integrator);
}

// the knot at a target time (or -1)
static s64 knot_of(const TransientRun *run, f64 t)
{
    const f64 tolerance = run->targets.time_tolerance;
    const u64 next = first_not_below(run->knots.data(), run->knots.size(), t - tolerance);
    if (next == run->knots.size() || fabs(run->knots[next] - t) >= tolerance)
        return -1;
    return (s64)next;
}

// The run at its start: the animal of the first hour, the times, the state and the
// integrator. Made in place, in the frame of run_transient that the run lives in: the
// integrator keeps the address of the run (its derivatives' data), so the run never moves.
static void start_transient(TransientRun *started, const LifeCycle *cycle, RunEnvironment environment)
{
    TransientRun &run = *started;
    run.food_f = 1.0;
    run.stop_reason = "none";
    run.skin_guess = no_skin_guess;
    run.inputs = default_body_inputs();
    run.deb_state = default_deb_state();
    const Parameters &p = cycle->stages[0];
    run.settings = &p;
    run.environment = environment;
    if (p.deb)
    {
        run.energy_budget = make_energy_budget(&p);
        run.budget = &run.energy_budget;
        if (failed())
            return;
        run.deb_state = initial_state(run.budget);
    }
    run.life = make_life_animals(cycle, environment.places, run.budget, &run.deb_state);
    if (failed())
        return;
    run.inputs.budget = run.budget;
    LifeAnimal &first_animal = run.life.animals[run.life.current];
    run.animal = &first_animal.animal;
    run.behaviour = behaviour_of(&first_animal);
    run.parameters = run.life.parameters[run.life.current];
    run.knots = run.behaviour ? environment.places->times : environment.table->times;
    run.start = run.knots.front();
    const f64 end = run.knots.back();
    std::vector<f64> output_times;
    if (p.output_interval_s > 0.0)
    {
        for (f64 t = run.start; t < end - 1e-9; t += p.output_interval_s)
            output_times.push_back(t);
        output_times.push_back(end);
    }
    else
    {
        output_times = run.knots;
    }
    // where the animal is (always the posture of the parameters without behaviour)
    run.place = run.behaviour ? run.behaviour->default_place : Place{};
    if (!run.behaviour)
        run.place.posture = run.animal->default_posture;
    run.contact_start = run.start;
    // the state: with the energy budget, drinking at a rate, and a shell or limbs in any
    // stage, one more state each. T_c(0) = temperature_initial_C (-999: the first air
    // temperature), m(0) = hydration_initial W, the shell and limbs at T_c(0), and no water
    // exchanged yet
    run.drinking = drinks(cycle, false);
    run.nodes = node_columns(cycle);
    run.layout = state_layout(run.budget != nullptr, drinks(cycle, true), run.nodes.shell, run.nodes.limbs);
    const StateLayout &l = run.layout;
    std::vector<f64> state(l.size, 0.0);
    const Conditions first = conditions_now(&run, run.start);
    state[l.temperature_core] = p.temperature_initial_C <= -998.0 ? first.temperature_air_C : p.temperature_initial_C;
    state[l.body_mass] = p.hydration_initial * run.animal->standard_mass_kg;
    if (l.shell >= 0)
        state[l.shell] = state[l.temperature_core];
    if (l.limbs >= 0)
        state[l.limbs] = state[l.temperature_core];

    SolverOptions options = default_solver_options();
    options.method = run.animal->options.solver;
    // the states the rates depend on: the temperatures and the body mass (the others are
    // totals since the start)
    options.coupled_states = {(u64)l.temperature_core, (u64)l.body_mass};
    if (l.shell >= 0)
        options.coupled_states.push_back((u64)l.shell);
    if (l.limbs >= 0)
        options.coupled_states.push_back((u64)l.limbs);
    // the integrator's settings: a step or a tolerance of zero or less has no meaning (a zero step
    // would never reach the end of the run)
    const NamedValue settings[] = {{"solver_step_max_s", p.solver_step_max_s},
                                   {"solver_tolerance", p.solver_tolerance},
                                   {"solver_tolerance_C", p.solver_tolerance_C},
                                   {"solver_tolerance_water", p.solver_tolerance_water}};
    for (const NamedValue &setting : settings)
    {
        if (!(setting.value > 0.0))
        {
            fail("%s must be positive", setting.name);
            return;
        }
    }
    options.maximum_step = p.solver_step_max_s;
    // the temperatures: solver_tolerance (relative) and solver_tolerance_C (absolute); the
    // body mass, the water totals since the start and the
    // physiological time: solver_tolerance_water (relative, and absolute as a fraction of the
    // standard mass: the totals start at 0, where a relative tolerance alone would ask for
    // every digit).
    options.relative_tolerance.assign(l.size, p.solver_tolerance_water);
    options.absolute_tolerance.assign(l.size, p.solver_tolerance_water * run.animal->standard_mass_kg);
    if (run.budget)
        options.absolute_tolerance[l.deb_time] = 1.0e-8; // d
    for (s64 node : {l.temperature_core, l.shell, l.limbs})
    {
        if (node < 0)
            continue;
        options.relative_tolerance[node] = p.solver_tolerance;
        options.absolute_tolerance[node] = p.solver_tolerance_C;
    }

    run.deb_time = run.start;
    run.deb_temperature_C = state[l.temperature_core];
    const DebOutput deb_output = {run.budget, &run.deb_state, &run.deb_step, 0.0, false};
    const LifeOutput first_life = life_output(&run.life, run.budget, &run.deb_state);
    run.out.columns = flux_column_names(run.behaviour != nullptr, run.budget ? &deb_output : nullptr, &first_life,
                                        run.drinking, &run.nodes);
    // the rows go into one buffer, sized for one row per output time
    run.out.values.reserve((output_times.size() + 1) * run.out.columns.size());
    // "rehydrate": at lethal dehydration the body mass is reset to the standard mass and
    // the run continues; the events and the water added are reported
    run.rehydrate = choose("on_lethal_dehydration", p.on_lethal_dehydration.c_str(), on_lethal_dehydration_names,
                           OnLethalDehydration_count, "") == OnLethalDehydration_rehydrate;
    if (failed())
        return;
    run.targets = integration_targets(output_times, &run.knots, run.start);
    options.time_tolerance = run.targets.time_tolerance;
    run.integrator = make_ode_integrator(transient_rates, lethal_or_full, &run, &state, run.start, &options);
}

// At the start (the animal can start below the lethal hydration, an event at once): the
// plans of the first hour, its first output and its first place. Returns whether the run
// goes on.
static bool begin_transient(TransientRun *run)
{
    if (!advance_to(run, run->start))
        return false;
    if (run->budget)
        plan_energy_budget(run);
    if (run->targets.start_is_output)
        record_output(run, run->start, &run->integrator.state);
    plan_drinking(run);
    if (!choose_place(run, 0))
        return false;
    refill(run, run->start);
    if (run->budget)
        plan_energy_budget(run);
    return !failed(); // the steps above leave zero values after an error, checked once here
}

// After the integration reached target i: an output if it is an output time, and at a
// knot (an hour) everything that happens there, in order. Returns whether the run goes on.
static bool at_target(TransientRun *run, u64 i)
{
    const f64 t = run->targets.times[i];
    const bool hourly = run->behaviour || run->budget || run->life.changes || run->drinking;
    const s64 knot = hourly ? knot_of(run, t) : -1;
    if (run->budget && knot >= 0 && !update_energy_budget(run, t))
        return false;
    if (run->targets.is_output[i])
        record_output(run, t, &run->integrator.state);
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

// The run information: how it ended, what the integrator did, and what the run counted.
static void finish_transient(TransientRun *run, SimulationResult *out)
{
    const OdeIntegrator &integrator = run->integrator;
    std::string times; // as a stream writes them, %g
    for (u64 i = 0; i < run->event_times.size(); ++i)
    {
        char time[32];
        snprintf(time, sizeof(time), "%s%g", i ? ";" : "", run->event_times[i]);
        times += time;
    }
    out->columns.swap(run->out.columns);
    out->values.swap(run->out.values);
    out->stopped_early = run->stopped;
    out->stop_time_s = run->stopped ? run->stop_time : 0.0;
    out->stop_reason = run->stop_reason;
    out->info = {{"mode", "transient"},
                 {"stopped_early", run->stopped ? "true" : "false"},
                 {"stop_time_s", run->stopped ? number_text(run->stop_time) : "NA"},
                 {"stop_reason", out->stop_reason},
                 {"rehydration_events", integer_text(run->events)},
                 {"rehydration_g", number_text(run->rehydration_water_kg * 1000.0)},
                 {"rehydration_times_s", times},
                 {"steps_accepted", integer_text(integrator.accepted_steps)},
                 {"steps_rejected", integer_text(integrator.rejected_steps)},
                 {"evaluations", integer_text(integrator.evaluations)},
                 {"full_hydration_events", integer_text(run->full_events)},
                 {"steps_rosenbrock", integer_text(integrator.rosenbrock_steps)}};
    if (run->life.changes)
        out->info.push_back({"animal_changes", integer_text(run->animal_changes)});
    if (run->drinking)
    {
        out->info.push_back({"drinking_g", number_text(drunk_g(run, &integrator.state))});
        out->info.push_back({"drinking_refills", integer_text(run->refills)});
    }
    if (run->budget)
    {
        out->info.push_back({"deb_E_0", number_text(run->budget->egg_reserve_J)});
        out->info.push_back({"deb_eggs", number_text(run->deb_state.eggs)});
        out->info.push_back({"deb_clutches", number_text(run->deb_state.clutches)});
        if (continuous_reproduction(run->budget))
        {
            out->info.push_back({"deb_reproduction_released_J", number_text(run->deb_state.reproduction_released_J)});
        }
    }
    if (run->behaviour)
    {
        out->info.push_back({"hours_surface", number_text(run->hours_surface)});
        out->info.push_back({"hours_retreat", number_text(run->hours_retreat)});
        out->info.push_back({"hours_water", number_text(run->hours_water)});
        out->info.push_back({"hours_active", number_text(run->hours_active)});
        out->info.push_back({"place_changes", integer_text(run->place_changes)});
        out->info.push_back({"predictions", integer_text(run->memory.predictions)});
        if (climate_has_water(run->environment.places->climate))
        {
            out->info.push_back({"hours_dry_bed", number_text(run->hours_dry_bed)});
        }
        if (!run->environment.places->climate->water_ice_m.empty())
            out->info.push_back({"hours_waiting_ice", number_text(run->hours_waiting_ice)});
    }
}

// A transient run: from its start, through every target time, to its information.
static void run_transient(const LifeCycle *cycle, RunEnvironment environment, SimulationResult *out)
{
    TimeBlock("transient run");
    TransientRun run = {};
    start_transient(&run, cycle, environment);
    if (failed())
        return;
    bool running = begin_transient(&run);
    if (failed())
        return;
    for (u64 i = 0; running && !failed() && i < run.targets.times.size(); ++i)
        running = advance_to(&run, run.targets.times[i]) && at_target(&run, i);
    if (failed())
    {
        add_to_error(" (transient run, at t = %.10g s)", run.integrator.time);
        return;
    }
    finish_transient(&run, out);
}

// the columns of mode given without the weather: the time, the body temperature, the mass and
// metabolism at the food food_f, and the energy budget
static void budget_columns(const DebOutput *d, const Conditions *c, f64 food_f, ColumnSink *out)
{
    const f64 correction = temperature_correction(d->budget, c->temperature_core_C);
    add_column(out, "time_s", c->time_s);
    add_column(out, "temperature_core_C", c->temperature_core_C);
    add_column(out, "temperature_correction", correction);
    add_column(out, "standard_mass_g", masses(d->budget, d->state).total_g);
    add_column(out, "metabolism_W",
               rates_at(d->budget, d->state, d->foraging, food_f, c->temperature_core_C).mass.heat_J / seconds_per_day *
                   correction);
    deb_columns(d, out);
}

// Mode given: the body temperature of every row is given (temperature_core_C), for example
// measured. With the weather columns, the heat and water fluxes of each row at that
// temperature (at the hydration of the row, or hydration_initial); with the DEB model, the
// energy budget through the rows. Row i's temperature_core_C and foraging (0 or 1) hold
// until row i + 1; the DEB columns of a row are the state at its time and what happened
// over the interval that ended there. At least one of the two is needed.
static void run_given(const Parameters *p, const EnvironmentTable *environment, SimulationResult *out)
{
    const u64 rows = environment->rows.size();
    u64 with_weather = 0;
    for (u64 i = 0; i < rows; ++i)
    {
        const Conditions &c = environment->rows[i];
        if (isnan(c.temperature_core_C))
        {
            fail("mode given needs temperature_core_C in every row");
            return;
        }
        if (c.foraging != 0.0 && c.foraging != 1.0)
        {
            fail("foraging must be 0 (no) or 1 (yes)");
            return;
        }
        if (i > 0 && !(c.time_s > environment->rows[i - 1].time_s))
        {
            fail("time_s must increase");
            return;
        }
        if (!isnan(c.temperature_air_C) && !isnan(c.humidity_air_percent) && !isnan(c.wind_speed_m_s))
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
    EnergyBudget *budget = nullptr; // &energy_budget with the DEB model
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
    Animal *animal = nullptr; // &given_animal, with the weather columns
    // a clutch is laid in the voluntary temperatures and where the animal can spawn (its usual
    // place, of the kinds of spawning_places), as in the other modes
    const ModelOptions spawning_options = resolve_options(p);
    const bool spawns_there =
        has(&spawning_options.spawning_places, place_kind(microhabitat_kind(p->microhabitat.c_str())));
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
    // and the scaled functional response there, of the food of the row (or the parameters)
    const MicrohabitatKind given_place = microhabitat_kind(p->microhabitat.c_str());
    f64 food_f = functional_response(p, food_density(p, &environment->rows[0], given_place));
    const DebOutput deb_output = {budget, &s, &step, 0.0, false};
    // drinking (at a rate, in the fluxes): thirsty at the hydration of the row
    const bool drinking = with_fluxes && p->drinking != drinking_names[Drinking_none];
    const DrinkingOutput drank = {missing_value};
    if (with_fluxes)
    {
        NodeColumns nodes = {};
        add_node_columns(p, &nodes);
        out->columns = flux_column_names(false, budget ? &deb_output : nullptr, nullptr, drinking, &nodes);
    }
    else
    {
        const Conditions no_conditions = {};
        const DebOutput deb_row = {budget, &s, &step, seconds, foraging};
        ColumnSink sink = {&out->columns, nullptr};
        budget_columns(&deb_row, &no_conditions, food_f, &sink);
    }
    const f64 contact_equilibrium = INFINITY;
    bool stopped = false;
    for (u64 i = 0; i < rows && !failed(); ++i) // a row after an error is not computed
    {
        const Conditions &c = environment->rows[i];
        if (i > 0)
        {
            const Conditions &previous = environment->rows[i - 1];
            seconds = c.time_s - previous.time_s;
            foraging = previous.foraging == 1.0;
            food_f = functional_response(p, food_density(p, &previous, given_place));
            if (budget)
            {
                const f64 correction = temperature_correction(budget, previous.temperature_core_C);
                update_breeding_season(&budget->reproduction, &s, previous.day_of_year, p->latitude_deg,
                                       previous.temperature_core_C, seconds / 3600.0);
                step = advance(budget, &s, correction * seconds / seconds_per_day, foraging, correction, food_f,
                               previous.temperature_core_C);
                if (previous.temperature_core_C >= p->temperature_voluntary_min_C &&
                    previous.temperature_core_C <= p->temperature_voluntary_max_C && spawns_there)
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
                const DebStep rates = rates_at(budget, &s, foraging, food_f, c.temperature_core_C);
                use_energy_budget_rates(p, budget, &rates, &inputs);
            }
            else
            {
                const f64 mass = row_or_default(c.standard_mass_g, p->standard_mass_g);
                if (mass * kilograms_per_gram != animal->standard_mass_kg)
                    set_standard_mass(animal, mass);
            }
            const f64 hydration = row_or_default(c.hydration, p->hydration_initial);
            const f64 contact = isnan(c.soil_contact_start_s) ? contact_equilibrium : c.time_s - c.soil_contact_start_s;
            if (drinking)
            {
                inputs.drinking = animal->options.drinking == Drinking_rate &&
                                  drinking_thirsty(p, false, hydration, c.temperature_core_C);
            }
            const Fluxes f =
                fluxes(animal, &inputs, &c, contact, c.temperature_core_C, hydration * animal->standard_mass_kg,
                       &animal->default_posture, true, nullptr, nullptr);
            const DebOutput deb = {budget, &s, &step, seconds, foraging};
            NodeColumns nodes = {};
            add_node_columns(p, &nodes);
            flux_row(out, c.time_s, animal->standard_mass_kg / kilograms_per_gram, &f, &c, nullptr, missing_value,
                     missing_value, nullptr, budget ? &deb : nullptr, nullptr, drinking ? &drank : nullptr, &nodes);
        }
        else
        {
            const DebOutput deb_row = {budget, &s, &step, seconds, foraging};
            ColumnSink sink = {nullptr, &out->values};
            budget_columns(&deb_row, &c, food_f, &sink);
        }
        if (budget && (s.starved || died_of_ageing(budget, &s)))
        {
            stopped = true;
            out->stopped_early = true;
            out->stop_time_s = c.time_s;
            out->stop_reason = s.starved ? "starvation" : "ageing";
            break;
        }
    }
    out->info = {{"mode", "given"}};
    if (budget)
    {
        out->info.push_back({"stopped_early", stopped ? "true" : "false"});
        out->info.push_back({"stop_time_s", stopped ? number_text(out->stop_time_s) : "NA"});
        out->info.push_back({"stop_reason", stopped ? out->stop_reason : "none"});
        out->info.push_back({"deb_E_0", number_text(budget->egg_reserve_J)});
        out->info.push_back({"deb_eggs", number_text(s.eggs)});
        out->info.push_back({"deb_clutches", number_text(s.clutches)});
        if (continuous_reproduction(budget))
        {
            out->info.push_back({"deb_reproduction_released_J", number_text(s.reproduction_released_J)});
        }
    }
}

// Mode steady_state: the body temperature of every row (hour) is the steady state of Eq. 7
// at fixed hydration. From a table, each row is a case of its own, with the mass and
// hydration of the row if it gives them; from a microclimate, the animal chooses its place
// every hour as in a transient run (behaviour), from the body temperature of the previous
// hour, and the soil uptake is the equilibrium one. With the DEB model the rows are a time
// series: after the steady state of a row, the energy
// budget advances to the next row at that body temperature, foraging or not (forages()); the metabolism of a row is
// that of the rates of the budget at its time. The DEB columns of a row are the state at its time and what happened
// over the interval that ended there, as in a transient run.
static void run_steady_state(const LifeCycle *cycle, RunEnvironment environment, SimulationResult *out)
{
    // the settings and the energy budget are those of every stage and period
    const Parameters &p = cycle->stages[0];
    const PlaceConditions *places = environment.places;
    const EnvironmentTable *table = environment.table;
    EnergyBudget energy_budget = {};
    EnergyBudget *budget = nullptr; // &energy_budget with the DEB model
    DebState deb_state = default_deb_state();
    if (p.deb)
    {
        energy_budget = make_energy_budget(&p);
        budget = &energy_budget;
        if (failed())
            return;
        deb_state = initial_state(budget);
    }
    // the animal of the hour (its stage or period) and its parameters (q)
    LifeAnimals life = make_life_animals(cycle, places, budget, &deb_state);
    if (failed())
        return;
    Animal *animal = &life.animals[life.current].animal;
    BodyInputs inputs = default_body_inputs(); // of the run, whichever the animal of the hour (LifeAnimal)
    inputs.budget = budget;
    const BehaviourRules *behaviour = behaviour_of(&life.animals[life.current]);
    BehaviourMemory memory = {}; // of the run, whichever the animal of the hour (LifeAnimal)
    PlaceRows place_rows = {};   // the rows of the places evaluated last (microhabitats.h)
    const Parameters *q = life.parameters[life.current];
    s64 animal_changes = 0;
    const std::vector<f64> &times = places ? places->times : table->times;
    if (budget)
    {
        for (u64 k = 1; k < times.size(); ++k)
        {
            if (!(times[k] > times[k - 1]))
            {
                fail("with the DEB model the rows are a time series: time_s must increase");
                return;
            }
        }
    }
    DebStep deb_step = {};
    f64 deb_seconds = 0.0;
    bool foraging = false;                               // over the interval that ended at the row
    f64 food_f = budget ? budget->constant_food_f : 1.0; // and the scaled functional response there
    const DebOutput deb_output = {budget, &deb_state, &deb_step, 0.0, false};
    const LifeOutput first_life = life_output(&life, budget, &deb_state);
    // drinking: at steady state the hydration is fixed, so the animal drinks (at a rate, in the
    // outputs and the predictions of behaviour) when that hydration makes it thirsty
    const bool drinking = drinks(cycle, false);
    const DrinkingOutput drank = {missing_value};
    const DrinkingOutput *with_drinking = drinking ? &drank : nullptr;
    const NodeColumns nodes = node_columns(cycle);
    out->columns =
        flux_column_names(behaviour != nullptr, budget ? &deb_output : nullptr, &first_life, drinking, &nodes);
    Place place = behaviour ? behaviour->default_place : Place{};
    if (!behaviour)
        place.posture = animal->default_posture;
    f64 temperature_core_C = p.temperature_initial_C;
    f64 contact_start = times.front();
    f64 hours_surface = 0.0, hours_retreat = 0.0, hours_water = 0.0, hours_active = 0.0, hours_dry_bed = 0.0;
    f64 hours_waiting_ice = 0.0;
    bool on_dry_bed = false;
    s64 place_changes = 0;
    std::string stop_reason = "none"; // starvation, ageing, or a dry pond
    f64 stop_time = 0.0;
    const f64 equilibrium = INFINITY;
    u64 k = 0;
    for (; k < times.size(); ++k)
    {
        const f64 t = times[k];
        const f64 next = k + 1 < times.size() ? times[k + 1] : t + (k > 0 ? t - times[k - 1] : 3600.0);
        {
            // the animal of the hour: its stage (set by the energy budget) or its period
            if (life.changes && select_animal(&life, k, budget, &deb_state))
            {
                const Animal *previous_animal = animal;
                animal = &life.animals[life.current].animal;
                behaviour = behaviour_of(&life.animals[life.current]);
                // the posture of the new animal, as in the transient run
                place.posture =
                    behaviour ? posture_like(animal, &place.posture, previous_animal) : animal->default_posture;
                q = life.parameters[life.current];
                if (budget)
                    set_standard_mass(animal, body_standard_mass_g(q, budget, &deb_state));
                ++animal_changes;
            }
            // the body temperature of the last hour, for the rates of the energy budget and the
            // thirst; in the first, with temperature_initial_C = -999, the air temperature
            f64 last_core_C = temperature_core_C;
            if (last_core_C <= -998.0)
            {
                last_core_C =
                    behaviour
                        ? conditions_at(places, &place_rows, &place.microhabitat, position(&place), t).temperature_air_C
                        : table->rows[k].temperature_air_C;
            }
            // with the DEB stomach, whether the animal is satiated (it does not forage)
            bool satiated = false;
            if (budget)
            {
                if (p.deb_gut)
                {
                    const f64 volume = deb_state.length_cm * deb_state.length_cm * deb_state.length_cm;
                    satiated = deb_state.stomach_J >= p.deb_stomach_satiation * p.deb_E_sm * volume;
                }
                // at the body temperature of the last hour (kappa(T), romoli)
                inputs.carried = carried_by_mother(budget, &deb_state);
                const DebStep rates = rates_at(budget, &deb_state, foraging, food_f, last_core_C);
                use_energy_budget_rates(&p, budget, &rates, &inputs);
            }
            Conditions c = {};
            f64 hydration = p.hydration_initial, contact = equilibrium;
            f64 standard_mass_g = budget ? animal->standard_mass_kg / kilograms_per_gram : q->standard_mass_g;
            if (behaviour)
            {
                if (temperature_core_C <= -998.0)
                {
                    temperature_core_C =
                        conditions_at(places, &place_rows, &place.microhabitat, position(&place), t).temperature_air_C;
                }
                memory.satiated = satiated;
                if (drinking)
                    inputs.drinking = animal->options.drinking == Drinking_rate &&
                                      drinking_thirsty(q, false, hydration, temperature_core_C);
                Place chosen = egg_stays_put(budget, &deb_state)
                                   ? behaviour->default_place
                                   : choose_place(behaviour, &memory, animal, &inputs, places, &place_rows, k, t, next,
                                                  temperature_core_C, hydration * animal->standard_mass_kg, &place,
                                                  t - contact_start, nullptr);
                // an animal in the water when the pond is dry: it dies (stop), or waits on the dry
                // bed until the water returns
                const bool dry = !climate_water_present(places->climate, k);
                const Place bed = dry_bed(animal);
                if (chosen.microhabitat.kind == MicrohabitatKind_water && dry)
                {
                    if (animal->options.on_dry_pond == OnDryPond_stop)
                    {
                        stop_reason = "dry pond";
                        stop_time = t;
                        break;
                    }
                    chosen = bed;
                    on_dry_bed = true;
                }
                else if (!dry || !same_place(&chosen, &bed))
                {
                    on_dry_bed = false;
                }
                if (on_dry_bed)
                    hours_dry_bed += (next - t) / 3600.0;
                // an animal elsewhere does not enter a pond under ice: it stays where it is
                if (blocked_by_ice(animal, places->climate, k, &place, &chosen))
                    chosen = place;
                if (blocked_by_ice(animal, places->climate, k, &chosen, &behaviour->default_place))
                    hours_waiting_ice += (next - t) / 3600.0; // its usual place is the water
                if (!same_place(&chosen, &place))
                {
                    if (!same_soil(&chosen, &place))
                        contact_start = t;
                    if (k > 0)
                        ++place_changes;
                    place = chosen;
                }
                c = conditions_at(places, &place_rows, &place.microhabitat, position(&place), t);
            }
            else
            {
                c = table->rows[k];
                hydration = row_or_default(c.hydration, p.hydration_initial);
                if (!budget)
                {
                    standard_mass_g = row_or_default(c.standard_mass_g, q->standard_mass_g);
                    if (standard_mass_g * kilograms_per_gram != animal->standard_mass_kg)
                        set_standard_mass(animal, standard_mass_g);
                }
                if (!isnan(c.soil_contact_start_s))
                    contact = c.time_s - c.soil_contact_start_s;
                if (drinking)
                    inputs.drinking =
                        animal->options.drinking == Drinking_rate && drinking_thirsty(q, false, hydration, last_core_C);
            }
            // searched from the steady state of the hour before
            const Fluxes f = steady_state(animal, &inputs, &c, hydration, contact, &place.posture,
                                          temperature_core_C <= -998.0 ? missing_value : temperature_core_C);
            temperature_core_C = f.temperature_core_C;
            const f64 body_mass_kg = hydration * animal->standard_mass_kg;
            const bool active = behaviour ? is_active(behaviour, animal, &place, temperature_core_C, body_mass_kg)
                                          : temperature_core_C >= q->temperature_voluntary_min_C &&
                                                temperature_core_C <= q->temperature_voluntary_max_C &&
                                                hydration >= q->hydration_voluntary_min;
            const DebOutput deb = {budget, &deb_state, &deb_step, deb_seconds, foraging};
            const LifeOutput where_in_life = life_output(&life, budget, &deb_state);
            if (behaviour)
            {
                const f64 hours = (next - t) / 3600.0;
                *hours_by_kind(place.microhabitat.kind, &hours_surface, &hours_retreat, &hours_water) += hours;
                if (active)
                    hours_active += hours;
                const BehaviourOutput where = {&place, retreat_depth_cm(places->climate, &place), active};
                flux_row(out, t, standard_mass_g, &f, &c, nullptr, missing_value, missing_value, &where,
                         budget ? &deb : nullptr, &where_in_life, with_drinking, &nodes);
            }
            else
            {
                flux_row(out, c.time_s, standard_mass_g, &f, &c, nullptr, missing_value, missing_value, nullptr,
                         budget ? &deb : nullptr, &where_in_life, with_drinking, &nodes);
            }
            if (budget)
            {
                // the interval to the next row at the steady-state body temperature, then the new mass
                const MicrohabitatKind kind =
                    behaviour ? place.microhabitat.kind : microhabitat_kind(q->microhabitat.c_str());
                foraging = forages(q, &animal->options, life_stage_index(budget, &deb_state) >= 1, kind,
                                   temperature_core_C, hydration, satiated);
                // the food of the hour where the animal is: f = deb_f X / (X + K)
                food_f = functional_response(q, food_density(q, &c, kind));
                deb_seconds = next - t;
                update_breeding_season(&budget->reproduction, &deb_state, c.day_of_year, p.latitude_deg,
                                       temperature_core_C, deb_seconds / 3600.0);
                deb_step = advance(budget, &deb_state, f.temperature_correction * deb_seconds / seconds_per_day,
                                   foraging, f.temperature_correction, food_f, temperature_core_C);
                const MicrohabitatKind where =
                    behaviour ? place.microhabitat.kind : microhabitat_kind(q->microhabitat.c_str());
                if (temperature_core_C >= q->temperature_voluntary_min_C &&
                    temperature_core_C <= q->temperature_voluntary_max_C &&
                    has(&animal->options.spawning_places, place_kind(where)))
                {
                    spawn(budget, &deb_state);
                }
                set_standard_mass(animal, body_standard_mass_g(q, budget, &deb_state));
                if (deb_state.starved || died_of_ageing(budget, &deb_state))
                {
                    stop_reason = deb_state.starved ? "starvation" : "ageing";
                    stop_time = next;
                    break;
                }
            }
        }
        if (failed()) // once for the whole hour
            break;
    }
    if (failed())
    {
        add_to_error(" (steady state, at t = %.10g s)", times[k]);
        return;
    }
    const bool stopped = stop_reason != "none";
    out->stopped_early = stopped;
    out->stop_time_s = stop_time;
    out->stop_reason = stop_reason;
    out->info = {{"mode", "steady_state"}};
    if (behaviour)
    {
        out->info.push_back({"hours_surface", number_text(hours_surface)});
        out->info.push_back({"hours_retreat", number_text(hours_retreat)});
        out->info.push_back({"hours_water", number_text(hours_water)});
        out->info.push_back({"hours_active", number_text(hours_active)});
        out->info.push_back({"place_changes", integer_text(place_changes)});
        out->info.push_back({"predictions", integer_text(memory.predictions)});
        if (climate_has_water(places->climate))
            out->info.push_back({"hours_dry_bed", number_text(hours_dry_bed)});
        if (!places->climate->water_ice_m.empty())
            out->info.push_back({"hours_waiting_ice", number_text(hours_waiting_ice)});
    }
    if (budget || stopped)
    {
        out->info.push_back({"stopped_early", stopped ? "true" : "false"});
        out->info.push_back({"stop_time_s", stopped ? number_text(stop_time) : "NA"});
        out->info.push_back({"stop_reason", out->stop_reason});
    }
    if (life.changes)
        out->info.push_back({"animal_changes", integer_text(animal_changes)});
    if (budget)
    {
        out->info.push_back({"deb_E_0", number_text(budget->egg_reserve_J)});
        out->info.push_back({"deb_eggs", number_text(deb_state.eggs)});
        out->info.push_back({"deb_clutches", number_text(deb_state.clutches)});
        if (continuous_reproduction(budget))
        {
            out->info.push_back({"deb_reproduction_released_J", number_text(deb_state.reproduction_released_J)});
        }
    }
}

static SimulationResult run_simulation(const LifeCycle *cycle, const EnvironmentTable *environment)
{
    if (environment == nullptr)
    {
        fail("a run needs an environment");
        return {};
    }
    check_life_cycle(cycle, environment->rows.size());
    if (failed())
        return {};
    // drinking and wet ground: the water available of every row, found once; wet ground (out
    // of water) in the rows with water takes up free water, soil water potential 0
    EnvironmentTable with_drinking = {};
    const bool wet = resolve_options(&cycle->stages[0]).wet_ground == WetGround_water_available;
    if (drinks(cycle, false) || wet)
    {
        with_drinking = *environment;
        const std::vector<f64> available = table_drinking_water(&cycle->stages[0], environment);
        if (failed())
            return {};
        for (u64 i = 0; i < with_drinking.rows.size(); ++i)
        {
            Conditions &row = with_drinking.rows[i];
            row.drinking_water_available = available[i];
            if (wet && available[i] > 0.0 && isnan(row.temperature_water_C))
                row.soil_water_potential_J_kg = 0.0;
        }
        environment = &with_drinking;
    }
    SimulationResult result = {};
    const RunMode mode = (RunMode)choose("mode", cycle->stages[0].mode.c_str(), run_mode_names, RunMode_count, "");
    if (failed())
        return {};
    RunEnvironment from_table = {};
    from_table.table = environment;
    if (mode == RunMode_transient)
    {
        run_transient(cycle, from_table, &result);
    }
    else if (mode == RunMode_steady_state)
    {
        run_steady_state(cycle, from_table, &result);
    }
    else
    {
        if (changes(cycle))
        {
            fail("mode given runs one animal: no stages or periods");
            return {};
        }
        run_given(&cycle->stages[0], environment, &result);
    }
    if (failed())
        return {};
    return result;
}

inline SimulationResult run_simulation(const LifeCycle *cycle, const Microclimate *microclimate)
{
    const Parameters &parameters = cycle->stages[0];
    const RunMode mode = (RunMode)choose("mode", parameters.mode.c_str(), run_mode_names, RunMode_count, "");
    if (failed())
        return {};
    if (mode == RunMode_given)
    {
        fail("a run from a microclimate must be in mode transient or steady_state");
        return {};
    }
    check_life_cycle(cycle, climate_hours(microclimate));
    if (failed())
        return {};
    SimulationResult result = {};
    const ModelOptions options = resolve_options(&parameters);
    const PondWater water = {options.water_properties};
    PlaceConditions places = make_place_conditions(microclimate, &water);
    // drinking and wet ground: the water available at the surface of every hour, found once
    places.wet_ground = options.wet_ground;
    if (drinks(cycle, false) || options.wet_ground == WetGround_water_available)
    {
        places.drinking_surface = surface_drinking_water(&parameters, microclimate);
        if (failed())
            return {};
    }
    RunEnvironment from_places = {};
    from_places.places = &places;
    if (mode == RunMode_steady_state)
    {
        run_steady_state(cycle, from_places, &result);
    }
    else
    {
        run_transient(cycle, from_places, &result);
    }
    if (failed())
        return {};
    return result;
}

inline SimulationResult run_simulation(const Parameters *parameters, const EnvironmentTable *environment)
{
    const LifeCycle cycle = single_animal(parameters);
    return run_simulation(&cycle, environment);
}

static SimulationResult body_geometry(const Parameters *p, const std::vector<f64> *standard_masses_g)
{
    SimulationResult out = {};
    out.columns = {
        "standard_mass_g",         "area_total_cm2",       "area_contact_cm2",       "area_exposed_cm2",
        "area_core_cm2",           "convection_length_cm", "silhouette_zenith0_cm2", "silhouette_normal_cm2",
        "silhouette_parallel_cm2", "volume_cm3",           "core_to_skin_W_K",       "substrate_to_core_W_K"};
    const ModelOptions o = resolve_options(p);
    const f64 cm2 = 1.0 / square_metres_per_square_centimetre;
    for (f64 mass : *standard_masses_g)
    {
        const BodyGeometry g = compute_body_geometry(p, &o, mass);
        const f64 row[] = {mass,
                           g.total_area * cm2,
                           g.contact_area * cm2,
                           g.exposed_area * cm2,
                           g.core_area * cm2,
                           g.characteristic_length / metres_per_centimetre,
                           silhouette_area(p, &o, &g, 0.0) * cm2,
                           g.silhouette_normal * cm2,
                           g.silhouette_parallel * cm2,
                           g.volume * 1e6,
                           g.core_to_skin_conductance,
                           substrate_to_core_conductance(p, &o, &g, p->substrate_conductivity_W_m_K)};
        out.values.insert(out.values.end(), row, row + sizeof row / sizeof row[0]);
    }
    if (failed())
        return {};
    out.info = {{"calculation", "body_geometry"}};
    return out;
}

static SimulationResult core_from_skin(const Parameters *p, const EnvironmentTable *environment)
{
    SimulationResult out = {};
    out.columns = {"time_s", "standard_mass_g", "temperature_skin_C", "temperature_substrate_C", "temperature_core_C"};
    for (u64 i = 0; i < environment->rows.size(); ++i)
    {
        const Conditions &c = environment->rows[i];
        if (isnan(c.temperature_skin_C))
        {
            fail("core_from_skin needs temperature_skin_C in every row");
            return {};
        }
        const f64 mass = row_or_default(c.standard_mass_g, p->standard_mass_g);
        const f64 hydration = row_or_default(c.hydration, p->hydration_initial);
        const Animal animal = make_animal(p, mass);
        const f64 row[] = {c.time_s, mass, c.temperature_skin_C, c.temperature_substrate_C,
                           core_from_skin(&animal, &c, c.temperature_skin_C, hydration, &animal.default_posture)};
        out.values.insert(out.values.end(), row, row + sizeof row / sizeof row[0]);
    }
    if (failed())
        return {};
    out.info = {{"calculation", "core_from_skin"}};
    return out;
}
