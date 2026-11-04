#include "simulation.h"
#include "types.h"
#include "errors.h"

#include <math.h>
#include <stdio.h>

#include "../behaviour/behaviour.h"
#include "../body/geometry.h"
#include "animal.h"
#include "arena.h"
#include "life_cycle.h"
#include "numbers.h"
#include "options.h"
#include "profiler.h"
#include "text.h"
#include "../deb/energy_budget.h"
#include "../numerics/ode_solver.h"
#include "../physics/conduction.h"
#include "../physics/constants.h"
#include "../physiology/drinking.h"

const f64 missing_value = NAN;

// For the outputs of runs with behaviour.
struct BehaviourOutput
{
    const Place *place;
    f64 retreat_depth_cm; // of the soil node, in a retreat (NaN elsewhere)
    bool active;
};
static f64 retreat_depth_cm(const Microclimate *climate, const Place *place)
{
    return place->microhabitat.kind == MicrohabitatKind_retreat ? climate->depths_cm.values[place->microhabitat.node]
                                                                : NAN;
}

// The energy budget for the outputs: the state at a row, and the totals of the interval
// that ended there (`seconds` long, 0 at the start).
struct DebOutput
{
    const EnergyBudget *budget;
    const DebState *state;
    const DebStep *step;
    f64 seconds;
    bool foraging;
};

// Where columns go: their names (the header) or their values (a row). Each column's name
// and value are written in one add_column call, so they stay in step.
struct ColumnSink
{
    SimulationResult *names;  // or 0
    SimulationResult *values; // or 0
};
static void add_column(ColumnSink *out, const char *name, f64 value)
{
    if (out->names)
    {
        assert(out->names->column_count < array_count(out->names->columns));
        out->names->columns[out->names->column_count++] = name;
    }
    if (out->values)
        append(out->values->arena, &out->values->values, value);
}

// state, wet masses, and the mean powers and mass fluxes of the interval that ended at the row
static void deb_columns(const DebOutput *d, ColumnSink *out)
{
    const EnergyBudget *budget = d->budget;
    const DebState *s = d->state;
    const DebStep *x = d->step;
    const Parameters *p = &budget->parameters;
    const MassBalance *m = &budget->mass_balance;
    const DebMasses w = masses(budget, s);
    const f64 volume = s->length_cm * s->length_cm * s->length_cm;
    const f64 per_s = d->seconds > 0.0 ? 1.0 / d->seconds : missing_value; // totals -> rates
    const f64 per_min = per_s * seconds_per_minute;
    add_column(out, "stage", life_stage_index(budget, s));
    add_column(out, "structure_cm3", volume);
    add_column(out, "length_mm", s->length_cm / p->deb_del_M * 10.0); // L / delta_M
    add_column(out, "reserve_J", s->reserve_J);
    add_column(out, "reserve_scaled",
               volume > 0.0 ? s->reserve_J / (budget->reserve_density_max * volume) : missing_value);
    add_column(out, "maturity_J", s->maturity_J);
    add_column(out, "reproduction_J", s->reproduction_J);
    add_column(out, "stomach_J", s->stomach_J);
    add_column(out, "eggs", s->eggs);
    add_column(out, "clutches", s->clutches);
    if (continuous_reproduction(budget))
        add_column(out, "reproduction_released_J", s->reproduction_released_J);
    if (has_batch(budget))
        add_column(out, "batch_J", s->batch_J);
    if (viviparous(budget))
    {
        add_column(out, "pregnant", s->pregnant ? 1.0 : 0.0);
        add_column(out, "litter_J", s->litter_J);
        add_column(out, "young_maturity_J", s->pregnant ? s->young_maturity_J : missing_value);
    }
    add_column(out, "mass_structure_g", w.structure_g);
    add_column(out, "mass_reserve_g", w.reserve_g);
    add_column(out, "mass_reproduction_g", w.reproduction_g);
    add_column(out, "mass_stomach_g", w.stomach_g);
    add_column(out, "hazard_per_d", s->hazard_per_d);
    add_column(out, "survival", s->survival);
    add_column(out, "foraging", d->foraging ? 1.0 : 0.0);
    add_column(out, "assimilation_W", x->assimilation_J * per_s);
    add_column(out, "mobilisation_W", x->mobilisation_J * per_s);
    add_column(out, "somatic_maintenance_W", x->somatic_maintenance_J * per_s);
    add_column(out, "maturity_maintenance_W", x->maturity_maintenance_J * per_s);
    add_column(out, "growth_W", x->growth_J * per_s);
    add_column(out, "allocation_W", x->allocation_J * per_s);
    add_column(out, "oxygen_ml_min", -x->mass.oxygen_mol * millilitres_per_mol_gas * per_min);
    add_column(out, "carbon_dioxide_ml_min", x->mass.carbon_dioxide_mol * millilitres_per_mol_gas * per_min);
    add_column(out, "water_metabolic_g_min", x->mass.water_mol * grams_per_mol_water * per_min);
    add_column(out, "food_eaten_g_min", x->food_eaten_J / p->deb_mu_X * m->molar_mass_food / p->deb_d_X * per_min);
    add_column(out, "food_processed_dry_g_min", -x->mass.food_mol * m->molar_mass_food * per_min);
    add_column(out, "faeces_dry_g_min", x->mass.faeces_mol * m->molar_mass_faeces * per_min);
    add_column(out, "nitrogen_waste_g_min", x->mass.nitrogen_waste_mol * m->molar_mass_nitrogen_waste * per_min);
}

// the water drunk since the start (g; NaN at steady state)
struct DrinkingOutput
{
    f64 total_g;
};

// stage: 1 embryo, 2 larva, 3 juvenile, 4 adult; period: 0 none, 1 the first, ...
struct LifeOutput
{
    bool stages, periods; // which columns there are
    f64 stage, period;
};

// The columns of the other body nodes (Tracy 1982), when any stage has them.
struct NodeColumns
{
    bool shell, blood, limbs;
};
static void add_node_columns(const Parameters *s, NodeColumns *n)
{
    n->shell = n->shell || same_text(s->thermal_layers, thermal_layers_names[ThermalLayers_core_shell]);
    n->blood = n->blood || s->blood_flow_heating_g_kg_s > 0.0 || s->blood_flow_cooling_g_kg_s > 0.0;
    n->limbs = n->limbs || same_text(s->appendages, appendages_names[Appendages_limbs]);
}
static NodeColumns node_columns(const LifeCycle *cycle)
{
    NodeColumns n = {};
    for (u64 i = 0; i < parameter_set_count(cycle); ++i)
        add_node_columns(parameter_set(cycle, i), &n);
    return n;
}

// the water exchanged since the start (g)
static f64 total_g(const f64 *state, s32 index)
{
    return state ? state[index] * 1000.0 : missing_value;
}

static void flux_columns(f64 time_s, f64 standard_mass_g, const Fluxes *f, const Conditions *c, const f64 *state,
                         f64 rehydration_events, f64 rehydration_g, const BehaviourOutput *behaviour,
                         const DebOutput *deb, const LifeOutput *life, const DrinkingOutput *drinking,
                         const NodeColumns *nodes, ColumnSink *out)
{
    const f64 g_per_min = 1000.0 * seconds_per_minute; // kg/s -> g/min
    const AbsorbedRadiation *q = &f->skin.radiation;
    add_column(out, "time_s", time_s);
    add_column(out, "standard_mass_g", standard_mass_g);
    add_column(out, "temperature_core_C", f->temperature_core_C);
    add_column(out, "temperature_skin_C", f->temperature_skin_C);
    add_column(out, "body_mass_g", f->body_mass_g);
    add_column(out, "hydration", f->hydration);
    add_column(out, "water_potential_J_kg", f->water_potential_J_kg);
    add_column(out, "humidity_skin_percent", f->skin.humidity_skin_percent);
    // heat (W): skin balance, Eq. 6 (radiation_absorbed + core_to_skin + water_to_skin =
    // longwave_emitted + convection + evaporation), then the core balance, Eq. 7
    add_column(out, "radiation_absorbed_W", q->total);
    add_column(out, "solar_direct_W", q->solar_direct);
    add_column(out, "solar_scattered_W", q->solar_scattered);
    add_column(out, "solar_reflected_W", q->solar_reflected);
    add_column(out, "longwave_sky_W", q->longwave_sky);
    add_column(out, "longwave_ground_W", q->longwave_ground);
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
        add_column(out, "temperature_shell_C", f->temperature_shell_C);
        add_column(out, "core_to_shell_W", f->core_to_shell_W);
    }
    if (nodes && (nodes->shell || nodes->blood))
        add_column(out, nodes->shell ? "blood_to_shell_W" : "blood_to_skin_W", f->blood_to_shell_W);
    if (nodes && nodes->limbs)
    {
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
        add_column(out, "drinking_water_available", c->drinking_water_available);
        add_column(out, "drinking_g_min", f->drinking_kg_s * g_per_min);
        add_column(out, "drinking_g", drinking->total_g);
    }
    add_column(out, "heat_transfer_W_m2_K", f->skin.convection.heat_transfer_coefficient);
    add_column(out, "mass_transfer_m_s", f->skin.convection.mass_transfer_coefficient);
    add_column(out, "reynolds", f->skin.convection.reynolds);
    add_column(out, "time_constant_min", f->time_constant_s / seconds_per_minute);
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
    const Place *place = behaviour->place;
    const bool retreat = place->microhabitat.kind == MicrohabitatKind_retreat;
    const bool in_water = place->microhabitat.kind == MicrohabitatKind_water;
    add_column(out, "shade_percent", retreat || in_water ? missing_value : place->shade_percent);
    add_column(out, "retreat_depth_cm", retreat ? behaviour->retreat_depth_cm : missing_value);
    add_column(out, "retreat_shaded", retreat ? (place->microhabitat.shaded_ground ? 1.0 : 0.0) : missing_value);
    // 1 normal to the sun, 2 parallel, 0 in between
    const Orientation orientation = place->posture.orientation;
    add_column(out, "orientation",
               orientation == Orientation_normal_to_sun     ? 1.0
               : orientation == Orientation_parallel_to_sun ? 2.0
                                                            : 0.0);
    // index in body_states, 0 the usual body
    add_column(out, "body_state", (f64)place->posture.body_state);
    add_column(out, "active", behaviour->active ? 1.0 : 0.0);
    add_column(out, "in_water", in_water ? 1.0 : 0.0);
    add_column(out, "water_depth_fraction", in_water ? place->water_depth_fraction : missing_value);
    add_column(out, "temperature_water_C", in_water ? c->temperature_water_C : missing_value);
}

static void flux_column_names(SimulationResult *result, bool with_behaviour, const DebOutput *deb,
                              const LifeOutput *life, bool with_drinking, const NodeColumns *nodes)
{
    const Place place = {};
    const BehaviourOutput behaviour = {&place, 0.0, false};
    const DrinkingOutput drinking = {0.0};
    const Fluxes no_fluxes = {};
    const Conditions no_conditions = {};
    ColumnSink out = {result, 0};
    flux_columns(0.0, 0.0, &no_fluxes, &no_conditions, 0, 0.0, 0.0, with_behaviour ? &behaviour : 0, deb, life,
                 with_drinking ? &drinking : 0, nodes, &out);
}

static void flux_row(SimulationResult *result, f64 time_s, f64 standard_mass_g, const Fluxes *f, const Conditions *c,
                     const f64 *state, f64 rehydration_events, f64 rehydration_g, const BehaviourOutput *behaviour,
                     const DebOutput *deb, const LifeOutput *life, const DrinkingOutput *drinking,
                     const NodeColumns *nodes)
{
    ColumnSink out = {0, result};
    flux_columns(time_s, standard_mass_g, f, c, state, rehydration_events, rehydration_g, behaviour, deb, life,
                 drinking, nodes, &out);
}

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

static f64 *hours_by_kind(MicrohabitatKind kind, f64 *surface, f64 *retreat, f64 *water)
{
    return &(kind == MicrohabitatKind_surface ? *surface : kind == MicrohabitatKind_water ? *water : *retreat);
}

static f64 row_or_default(f64 row_value, f64 default_value)
{
    return isnan(row_value) ? default_value : row_value;
}

static PlaceKind place_kind(MicrohabitatKind kind)
{
    return kind == MicrohabitatKind_surface   ? PlaceKind_surface
           : kind == MicrohabitatKind_retreat ? PlaceKind_retreat
                                              : PlaceKind_water;
}

// The food density: of the conditions, else of the kind of place, else deb_X.
static f64 food_density(const Parameters *p, const Conditions *c, MicrohabitatKind kind)
{
    if (!isnan(c->deb_X))
        return c->deb_X;
    const f64 place = kind == MicrohabitatKind_surface   ? p->deb_X_surface
                      : kind == MicrohabitatKind_retreat ? p->deb_X_retreat
                                                         : p->deb_X_water;
    return place >= 0.0 ? place : p->deb_X;
}

static bool forages(const Parameters *p, const ModelOptions *o, bool born, MicrohabitatKind kind,
                    f64 temperature_core_C, f64 hydration, bool satiated)
{
    const bool can = has(&o->foraging_places, place_kind(kind));
    return born && can && !satiated && temperature_core_C >= p->temperature_voluntary_min_C &&
           temperature_core_C <= p->temperature_voluntary_max_C && hydration >= p->hydration_voluntary_min;
}

// BodyInputs from the budget's rates at T_ref (per physiological day): heat, oxygen as
// heat (20.1 J/ml O2) and the water of food processed, metabolism, faeces and urine. Food
// water becomes body water when processed (as NicheMapR's DEB model); until then it is in
// the stomach, part of the standard mass.
static void use_energy_budget_rates(const Parameters *p, const EnergyBudget *budget, const DebStep *rates,
                                    BodyInputs *inputs)
{
    const MassBalance *m = &budget->mass_balance;
    const f64 oxygen_W = -rates->mass.oxygen_mol * millilitres_per_mol_gas * 20.1;
    const f64 food_dry_g = -rates->mass.food_mol * m->molar_mass_food;
    const f64 faeces_dry_g = rates->mass.faeces_mol * m->molar_mass_faeces;
    const f64 urine_dry_g = rates->mass.nitrogen_waste_mol * m->molar_mass_nitrogen_waste;
    const f64 water_g = food_dry_g * (1.0 / p->deb_d_X - 1.0) + rates->mass.water_mol * grams_per_mol_water -
                        faeces_dry_g * p->deb_faeces_water / (1.0 - p->deb_faeces_water) -
                        urine_dry_g * p->deb_urine_water / (1.0 - p->deb_urine_water);
    // CO2 produced / O2 consumed (the parameter when no oxygen is consumed)
    const f64 quotient = rates->mass.oxygen_mol < 0.0 ? rates->mass.carbon_dioxide_mol / -rates->mass.oxygen_mol
                                                      : p->respiratory_quotient;
    inputs->heat_reference_W = rates->mass.heat_J / seconds_per_day;
    inputs->oxygen_reference_W = oxygen_W / seconds_per_day;
    inputs->water_reference_kg_s = water_g * kilograms_per_gram / seconds_per_day;
    inputs->respiratory_quotient = quotient;
}

// whether any parameter set drinks (at a rate: the water drunk is then a state)
static bool drinks(const LifeCycle *cycle, bool at_rate_only)
{
    for (u64 i = 0; i < parameter_set_count(cycle); ++i)
    {
        const char *how = parameter_set(cycle, i)->drinking;
        if (at_rate_only ? same_text(how, drinking_names[Drinking_rate])
                         : !same_text(how, drinking_names[Drinking_none]))
            return true;
    }
    return false;
}

// a column of the table; none if every_row and a row lacks it, or if no row gives it
static Numbers table_column(const EnvironmentTable *table, f64 Conditions::*member, bool every_row, Arena *arena)
{
    f64 *values = push_array(arena, f64, table->row_count);
    bool any = false;
    for (u64 i = 0; i < table->row_count; ++i)
    {
        const f64 value = table->rows[i].*member;
        if (isnan(value) && every_row)
            return {};
        any = any || !isnan(value);
        values[i] = value;
    }
    if (!any)
        return {};
    Numbers column = {values, table->row_count};
    return column;
}

// The water to drink of every row at the usual place: the surface by drinking_water, the
// water 1, a retreat 0.
static Numbers table_drinking_water(const Parameters *p, const EnvironmentTable *table, Arena *arena)
{
    const MicrohabitatKind kind = microhabitat_kind(p->microhabitat);
    if (kind != MicrohabitatKind_surface)
    {
        f64 *values = push_array(arena, f64, table->row_count);
        for (u64 i = 0; i < table->row_count; ++i)
            values[i] = kind == MicrohabitatKind_water ? 1.0 : 0.0;
        Numbers available = {values, table->row_count};
        return available;
    }
    DrinkingWeather w = {};
    w.time_s = table->times;
    w.rainfall_mm = table_column(table, &Conditions::rainfall_mm, true, arena);
    w.dew_mm_h = table_column(table, &Conditions::dew_mm_h, true, arena);
    w.temperature_ground_C = table_column(table, &Conditions::temperature_substrate_C, true, arena);
    w.temperature_air_C = table_column(table, &Conditions::temperature_air_C, true, arena);
    w.humidity_air_percent = table_column(table, &Conditions::humidity_air_percent, true, arena);
    w.available = table_column(table, &Conditions::drinking_water_available, false, arena);
    const ModelOptions o = resolve_options(p);
    return drinking_water_by_hour(p, &o, &w, arena);
}

// The water to drink at the surface every hour (the ground: the open soil surface).
static Numbers surface_drinking_water(const Parameters *p, const Microclimate *m, Arena *arena)
{
    DrinkingWeather w = {};
    const u64 hours = climate_hours(m);
    f64 *times = push_array(arena, f64, hours);
    for (u64 i = 0; i < hours; ++i)
        times[i] = (f64)i * 3600.0;
    w.time_s.values = times;
    w.time_s.count = hours;
    w.rainfall_mm = m->rainfall_mm;
    w.dew_mm_h = m->dew_mm_h;
    const NodeTable *ground = &m->open_soil.temperature_C;
    if (ground->nodes > 0) // its first node is the surface
    {
        w.temperature_ground_C.values = ground->values;
        w.temperature_ground_C.count = ground->hours;
    }
    w.temperature_air_C = m->open.temperature_air_C;
    w.humidity_air_percent = m->open.humidity_air_percent;
    w.available = m->drinking_water_available;
    const ModelOptions o = resolve_options(p);
    return drinking_water_by_hour(p, &o, &w, arena);
}

// The animals of a life cycle, built once: one per distinct parameter set. BodyInputs and
// BehaviourMemory belong to the run, not to an animal, so a new stage carries them on.
struct LifeAnimal
{
    Animal animal;
    BehaviourRules rules; // if has_behaviour
    bool has_behaviour;
};
struct LifeAnimals
{
    const LifeCycle *cycle;
    bool changes;
    u64 animal_of_set[Stage_count + 16]; // per parameter set
    LifeAnimal *animals;                 // never added to after the start: the run points into it
    u64 animal_count;
    const Parameters *parameters[Stage_count + 16]; // per animal
    u64 current, set;                               // the animal and the parameter set of the hour
};

// (g) the budget's wet mass, or for a carried embryo the mother's (p->standard_mass_g)
static f64 body_standard_mass_g(const Parameters *p, const EnergyBudget *budget, const DebState *s)
{
    return carried_by_mother(budget, s) ? p->standard_mass_g : masses(budget, s).total_g;
}

// an egg (oviparous embryo) stays at its usual place
static bool egg_stays_put(const EnergyBudget *budget, const DebState *s)
{
    return budget && life_stage_index(budget, s) == 0 && !viviparous(budget);
}

// or null without a microclimate
static const BehaviourRules *behaviour_of(const LifeAnimal *animal)
{
    return animal->has_behaviour ? &animal->rules : 0;
}

// true when the animal changed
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
                                     const DebState *state, Arena *arena)
{
    LifeAnimals life = {};
    life.cycle = cycle;
    life.changes = changes(cycle);
    life.animals = push_array(arena, LifeAnimal, parameter_set_count(cycle));
    for (u64 i = 0; i < parameter_set_count(cycle); ++i)
    {
        u64 same = life.animal_count;
        for (u64 j = 0; j < i && life.changes; ++j)
        {
            if (!first_difference(parameter_set(cycle, i), parameter_set(cycle, j), every))
            {
                same = life.animal_of_set[j];
                break;
            }
        }
        if (!life.changes && i > 0)
            same = 0;
        life.animal_of_set[i] = same;
        if (same < life.animal_count)
            continue;
        const Parameters *p = parameter_set(cycle, i);
        LifeAnimal *one = &life.animals[life.animal_count];
        *one = {};
        life.parameters[life.animal_count++] = p;
        one->animal = make_animal(p, budget ? body_standard_mass_g(p, budget, state) : p->standard_mass_g);
        if (failed())
            return {};
        one->has_behaviour = places != 0;
        if (places)
            one->rules = make_behaviour_rules(p, &one->animal, places);
    }
    select_animal(&life, 0, budget, state);
    return life;
}

static LifeOutput life_output(const LifeAnimals *life, const EnergyBudget *budget, const DebState *state)
{
    const bool stages = budget != 0 && life->changes;
    return LifeOutput{stages, life->cycle->period_count > 0,
                      stages ? (f64)life_stage(budget, state) + 1.0 : missing_value,
                      life->set >= Stage_count ? (f64)(life->set - Stage_count + 1) : 0.0};
}

// a table, or the places of a microclimate
struct RunEnvironment
{
    const EnvironmentTable *table;
    const PlaceConditions *places;
};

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

// the columns of mode given without the weather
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

// Mode given: with the weather columns, the fluxes at each row's temperature_core_C; with
// the DEB model, the budget through the rows (row i's temperature_core_C and foraging hold
// until row i + 1). At least one of the two is needed.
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

// Mode steady_state: each row's body temperature is the steady state of Eq. 7 at fixed
// hydration. From a microclimate, behaviour chooses the place from the previous hour's
// temperature, with equilibrium soil uptake. With the DEB model the rows are a time series:
// the budget advances to the next row at the row's steady-state temperature.
static void run_steady_state_in(const LifeCycle *cycle, RunEnvironment environment, SimulationResult *out, Arena *arena)
{
    const Parameters *p = &cycle->stages[0];
    const PlaceConditions *places = environment.places;
    const EnvironmentTable *table = environment.table;
    EnergyBudget energy_budget = {};
    EnergyBudget *budget = 0; // &energy_budget with the DEB model
    DebState deb_state = default_deb_state();
    if (p->deb)
    {
        energy_budget = make_energy_budget(p);
        budget = &energy_budget;
        if (failed())
            return;
        deb_state = initial_state(budget);
    }
    LifeAnimals life = make_life_animals(cycle, places, budget, &deb_state, arena);
    if (failed())
        return;
    Animal *animal = &life.animals[life.current].animal;
    BodyInputs inputs = default_body_inputs(); // of the run, not the animal
    inputs.budget = budget;
    const BehaviourRules *behaviour = behaviour_of(&life.animals[life.current]);
    BehaviourMemory memory = {}; // of the run, not the animal
    memory.arena = arena;
    PlaceRows place_rows = {};
    const Parameters *q = life.parameters[life.current];
    s64 animal_changes = 0;
    const Numbers *times = places ? &places->times : &table->times;
    if (budget)
    {
        for (u64 k = 1; k < times->count; ++k)
        {
            if (!(times->values[k] > times->values[k - 1]))
            {
                fail("with the DEB model the rows are a time series: time_s must increase");
                return;
            }
        }
    }
    DebStep deb_step = {};
    f64 deb_seconds = 0.0;
    bool foraging = false; // over the interval that ended at the row
    f64 food_f = budget ? budget->constant_food_f : 1.0;
    const DebOutput deb_output = {budget, &deb_state, &deb_step, 0.0, false};
    const LifeOutput first_life = life_output(&life, budget, &deb_state);
    // the hydration is fixed: the animal drinks at a rate when it makes it thirsty
    const bool drinking = drinks(cycle, false);
    const DrinkingOutput drank = {missing_value};
    const DrinkingOutput *with_drinking = drinking ? &drank : 0;
    const NodeColumns nodes = node_columns(cycle);
    flux_column_names(out, behaviour != 0, budget ? &deb_output : 0, &first_life, drinking, &nodes);
    Place place = behaviour ? behaviour->default_place : Place{};
    if (!behaviour)
        place.posture = animal->default_posture;
    f64 temperature_core_C = p->temperature_initial_C;
    f64 contact_start = times->values[0];
    f64 hours_surface = 0.0, hours_retreat = 0.0, hours_water = 0.0, hours_active = 0.0, hours_dry_bed = 0.0;
    f64 hours_waiting_ice = 0.0;
    bool on_dry_bed = false;
    s64 place_changes = 0;
    const char *stop_reason = "none";
    f64 stop_time = 0.0;
    const f64 equilibrium = INFINITY;
    u64 k = 0;
    for (; k < times->count; ++k)
    {
        const f64 t = times->values[k];
        const f64 next = k + 1 < times->count ? times->values[k + 1] : t + (k > 0 ? t - times->values[k - 1] : 3600.0);
        {
            if (life.changes && select_animal(&life, k, budget, &deb_state))
            {
                const Animal *previous_animal = animal;
                animal = &life.animals[life.current].animal;
                behaviour = behaviour_of(&life.animals[life.current]);
                place.posture =
                    behaviour ? posture_like(animal, &place.posture, previous_animal) : animal->default_posture;
                q = life.parameters[life.current];
                if (budget)
                    set_standard_mass(animal, body_standard_mass_g(q, budget, &deb_state));
                ++animal_changes;
            }
            // temperature_initial_C = -999: the air temperature
            f64 last_core_C = temperature_core_C;
            if (last_core_C <= -998.0)
            {
                last_core_C =
                    behaviour
                        ? conditions_at(places, &place_rows, &place.microhabitat, position(&place), t).temperature_air_C
                        : table->rows[k].temperature_air_C;
            }
            bool satiated = false;
            if (budget)
            {
                if (p->deb_gut)
                {
                    const f64 volume = deb_state.length_cm * deb_state.length_cm * deb_state.length_cm;
                    satiated = deb_state.stomach_J >= p->deb_stomach_satiation * p->deb_E_sm * volume;
                }
                // at the last hour's body temperature (kappa(T), romoli)
                inputs.carried = carried_by_mother(budget, &deb_state);
                const DebStep rates = rates_at(budget, &deb_state, foraging, food_f, last_core_C);
                use_energy_budget_rates(p, budget, &rates, &inputs);
            }
            Conditions c = {};
            f64 hydration = p->hydration_initial, contact = equilibrium;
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
                                                  t - contact_start, 0);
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
                hydration = row_or_default(c.hydration, p->hydration_initial);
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
            // searched from the previous steady state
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
                flux_row(out, t, standard_mass_g, &f, &c, 0, missing_value, missing_value, &where, budget ? &deb : 0,
                         &where_in_life, with_drinking, &nodes);
            }
            else
            {
                flux_row(out, c.time_s, standard_mass_g, &f, &c, 0, missing_value, missing_value, 0, budget ? &deb : 0,
                         &where_in_life, with_drinking, &nodes);
            }
            if (budget)
            {
                const MicrohabitatKind kind = behaviour ? place.microhabitat.kind : microhabitat_kind(q->microhabitat);
                foraging = forages(q, &animal->options, life_stage_index(budget, &deb_state) >= 1, kind,
                                   temperature_core_C, hydration, satiated);
                // f = deb_f X / (X + K)
                food_f = functional_response(q, food_density(q, &c, kind));
                deb_seconds = next - t;
                update_breeding_season(&budget->reproduction, &deb_state, c.day_of_year, p->latitude_deg,
                                       temperature_core_C, deb_seconds / 3600.0);
                deb_step = advance(budget, &deb_state, f.temperature_correction * deb_seconds / seconds_per_day,
                                   foraging, f.temperature_correction, food_f, temperature_core_C);
                const MicrohabitatKind where = behaviour ? place.microhabitat.kind : microhabitat_kind(q->microhabitat);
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
        add_to_error(" (steady state, at t = %.10g s)", times->values[k]);
        return;
    }
    const bool stopped = !same_text(stop_reason, "none");
    out->stopped_early = stopped;
    out->stop_time_s = stop_time;
    out->stop_reason = stop_reason;
    add_info(out, "mode", "steady_state");
    if (behaviour)
    {
        add_info(out, "hours_surface", number_text(hours_surface).chars);
        add_info(out, "hours_retreat", number_text(hours_retreat).chars);
        add_info(out, "hours_water", number_text(hours_water).chars);
        add_info(out, "hours_active", number_text(hours_active).chars);
        add_info(out, "place_changes", integer_text(place_changes).chars);
        add_info(out, "predictions", integer_text(memory.predictions).chars);
        if (climate_has_water(places->climate))
            add_info(out, "hours_dry_bed", number_text(hours_dry_bed).chars);
        if (!(places->climate->water_ice_m.count == 0))
            add_info(out, "hours_waiting_ice", number_text(hours_waiting_ice).chars);
    }
    if (budget || stopped)
    {
        add_info(out, "stopped_early", stopped ? "true" : "false");
        add_info(out, "stop_time_s", stopped ? number_text(stop_time).chars : "NA");
        add_info(out, "stop_reason", out->stop_reason);
    }
    if (life.changes)
        add_info(out, "animal_changes", integer_text(animal_changes).chars);
    if (budget)
    {
        add_info(out, "deb_E_0", number_text(budget->egg_reserve_J).chars);
        add_info(out, "deb_eggs", number_text(deb_state.eggs).chars);
        add_info(out, "deb_clutches", number_text(deb_state.clutches).chars);
        if (continuous_reproduction(budget))
        {
            add_info(out, "deb_reproduction_released_J", number_text(deb_state.reproduction_released_J).chars);
        }
    }
}
static void run_steady_state(const LifeCycle *cycle, RunEnvironment environment, SimulationResult *out)
{
    Arena arena = {};
    run_steady_state_in(cycle, environment, out, &arena);
    free_arena(&arena);
}

static SimulationResult run_simulation(const LifeCycle *cycle, const EnvironmentTable *environment, Arena *arena)
{
    if (environment == 0)
    {
        fail("a run needs an environment");
        return {};
    }
    check_life_cycle(cycle, environment->row_count);
    if (failed())
        return {};
    // wet ground with water available has soil water potential 0
    EnvironmentTable with_drinking = {};
    const bool wet = resolve_options(&cycle->stages[0]).wet_ground == WetGround_water_available;
    if (drinks(cycle, false) || wet)
    {
        with_drinking = *environment;
        with_drinking.rows = push_array(arena, Conditions, environment->row_count);
        memcpy(with_drinking.rows, environment->rows, environment->row_count * sizeof(Conditions));
        const Numbers available = table_drinking_water(&cycle->stages[0], environment, arena);
        if (failed())
            return {};
        for (u64 i = 0; i < with_drinking.row_count; ++i)
        {
            Conditions *row = &with_drinking.rows[i];
            row->drinking_water_available = available.values[i];
            if (wet && available.values[i] > 0.0 && isnan(row->temperature_water_C))
                row->soil_water_potential_J_kg = 0.0;
        }
        environment = &with_drinking;
    }
    SimulationResult result = {};
    result.arena = arena;
    const RunMode mode = (RunMode)choose("mode", cycle->stages[0].mode, run_mode_names, RunMode_count, "");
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

inline SimulationResult run_simulation(const LifeCycle *cycle, const Microclimate *microclimate, Arena *arena)
{
    const Parameters *parameters = &cycle->stages[0];
    const RunMode mode = (RunMode)choose("mode", parameters->mode, run_mode_names, RunMode_count, "");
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
    result.arena = arena;
    const ModelOptions options = resolve_options(parameters);
    const PondWater water = {options.water_properties};
    PlaceConditions places = make_place_conditions(microclimate, &water, arena);
    places.wet_ground = options.wet_ground;
    if (drinks(cycle, false) || options.wet_ground == WetGround_water_available)
    {
        places.drinking_surface = surface_drinking_water(parameters, microclimate, arena);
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

inline SimulationResult run_simulation(const Parameters *parameters, const EnvironmentTable *environment, Arena *arena)
{
    const LifeCycle cycle = single_animal(parameters);
    return run_simulation(&cycle, environment, arena);
}

static SimulationResult body_geometry(const Parameters *p, const Numbers *standard_masses_g, Arena *arena)
{
    SimulationResult out = {};
    out.arena = arena;
    const char *const names[] = {
        "standard_mass_g",         "area_total_cm2",       "area_contact_cm2",       "area_exposed_cm2",
        "area_core_cm2",           "convection_length_cm", "silhouette_zenith0_cm2", "silhouette_normal_cm2",
        "silhouette_parallel_cm2", "volume_cm3",           "core_to_skin_W_K",       "substrate_to_core_W_K"};
    for (u64 i = 0; i < array_count(names); ++i)
        out.columns[out.column_count++] = names[i];
    const ModelOptions o = resolve_options(p);
    const f64 cm2 = 1.0 / square_metres_per_square_centimetre;
    for (u64 mass_index = 0; mass_index < standard_masses_g->count; ++mass_index)
    {
        f64 mass = standard_masses_g->values[mass_index];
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
        for (u64 j = 0; j < array_count(row); ++j)
            append(arena, &out.values, row[j]);
    }
    if (failed())
        return {};
    add_info(&out, "calculation", "body_geometry");
    return out;
}

static SimulationResult core_from_skin(const Parameters *p, const EnvironmentTable *environment, Arena *arena)
{
    SimulationResult out = {};
    out.arena = arena;
    const char *const names[] = {"time_s", "standard_mass_g", "temperature_skin_C", "temperature_substrate_C",
                                 "temperature_core_C"};
    for (u64 i = 0; i < array_count(names); ++i)
        out.columns[out.column_count++] = names[i];
    for (u64 i = 0; i < environment->row_count; ++i)
    {
        const Conditions *c = &environment->rows[i];
        if (isnan(c->temperature_skin_C))
        {
            fail("core_from_skin needs temperature_skin_C in every row");
            return {};
        }
        const f64 mass = row_or_default(c->standard_mass_g, p->standard_mass_g);
        const f64 hydration = row_or_default(c->hydration, p->hydration_initial);
        const Animal animal = make_animal(p, mass);
        const f64 row[] = {c->time_s, mass, c->temperature_skin_C, c->temperature_substrate_C,
                           core_from_skin(&animal, c, c->temperature_skin_C, hydration, &animal.default_posture)};
        for (u64 j = 0; j < array_count(row); ++j)
            append(arena, &out.values, row[j]);
    }
    if (failed())
        return {};
    add_info(&out, "calculation", "core_from_skin");
    return out;
}
