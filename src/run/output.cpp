#include "output.h"
#include "../base/types.h"

#include <assert.h>
#include <math.h>

#include "../base/text.h"
#include "../parameters/options.h"
#include "../physics/constants.h"

static f64 retreat_depth_cm(const Microclimate *climate, const Place *place)
{
    return place->microhabitat.kind == MicrohabitatKind_retreat ? climate->depths_cm.values[place->microhabitat.node]
                                                                : NAN;
}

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

static LifeOutput life_output(const LifeAnimals *life, const EnergyBudget *budget, const DebState *state)
{
    const bool stages = budget != 0 && life->changes;
    return LifeOutput{stages, life->cycle->period_count > 0,
                      stages ? (f64)life_stage(budget, state) + 1.0 : missing_value,
                      life->set >= Stage_count ? (f64)(life->set - Stage_count + 1) : 0.0};
}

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
