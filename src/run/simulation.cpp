#include "simulation.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <math.h>
#include <stdio.h>

#include "../animal/geometry.h"
#include "../animal/life_cycle.h"
#include "../balance/heat_water_balance.h"
#include "../base/arena.h"
#include "../base/text.h"
#include "../parameters/options.h"
#include "../physics/conduction.h"
#include "../physiology/drinking.h"
#include "given.h"
#include "steady_state.h"
#include "transient.h"

static f64 *hours_by_kind(MicrohabitatKind kind, f64 *surface, f64 *retreat, f64 *water)
{
    return &(kind == MicrohabitatKind_surface ? *surface : kind == MicrohabitatKind_water ? *water : *retreat);
}

static f64 row_or_default(f64 row_value, f64 default_value)
{
    return isnan(row_value) ? default_value : row_value;
}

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
