#include "simulation.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <math.h>
#include <string.h>

#include "../animal/animal.h"
#include "../animal/geometry.h"
#include "../balance/heat_water_balance.h"
#include "../physics/conduction.h"
#include "../physics/constants.h"
#include "../physiology/drinking.h"
#include "given.h"
#include "steady_state.h"
#include "transient.h"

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
    const RunMode mode = (RunMode)choose_option("mode", cycle->stages[0].mode, run_mode_names, RunMode_count, "");
    if (failed())
        return {};
    RunEnvironment from_table = {};
    from_table.table = environment;
    switch (mode)
    {
        case RunMode_transient:
            run_transient(cycle, from_table, &result);
            break;
        case RunMode_steady_state:
            run_steady_state(cycle, from_table, &result);
            break;
        case RunMode_given:
            if (cycle_changes(cycle))
            {
                fail("mode given runs one animal: no stages or periods");
                return {};
            }
            run_given(&cycle->stages[0], environment, &result);
            break;
        case RunMode_count:
            assert(false && "not a mode");
            break;
    }
    if (failed())
        return {};
    return result;
}

inline SimulationResult run_simulation(const LifeCycle *cycle, const Microclimate *microclimate, Arena *arena)
{
    const Parameters *pars = &cycle->stages[0];
    const RunMode mode = (RunMode)choose_option("mode", pars->mode, run_mode_names, RunMode_count, "");
    if (failed())
        return {};
    if (mode == RunMode_given)
    {
        fail("a run from a microclimate must be in mode transient or steady_state");
        return {};
    }
    check_life_cycle(cycle, climate_hour_count(microclimate));
    if (failed())
        return {};
    SimulationResult result = {};
    result.arena = arena;
    const ModelOptions opts = resolve_options(pars);
    Habitat habitat = make_habitat(microclimate, opts.water_properties, arena);
    habitat.wet_ground = opts.wet_ground;
    if (drinks(cycle, false) || opts.wet_ground == WetGround_water_available)
    {
        habitat.drinking_surface = surface_drinking_water(pars, microclimate, arena);
        if (failed())
            return {};
    }
    RunEnvironment from_habitat = {};
    from_habitat.habitat = &habitat;
    switch (mode)
    {
        case RunMode_transient:
            run_transient(cycle, from_habitat, &result);
            break;
        case RunMode_steady_state:
            run_steady_state(cycle, from_habitat, &result);
            break;
        case RunMode_given: // refused above
        case RunMode_count:
            assert(false && "not a mode of a run from a microclimate");
            break;
    }
    if (failed())
        return {};
    return result;
}

inline SimulationResult run_simulation(const Parameters *pars, const EnvironmentTable *environment, Arena *arena)
{
    const LifeCycle cycle = single_set_cycle(pars);
    return run_simulation(&cycle, environment, arena);
}

static SimulationResult run_body_geometry(const Parameters *pars, const Numbers *standard_masses_g, Arena *arena)
{
    SimulationResult out = {};
    out.arena = arena;
    const char *const names[] = {
        "standard_mass_g",         "area_total_cm2",       "area_contact_cm2",       "area_exposed_cm2",
        "area_core_cm2",           "convection_length_cm", "silhouette_zenith0_cm2", "silhouette_normal_cm2",
        "silhouette_parallel_cm2", "volume_cm3",           "core_to_skin_W_K",       "substrate_to_core_W_K"};
    for (u64 i = 0; i < array_count(names); ++i)
        out.columns[out.column_count++] = names[i];
    const ModelOptions opts = resolve_options(pars);
    const f64 cm2 = 1.0 / square_metres_per_square_centimetre;
    for (u64 mass_index = 0; mass_index < standard_masses_g->count; ++mass_index)
    {
        f64 mass = standard_masses_g->values[mass_index];
        const BodyGeometry geometry = compute_body_geometry(pars, &opts, mass);
        const f64 row[] = {mass,
                           geometry.total_area_m2 * cm2,
                           geometry.contact_area_m2 * cm2,
                           geometry.exposed_area_m2 * cm2,
                           geometry.core_area_m2 * cm2,
                           geometry.characteristic_length_m / metres_per_centimetre,
                           silhouette_area(pars, &opts, &geometry, 0.0) * cm2,
                           geometry.silhouette_normal_m2 * cm2,
                           geometry.silhouette_parallel_m2 * cm2,
                           geometry.volume_m3 * 1e6,
                           geometry.core_to_skin_conductance_W_K,
                           substrate_to_core_conductance(pars, &opts, &geometry, pars->substrate_conductivity_W_m_K)};
        for (u64 j = 0; j < array_count(row); ++j)
            append(arena, &out.cells, row[j]);
    }
    if (failed())
        return {};
    add_info(&out, "calculation", "body_geometry");
    return out;
}

static SimulationResult run_core_from_skin(const Parameters *pars, const EnvironmentTable *environment, Arena *arena)
{
    SimulationResult out = {};
    out.arena = arena;
    const char *const names[] = {"time_s", "standard_mass_g", "temperature_skin_C", "temperature_substrate_C",
                                 "temperature_core_C"};
    for (u64 i = 0; i < array_count(names); ++i)
        out.columns[out.column_count++] = names[i];
    for (u64 i = 0; i < environment->row_count; ++i)
    {
        const Conditions *conditions = &environment->rows[i];
        if (isnan(conditions->temperature_skin_C))
        {
            fail("core_from_skin needs temperature_skin_C in every row");
            return {};
        }
        const f64 mass = row_or_default(conditions->standard_mass_g, pars->standard_mass_g);
        const f64 hydration = row_or_default(conditions->hydration, pars->hydration_initial);
        const Animal animal = make_animal(pars, mass);
        const f64 row[] = {
            conditions->time_s, mass, conditions->temperature_skin_C, conditions->temperature_substrate_C,
            core_from_skin(&animal, conditions, conditions->temperature_skin_C, hydration, &animal.default_posture)};
        for (u64 j = 0; j < array_count(row); ++j)
            append(arena, &out.cells, row[j]);
    }
    if (failed())
        return {};
    add_info(&out, "calculation", "core_from_skin");
    return out;
}
