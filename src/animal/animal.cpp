#include "animal.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <assert.h>
#include <math.h>

#include "../base/text.h"
#include "../environment/conditions.h"
#include "../physics/constants.h"

static void compute_geometries(Animal *animal, f64 standard_mass_g)
{
    for (u64 state_index = 0; state_index < animal->body_states.count; ++state_index)
    {
        const BodyGeometry geometry = compute_body_geometry(&animal->state_parameters[state_index], standard_mass_g,
                                                            &animal->body_states.states[state_index]);
        // the limbs take their area from the exposed skin
        if (animal->has_limbs &&
            !(animal->parameters.appendage_area_fraction * geometry.total_area_m2 < geometry.exposed_area_m2))
        {
            fail("appendage_area_fraction leaves no exposed skin to the torso in body state %s",
                 animal->body_states.states[state_index].name);
            return;
        }
        animal->geometries[state_index] = geometry;
    }
}

static Animal make_animal(const Parameters *pars, f64 standard_mass_g)
{
    Animal animal = {};
    animal.parameters = *pars;
    animal.body_states = read_body_states(pars);
    animal.microhabitat = parse_place_name(pars->microhabitat);
    animal.metabolism = pars->metabolism != Metabolism_auto ? pars->metabolism
                        : pars->deb != DebModel_none        ? Metabolism_deb
                                                            : Metabolism_allometric;
    animal.usual_posture = {pars->orientation, animal.body_states.usual_index};
    for (u64 state_index = 0; state_index < animal.body_states.count; ++state_index)
    {
        const BodyState *state = &animal.body_states.states[state_index];
        Parameters state_parameters = *pars;
        if (!isnan(state->solar_absorptivity))
        {
            state_parameters.solar_absorptivity = state->solar_absorptivity;
        }
        if (!isnan(state->skin_resistance_s_m))
        {
            state_parameters.skin_resistance_s_m = state->skin_resistance_s_m;
        }
        if (!isnan(state->skin_wet_fraction))
        {
            state_parameters.skin_wet_fraction = state->skin_wet_fraction;
        }
        animal.state_parameters[state_index] = state_parameters;
    }
    animal.has_shell = pars->thermal_layers == ThermalLayers_core_shell;
    animal.has_limbs = pars->appendages == Appendages_limbs;
    set_standard_mass(&animal, standard_mass_g);
    return animal;
}

static void set_standard_mass(Animal *animal, f64 standard_mass_g)
{
    animal->standard_mass_kg = standard_mass_g * kilograms_per_gram;
    compute_geometries(animal, standard_mass_g);
}

static const BodyGeometry *geometry(const Animal *animal, const Posture *posture)
{
    assert(posture->body_state < animal->body_states.count);
    return &animal->geometries[posture->body_state];
}

static const Parameters *parameters_in(const Animal *animal, const Posture *posture)
{
    assert(posture->body_state < animal->body_states.count);
    return &animal->state_parameters[posture->body_state];
}

static Posture posture_after(const Animal *animal, const Animal *other, const Posture *posture, bool with_behaviour,
                             bool *forced)
{
    *forced = false;
    if (!with_behaviour)
    {
        return animal->usual_posture;
    }
    Posture like = animal->usual_posture;
    like.orientation = posture->orientation;
    assert(posture->body_state < other->body_states.count);
    const u64 same_state = find_body_state(&animal->body_states, other->body_states.states[posture->body_state].name);
    *forced = same_state == animal->body_states.count; // this animal has no state of that name
    like.body_state = *forced ? like.body_state : same_state;
    return like;
}

static f64 take_row_mass(Animal *animal, f64 row_mass_g, f64 default_g)
{
    const f64 mass_g = row_or_default(row_mass_g, default_g);
    if (mass_g * kilograms_per_gram != animal->standard_mass_kg)
    {
        set_standard_mass(animal, mass_g);
    }
    return mass_g;
}
