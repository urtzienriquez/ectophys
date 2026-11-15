#include "animal.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <assert.h>
#include <math.h>

#include "../base/text.h"
#include "../physics/constants.h"

static void compute_geometries(Animal *animal, f64 standard_mass_g)
{
    for (u64 state = 0; state < animal->body_state_count; ++state)
    {
        for (u64 orientation = 0; orientation < Orientation_count; ++orientation)
        {
            const BodyGeometry geometry =
                compute_body_geometry(&animal->state_parameters[state], &animal->options, standard_mass_g,
                                      (Orientation)orientation, &animal->body_states[state]);
            // the limbs take their area from the exposed skin
            if (animal->has_limbs &&
                !(animal->parameters.appendage_area_fraction * geometry.total_area_m2 < geometry.exposed_area_m2))
            {
                fail("appendage_area_fraction leaves no exposed skin to the torso in body state %s",
                     animal->body_states[state].name);
                return;
            }
            animal->geometries[state * Orientation_count + orientation] = geometry;
        }
    }
}

static Animal make_animal(const Parameters *pars, f64 standard_mass_g)
{
    Animal animal = {};
    animal.parameters = *pars;
    animal.options = resolve_options(pars);
    animal.body_state_count =
        read_body_states(pars, animal.body_states, &animal.default_posture.body_state, &animal.pressed_body_state);
    animal.default_posture.orientation = animal.options.orientation;
    animal.standard_mass_kg = standard_mass_g * kilograms_per_gram;
    for (u64 state_index = 0; state_index < animal.body_state_count; ++state_index)
    {
        const BodyState *state = &animal.body_states[state_index];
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
    animal.has_shell = animal.options.thermal_layers == ThermalLayers_core_shell;
    animal.has_limbs = animal.options.appendages == Appendages_limbs;
    compute_geometries(&animal, standard_mass_g);
    return animal;
}

static void set_standard_mass(Animal *animal, f64 standard_mass_g)
{
    animal->standard_mass_kg = standard_mass_g * kilograms_per_gram;
    compute_geometries(animal, standard_mass_g);
}

static const BodyGeometry *geometry(const Animal *animal, const Posture *posture)
{
    assert(posture->body_state < animal->body_state_count);
    return &animal->geometries[posture->body_state * Orientation_count + posture->orientation];
}

static const Parameters *parameters_in(const Animal *animal, const Posture *posture)
{
    assert(posture->body_state < animal->body_state_count);
    return &animal->state_parameters[posture->body_state];
}

static Posture posture_like(const Animal *animal, const Posture *posture, const Animal *other)
{
    Posture like = animal->default_posture;
    like.orientation = posture->orientation;
    assert(posture->body_state < other->body_state_count);
    const char *name = other->body_states[posture->body_state].name;
    for (u64 i = 0; i < animal->body_state_count; ++i)
    {
        if (same_text(animal->body_states[i].name, name))
        {
            like.body_state = i;
        }
    }
    return like;
}
