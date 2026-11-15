// The animal as the model holds it: its parameters and options, and the body geometry of each
// body state and orientation (animal/geometry.h), recomputed when the standard mass changes.

#ifndef ECTOPHYS_ANIMAL_ANIMAL_H
#define ECTOPHYS_ANIMAL_ANIMAL_H

#include "../base/types.h"

#include "body_states.h"
#include "geometry.h"
#include "../parameters/options.h"
#include "../parameters/parameters.h"

// How the animal holds its body: its orientation to the sun and one of its body states (an index
// into Animal::body_states, 0: usual).
struct Posture
{
    Orientation orientation;
    u64 body_state;
};

// What the parameters fix; the geometry is recomputed when the standard mass changes.
struct Animal
{
    Parameters parameters;
    ModelOptions options;
    // [0] usual, those of body_states, and pressed (contact x 1.2, NicheMapR) unless defined
    BodyState body_states[max_body_states];
    u64 body_state_count;
    u64 pressed_body_state;
    Posture default_posture; // the orientation and body_state of the parameters
    // per body state: its physiological values in the parameters, and a geometry per orientation
    Parameters state_parameters[max_body_states];                 // [state]
    BodyGeometry geometries[max_body_states * Orientation_count]; // [state * Orientation_count + orientation]
    f64 standard_mass_kg;                                         // W
    bool has_shell;                                               // thermal_layers = core_shell
    bool has_limbs;                                               // appendages = limbs
};

static Animal make_animal(const Parameters *pars, f64 standard_mass_g);
static void set_standard_mass(Animal *animal, f64 standard_mass_g);
static const BodyGeometry *geometry(const Animal *animal, const Posture *posture);
static const Parameters *parameters_in(const Animal *animal, const Posture *posture);
// same orientation, and the body state of the same name, else the usual one
static Posture posture_like(const Animal *animal, const Posture *posture, const Animal *other);

#endif
