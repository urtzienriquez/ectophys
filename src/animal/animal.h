// The animal as the model holds it: its parameters, what is read from them with the whole set (its
// body states, usual place and metabolism), and the body geometry of each
// body state (animal/geometry.h; the orientation changes only the silhouette), recomputed when the standard mass
// changes.

#ifndef ECTOPHYS_ANIMAL_ANIMAL_H
#define ECTOPHYS_ANIMAL_ANIMAL_H

#include "../base/types.h"

#include "body_states.h"
#include "geometry.h"
#include "../environment/microhabitats.h"
#include "../parameters/parameters.h"

// How the animal holds its body: its orientation to the sun and one of its body states (an index
// into Animal::body_states, 0: usual).
struct Posture
{
    Orientation orientation;
    u64 body_state;
};

static bool same_posture(const Posture *a, const Posture *b)
{
    return a->orientation == b->orientation && a->body_state == b->body_state;
}

// What the parameters fix; the geometry is recomputed when the standard mass changes.
struct Animal
{
    Parameters parameters;
    BodyStates body_states;
    NamedPlace microhabitat; // the usual place, as its name reads
    Metabolism metabolism;   // never auto: that of the energy budget with one, else allometric
    Posture usual_posture;   // the orientation and body_state of the parameters
    // per body state: its physiological values in the parameters, and its geometry (the orientation
    // matters only to the silhouette, silhouette_area)
    Parameters state_parameters[max_body_states]; // [state]
    BodyGeometry geometries[max_body_states];     // [state]
    f64 standard_mass_kg;                         // W
    bool has_shell;                               // thermal_layers = core_shell
    bool has_limbs;                               // appendages = limbs
};

static Animal make_animal(const Parameters *pars, f64 standard_mass_g); // pars: checked (check_parameters)
static void set_standard_mass(Animal *animal, f64 standard_mass_g);
static const BodyGeometry *geometry(const Animal *animal, const Posture *posture);
static const Parameters *parameters_in(const Animal *animal, const Posture *posture);
// The posture of animal after other's (a stage or period changed the animal): with behaviour the same
// orientation and the body state of the same name, else the usual one; *forced when, with behaviour,
// animal has not that body state (a change of the row)
static Posture posture_after(const Animal *animal, const Animal *other, const Posture *posture, bool with_behaviour,
                             bool *forced);

// The standard mass of a table's row (default_g where it gives none), set on the animal when it
// changes (the geometry made again); returns it.
static f64 take_row_mass(Animal *animal, f64 row_mass_g, f64 default_g);
#endif
