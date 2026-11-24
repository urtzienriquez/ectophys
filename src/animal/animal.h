// The animal: its parameters, what is derived from them (body states, usual place, metabolism) and the
// geometry of each body state, recomputed when the standard mass changes.

#ifndef ECTOPHYS_ANIMAL_ANIMAL_H
#define ECTOPHYS_ANIMAL_ANIMAL_H

// Orientation to the sun and body state (index into Animal::body_states).
struct Posture
{
    Orientation orientation;
    u64 body_state;
};

static bool same_posture(const Posture *a, const Posture *b)
{
    return a->orientation == b->orientation && a->body_state == b->body_state;
}

struct Animal
{
    Parameters parameters;
    BodyStates body_states;
    NamedMicrohabitat microhabitat; // the usual one, as named
    Metabolism metabolism;          // never auto: deb if there is an energy budget, else allometric
    Posture usual_posture;
    // per body state; the orientation affects only silhouette_area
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
// Posture when animal replaces other: with behaviour, same orientation and the body state of the same
// name (*forced when there is none), else the usual posture.
static Posture posture_after(const Animal *animal, const Animal *other, const Posture *posture, bool with_behaviour,
                             bool *forced);

// The row's standard mass (default_g if the row gives none), set on the animal if it changed; returns it.
static f64 take_row_mass(Animal *animal, f64 row_mass_g, f64 default_g);
#endif
