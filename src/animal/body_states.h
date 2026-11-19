// The body states of an animal (parameter body_states): changes of the usual body that
// behaviour can choose, as postures (animal/geometry.h), each with its geometry (animal.h).

#ifndef ECTOPHYS_ANIMAL_BODY_STATES_H
#define ECTOPHYS_ANIMAL_BODY_STATES_H

#include "../base/types.h"

#include <math.h>

#include "../base/text.h"
#include "../parameters/parameters.h"

// A body state (parameter body_states), e.g. "water_conserving exposed=0.764 when=dry".
// Geometry factors on the usual body (animal/geometry.cpp):
//   exposed     A_s' = exposed A_s; not given: A_s' = A - A_v'
//   contact     A_v' = contact A_v
//   silhouette  silhouettes x silhouette; not given: x (A_s' + A_v') over the usual body's
// solar_absorptivity, skin_resistance_s_m, skin_wet_fraction replace the parameter (NaN: not given).
// when: hot, cold and/or dry joined by +, the needs for which behaviour tries it; not given: never.
const u64 max_body_states = 16;
struct BodyState
{
    char name[max_name_size];
    f64 exposed;
    f64 contact;
    f64 silhouette;
    f64 solar_absorptivity;
    f64 skin_resistance_s_m;
    f64 skin_wet_fraction;
    bool when_hot, when_cold, when_dry;
};
static bool body_state_unchanged(const BodyState *state);

// a body state that changes nothing
static BodyState default_body_state()
{
    BodyState state = {};
    state.exposed = NAN;
    state.contact = 1.0;
    state.silhouette = NAN;
    state.solar_absorptivity = NAN;
    state.skin_resistance_s_m = NAN;
    state.skin_wet_fraction = NAN;
    return state;
}

// The body states of an animal: [0] usual, those of body_states, and pressed (contact x 1.2,
// NicheMapR) unless defined; the index of body_state (the usual posture's) and of pressed.
struct BodyStates
{
    BodyState states[max_body_states];
    u64 count;
    u64 usual_index, pressed_index;
};

// the index of the body state of the name (states->count: none)
static u64 find_body_state(const BodyStates *states, const char *name);
// The body states of the parameters (checked by check_parameters, kept by make_animal). Fails on a name defined
// twice or unknown.
static BodyStates read_body_states(const Parameters *pars);

#endif
