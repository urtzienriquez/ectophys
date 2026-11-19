// Body states (parameter body_states): changes of the usual body that behaviour can choose.

#ifndef ECTOPHYS_ANIMAL_BODY_STATES_H
#define ECTOPHYS_ANIMAL_BODY_STATES_H

// One body state, e.g. "water_conserving exposed=0.764 when=dry": factors on the usual geometry
// (compute_body_geometry) and parameters that replace the animal's; NaN: not given.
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

// [0] usual, then those of body_states, then pressed (contact x 1.2, NicheMapR) unless defined.
// usual_index: the state of parameter body_state.
struct BodyStates
{
    BodyState states[max_body_states];
    u64 count;
    u64 usual_index, pressed_index;
};

// states->count if none has that name
static u64 find_body_state(const BodyStates *states, const char *name);
// Fails on a name defined twice or unknown.
static BodyStates read_body_states(const Parameters *pars);

#endif
