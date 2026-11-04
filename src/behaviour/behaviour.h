// Behavioural thermoregulation and hydroregulation. Once per hour the animal chooses where
// to be for the hour: a place, which is a microhabitat (the surface, the water or a
// retreat at a soil node), the shade at the surface and a posture. The choice is split in
// two, each a named rule set (parameters of the animal): behaviour_active, in the active
// periods, says whether the animal stays at the surface (and how) or shelters;
// behaviour_shelter says which refuge it takes when it shelters (outside its active
// periods, or when the active rules send it to shelter). Its refuges are the parameter
// refuges, in order: soil (the retreats, shallowest first) and water.
//
// behaviour_active = "target_range": the animal keeps its body temperature within a target
// range,
//   T_pref - (1 - p)(T_pref - VT_min)  to  T_pref + (1 - p)(VT_max - T_pref)
// (p = temperature_precision), and its hydration above a voluntary minimum (until
// back at hydration_resume once it has fallen below it).
//
// Each option is predicted cheaply for the end of the hour: the steady-state core
// temperature T_ss and time constant tau in the conditions of the option at the middle
// of the hour give T = T_ss + (T_b - T_ss) exp(-dt / tau), and the net water gain at the
// mean temperature of the hour gives the hydration. Its shortfalls are the distance of T
// outside the target range and of the hydration below its target (zero when the
// regulation is switched off). The options are tried in order, and the first with no
// shortfall is taken:
//   1. the microhabitat, shade and posture of the parameters (the animal returns there
//      when it can),
//   2. staying where it is (at the surface),
//   3. a posture: parallel to the sun when too hot, normal to it when too cold,
//      water-conserving when dehydrating,
//   4. the shade that brings T to the edge of the target range (maximum shade when only
//      dehydrating),
//   5. a refuge, chosen by behaviour_shelter.
// If none has, the option with the smallest shortfall in the need with priority is taken
// (ties: the other need, then the order above). Outside its active periods (day,
// twilight, night) the animal shelters.
//
// behaviour_active = "thresholds": the thermoregulation of the ectotherm model of NicheMapR
// (Kearney and Porter 2020), taken from its source code, compares the steady-state body
// temperature T_ss of each option (the full steady state of the model, at the start of the
// hour) with thresholds:
//   1. an animal in a burrow colder than T_RB_min (temperature_emergence_min_C) stays
//      underground (shelters);
//   2. outside its active periods it shelters;
//   3. at the surface, in the open and the posture of the parameters: between VT_min and
//      T_pref it stays; too hot, it turns parallel to the sun (if above VT_max), then takes
//      the least shade, in steps of shade_step_percent, that brings it to T_pref, at maximum
//      shade tolerates up to VT_max, and above it goes underground; too cold, it stays
//      (basking) above T_B_min (temperature_basking_min_C), else turns normal to the
//      sun and goes underground if still below T_B_min; with the sun below the horizon,
//      it stays between T_B_min and VT_max, goes underground above it, and below T_B_min
//      turns normal to the sun, then takes the least shade (less cold sky) that brings it
//      to T_B_min, else goes underground (shelters).
// When it turns normal to the sun because it is too cold, it is also pressed against the
// ground (contact area x 1.2) if the ground is warmer than its body, and it keeps that
// posture in the next hours until its body reaches VT_min. An animal that is active only
// at twilight may be at the surface at every hour, and one without refuges stays at the
// surface where it would go underground. All of this is NicheMapR's behaviour.
//
// behaviour_shelter = "first_in_range": the first refuge, in the order of the refuges, with
// no shortfall (an animal underground moves up or down every hour as conditions change),
// its usual place first if that is a refuge; if none has, as for the active rules.
// behaviour_shelter = "wettest": the refuge with the wettest soil (highest soil water
// potential; the water is 0) among those whose predicted temperature is between CT_min and
// CT_max (outside them, the closest to them), its usual place included if that is a refuge.
// behaviour_shelter = "thresholds" (NicheMapR): the shallowest retreat whose soil is
// between CT_min and CT_max - (CT_max - VT_max) / 2, or the deepest one (no water).

#ifndef ECTOPHYS_BEHAVIOUR_BEHAVIOUR_H
#define ECTOPHYS_BEHAVIOUR_BEHAVIOUR_H

#include "../core/types.h"

#include <string>
#include <vector>

#include "../body/geometry.h"
#include "../core/animal.h"
#include "../core/arena.h"
#include "../core/options.h"
#include "../io/parameters.h"
#include "../microhabitats/microhabitats.h"

// Where the animal is during an hour.
struct Place
{
    Microhabitat microhabitat;
    f64 shade_percent;        // at the surface
    f64 water_depth_fraction; // in water: 0 at the surface, 1 at the bottom
    Posture posture;
};
// the position of a place for its conditions (PlaceConditions): the shade at the surface,
// the depth fraction in water
static f64 position(const Place *place)
{
    return place->microhabitat.kind == MicrohabitatKind_water ? place->water_depth_fraction : place->shade_percent;
}
static bool same_place(const Place *a, const Place *b);
// whether the animal stays on the same soil (the time since contact goes on)
static bool same_soil(const Place *a, const Place *b);
// a place in words, e.g. "the surface at 30% shade, parallel to the sun, water_conserving"
// (to explain choices; the body state by its name unless usual)
static std::string describe_place(const Place *place, const Microclimate *climate, const ModelOptions *options);

// The rules of an animal's behaviour: what its parameters fix, built once. Plain data; the
// functions below decide with it.
struct BehaviourRules
{
    Place default_place;                     // the place of the parameters (microhabitat, shade, posture)
    std::vector<Microhabitat> retreats;      // the soil refuges, shallowest first
    std::vector<Microhabitat> refuges;       // all refuges, in the order of the parameter refuges
    f64 target_low_C, target_high_C;         // the target range of the body temperature
    f64 water_depth_min, water_depth_max;    // water_depth_range
    bool active_at_surface, active_in_water; // active_places
};
static BehaviourRules make_behaviour_rules(const Parameters *parameters, const Animal *animal,
                                           const PlaceConditions *places);

// An option and its prediction for the end of the hour.
struct BehaviourOption
{
    Place place;
    f64 temperature_predicted_C; // T_c at the end of the hour
    f64 hydration_predicted;     // theta at the end of the hour
    f64 temperature_shortfall_C; // distance of T_c outside the target range, C
    f64 hydration_shortfall;     // distance of theta below its target
    f64 temperature_steady_C;    // T_ss of the linearised balance
};
// The record of a decision (explain_behaviour): every option predicted, with the step of
// the rules that predicted it, and every step of the rules in words, in the order taken,
// including the checks that predict nothing (the activity period, the emergence of the
// threshold rules, the soil temperatures of NicheMapR's burrow depth).
struct BehaviourExplanation
{
    struct Predicted
    {
        BehaviourOption option;
        std::string step;
    };
    std::vector<Predicted> options;
    std::vector<std::string> steps;
};

// What behaviour carries from one hour to the next: one per run, through every stage and
// period of a life cycle.
struct BehaviourMemory
{
    // below the minimum hydration, until back at hydration_resume (the hysteresis of the
    // hydration target)
    bool recovering;
    // the stomach of the DEB model is full enough (deb_stomach_satiation): the animal does not
    // forage, and with the threshold rules it goes to its burrow unless its body temperature
    // has reached T_pref and T_RB_min
    bool satiated;
    s64 predictions; // options predicted so far
    // when set, each decision is recorded there (nullptr: no record, no cost)
    BehaviourExplanation *explanation;
    // the temporary arrays of a decision (the postures and the refuges it tries), taken back
    // at its end: made big enough at the start of each decision, so that a decision allocates
    // only the first time
    Arena scratch;
};

// The place for the hour from time_s to next_time_s (hour = index of time_s in the
// microclimate), given the body state at time_s, the current place and the time since the
// animal came onto its soil. `inputs` is what the body brings to an evaluation (its energy
// budget, drinking), for the predictions; `rows`, the rows of places the run keeps.
static Place choose_place(const BehaviourRules *rules, BehaviourMemory *memory, const Animal *animal,
                          const BodyInputs *inputs, const PlaceConditions *places, PlaceRows *rows, u64 hour,
                          f64 time_s, f64 next_time_s, f64 temperature_core_C, f64 body_mass_kg, const Place *current,
                          f64 time_since_contact_s, const BodyNodes *nodes);
// The place of an animal in the water when the pond has dried (on_dry_pond = surface): the
// dry bed, the surface at the shade of the parameters.
static Place dry_bed(const Animal *animal);
// Whether ice keeps the animal out of the water at an hour: the place to is in the water of a
// pond under ice, the place from is not, and the animal cannot enter (enters_water_under_ice).
// It then stays where it is until the ice melts.
static bool blocked_by_ice(const Animal *animal, const Microclimate *climate, u64 hour, const Place *from,
                           const Place *to);
// Whether the animal is active: in one of its active places (the surface, the water),
// within its voluntary temperatures and above its voluntary minimum hydration.
static bool is_active(const BehaviourRules *rules, const Animal *animal, const Place *place, f64 temperature_core_C,
                      f64 body_mass_kg);

#endif
