// Behavioural thermoregulation and hydroregulation: once per hour the animal chooses where to be
// and how to hold its body (a Choice: a place and a posture). behaviour_active rules the active periods (stay at the
// surface, and how, or shelter); behaviour_shelter picks the refuge (refuges: soil retreats,
// shallowest first, and water, in the order of the parameter).
//
// behaviour_active = "target_range": keep T within
//   T_pref - (1 - p)(T_pref - VT_min)  to  T_pref + (1 - p)(VT_max - T_pref)   (p = temperature_precision)
// and hydration above its voluntary minimum (until back at hydration_resume). Each option is
// predicted for the end of the hour, T = T_ss + (T_b - T_ss) exp(-dt / tau), with conditions at
// mid-hour; the first option with no shortfall is taken (target_range.cpp):
//   1. the place of the parameters; then each active place (active_places) in its order: at the
//   surface 2. staying, 3. a posture (parallel to the sun when hot, normal when cold, a body state
//   whose `when` answers the need), 4. the shade that brings T to the range edge (maximum when only
//   dry); in the water 2. staying, 3. the depth that brings T to the range edge;
//   5. a shelter (behaviour_shelter, shelter.cpp), and in a retreat still short of water its first
//   body state for dry.
// Else the smallest shortfall in the need with priority (ties: the other need, then this order).
// Outside its active periods it shelters. The parts of a decision both rule sets share (the hour,
// predictions, explanations) are in decision.h and decision.cpp; this file holds what the runs use.
//
// behaviour_active = "thresholds": NicheMapR's ectotherm (Kearney and Porter 2020), comparing
// the full steady state T_ss at the start of the hour with thresholds (thresholds.cpp).
//
// behaviour_shelter = "first_in_range": the first refuge with no shortfall (outside the active
// periods its usual place first, if a refuge); else as for the active rules.
// behaviour_shelter = "wettest": the highest soil water potential (water: 0) among refuges
// predicted within CT_min to CT_max (else the closest to them).
// behaviour_shelter = "thresholds" (NicheMapR): the shallowest retreat with soil between CT_min
// and CT_max - (CT_max - VT_max) / 2, else the deepest.

#ifndef ECTOPHYS_BEHAVIOUR_BEHAVIOUR_H
#define ECTOPHYS_BEHAVIOUR_BEHAVIOUR_H

#include "../base/types.h"

#include "../animal/animal.h"
#include "../balance/heat_water_balance.h"
#include "../base/arena.h"
#include "../base/text.h"
#include "../deb/energy_budget.h"
#include "../environment/conditions.h"
#include "../environment/microhabitats.h"
#include "../parameters/keywords.h"
#include "../parameters/parameters.h"

// What behaviour chooses for an hour: where the animal is, and how it holds its body there.
struct Choice
{
    Place place;     // where: the conditions are those of the place
    Posture posture; // how: the posture changes the body, not the conditions
};
// e.g. "the surface at 30% shade, parallel to the sun, water_conserving"
static LongText describe_choice(const Choice *choice, const Microclimate *climate, const Animal *animal);
// the same place and posture
static bool same_choice(const Choice *a, const Choice *b);

// What the parameters fix, built once.
struct BehaviourRules
{
    Choice usual_choice;
    Microhabitat retreats[max_retreat_depths * RetreatGround_count]; // the soil refuges, shallowest first
    u64 retreat_count;
    Microhabitat refuges[max_retreat_depths * RetreatGround_count + 1]; // in the order of refuges, the water once
    u64 refuge_count;
    f64 target_low_C, target_high_C;
    f64 water_depth_fraction_min, water_depth_fraction_max; // water_depth_range
    bool active_at_surface, active_in_water;                // active_places
    bool thermoregulation, hydroregulation;                 // regulation: temperature, water
};
static BehaviourRules make_behaviour_rules(const Parameters *pars, const Animal *animal, const Habitat *habitat);

// A choice and what it would do to the body by the end of the hour.
struct PredictedChoice
{
    Choice choice;
    f64 temperature_predicted_C; // T_c at the end of the hour
    f64 hydration_predicted;     // theta at the end of the hour
    f64 temperature_shortfall_C; // distance of T_c outside the target range, C
    f64 hydration_shortfall;     // distance of theta below its target
    f64 temperature_steady_C;    // T_ss of the linearised balance
};
// The record of a decision (explain_behaviour): every option predicted and every step in
// words, in order. A full record keeps its first entries; texts are in the arena.
struct BehaviourExplanation
{
    struct Predicted
    {
        PredictedChoice option;
        const char *step; // a literal of the code
    };
    Arena *arena;
    Predicted options[512];
    u64 option_count;
    const char *steps[1024];
    u64 step_count;
};

// What behaviour carries from one hour to the next, one per run (across life stages).
struct BehaviourMemory
{
    // below the minimum hydration, until back at hydration_resume
    bool recovering;
    // between meals (the stomach, deb_del_s1 and deb_del_s0): no foraging; with the threshold rules,
    // to the burrow unless T_b has reached T_pref and T_RB_min
    bool satiated;
    s64 prediction_count;
    // 0: no record, no cost
    BehaviourExplanation *explanation;
    // for a decision's temporary arrays, released at its end
    Arena *arena;
};

// What the body is given in the coming hour at each kind of place (an energy budget's: foraging
// there or not, on its food), for the predictions of each option.
struct InputsByKind
{
    BodyInputs of_kind[MicrohabitatKind_count];
};
static InputsByKind inputs_everywhere(const BodyInputs *inputs); // the same at every kind of place
// The coming interval at each kind of place, decided once from the body's state at its start
// (temperature_core_C, hydration): foraging there, its food (scaled functional response f) and
// the inputs of the budget's rates. The predictions of the choice, the balance of the place chosen
// and the budget's step over the interval all take those of the place chosen. Without a budget,
// `inputs` everywhere.
struct IntervalPlans
{
    InputsByKind inputs;
    bool foraging[MicrohabitatKind_count];
    f64 food_f[MicrohabitatKind_count];
};
static IntervalPlans plan_interval(const Parameters *pars, const Parameters *shared_settings,
                                   const EnergyBudget *budget, const DebState *state, const Conditions *conditions,
                                   f64 temperature_core_C, f64 hydration, bool satiated, const BodyInputs *inputs);

// Within the voluntary temperatures and at or above the voluntary minimum hydration (where the
// animal is active or forages).
static bool within_voluntary_limits(const Parameters *pars, f64 temperature_core_C, f64 hydration);
// Whether a clutch can be laid (or a male release his buffer): within the voluntary temperatures,
// in a kind of place of spawning_places.
static bool can_spawn(const Parameters *pars, f64 temperature_core_C, MicrohabitatKind kind);
// In an active place, within the voluntary temperatures and above the voluntary minimum hydration.
static bool is_active(const BehaviourRules *rules, const Animal *animal, const Choice *choice, f64 temperature_core_C,
                      f64 body_mass_kg);
// The place for the hour from time_s to next_time_s (hour: index of time_s), given the body
// state at time_s (its shell and limbs predicted at their steady state for the core).
static Choice choose_place(const BehaviourRules *rules, BehaviourMemory *memory, const Animal *animal,
                           const InputsByKind *inputs, const Habitat *habitat, ConditionsCache *cache, u64 hour,
                           f64 time_s, f64 next_time_s, f64 temperature_core_C, f64 body_mass_kg, const Choice *current,
                           f64 time_since_contact_s);
// A move into or out of water under ice, and enters_water_under_ice is off: it stays put.
static bool blocked_by_ice(const Animal *animal, const Microclimate *climate, u64 hour, const Choice *from,
                           const Choice *to);
// The choice at the start of a run: behaviour's usual one, or without behaviour the posture of the
// parameters (the place's kind: the table's row, every hour).
static Choice start_choice(const BehaviourRules *rules, const Animal *animal);
// What behaviour did over a run, for its information (run/output.h add_behaviour_info).
struct BehaviourCounts
{
    f64 hours_by_kind[MicrohabitatKind_count]; // in each kind of place
    f64 hours_active, hours_dry_bed, hours_waiting_ice;
    s64 place_changes;
    bool on_dry_bed; // on the bed of a dried pond now
};
// An hour counted in its kind of place, and as active.
static void count_hour(BehaviourCounts *counts, const Choice *choice, f64 hours, bool active);
// A change of place or posture: a choice other than the last, or a posture forced by a change of
// animal (posture_after).
static void count_place_change(BehaviourCounts *counts, bool same_choice, bool posture_forced);
// The hours of an hour counted (from `before` it) only up to a fraction of it: a run stopped within it.
static void count_hours_until(BehaviourCounts *counts, const BehaviourCounts *before, f64 fraction);
// on_dry_pond = surface: the surface at the shade of the parameters.
static Choice choice_on_dry_pond(const Animal *animal);
// The place chosen for an hour, as it can be taken: on the bed of a dried pond (on_dry_pond =
// surface) instead of the water, and where it is (`current`) instead of a move into or out of water
// under ice; a surface place at the shade of the hour. The
// hours on a dry bed and waiting at the ice are counted. False when a dried pond stops the run
// (on_dry_pond = stop).
static bool settle_choice(const BehaviourRules *rules, const Animal *animal, const Microclimate *climate, u64 hour,
                          f64 hours, const Choice *current, Choice *next, BehaviourCounts *counts);

#endif
