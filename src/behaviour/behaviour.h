// Behavioural thermoregulation and hydroregulation: each hour the animal chooses a Choice (place and
// posture) by behaviour_active (target_range.cpp, thresholds.cpp) and behaviour_shelter (shelter.cpp).
// Rules in docs/processes.md.

#ifndef ECTOPHYS_BEHAVIOUR_BEHAVIOUR_H
#define ECTOPHYS_BEHAVIOUR_BEHAVIOUR_H

struct Choice
{
    Place place;     // sets the conditions
    Posture posture; // changes the body, not the conditions
};
// e.g. "the surface at 30% shade, parallel to the sun, water_conserving"
static LongText describe_choice(const Choice *choice, const Microclimate *climate, const Animal *animal);
static bool same_choice(const Choice *a, const Choice *b);

struct BehaviourRules
{
    Choice usual_choice;
    Microhabitat retreats[max_retreat_depths * RetreatGround_count]; // soil refuges, shallowest first
    u64 retreat_count;
    Microhabitat refuges[max_retreat_depths * RetreatGround_count + 1]; // in the order of refuges, water once
    u64 refuge_count;
    f64 target_low_C, target_high_C;
    f64 water_depth_fraction_min, water_depth_fraction_max; // water_depth_range
    bool active_at_surface, active_in_water;                // active_places
    bool thermoregulation, hydroregulation;                 // regulation
};
static BehaviourRules make_behaviour_rules(const Parameters *pars, const Animal *animal, const Habitat *habitat);

struct PredictedChoice
{
    Choice choice;
    f64 temperature_predicted_C; // T_c at the end of the hour
    f64 hydration_predicted;     // theta at the end of the hour
    f64 temperature_shortfall_C; // distance of T_c outside the target range
    f64 hydration_shortfall;     // distance of theta below its target
    f64 temperature_steady_C;    // T_ss of the linearised balance
};
// explain_behaviour: every option predicted and every step in words, in order. When full, keeps the
// first entries. Texts are in the arena.
struct BehaviourExplanation
{
    struct Predicted
    {
        PredictedChoice option;
        const char *step; // a string literal
    };
    Arena *arena;
    Predicted options[512];
    u64 option_count;
    const char *steps[1024];
    u64 step_count;
};

// Carried from hour to hour, one per run (across life stages).
struct BehaviourMemory
{
    bool recovering; // fell below the minimum hydration, until back at hydration_resume
    // between meals (deb_del_s1, deb_del_s0): no foraging; with the threshold rules, to the burrow
    // unless T_b has reached T_pref and T_RB_min
    bool satiated;
    s64 prediction_count;
    BehaviourExplanation *explanation; // 0: no record, no cost
    Arena *arena;                      // a decision's temporary arrays, released at its end
};

// The body's inputs for the coming hour at each kind of place (foraging there or not, on its food).
struct InputsByKind
{
    BodyInputs of_kind[MicrohabitatKind_count];
};
static InputsByKind inputs_everywhere(const BodyInputs *inputs);
// Decided once per interval from the body's state at its start; the choice, the balance and the budget
// step use those of the place chosen. Without a budget, `inputs` everywhere.
struct IntervalPlans
{
    InputsByKind inputs;
    bool foraging[MicrohabitatKind_count];
    f64 food_f[MicrohabitatKind_count];
};
static IntervalPlans plan_interval(const Parameters *pars, const Parameters *shared_settings,
                                   const EnergyBudget *budget, const DebState *state, const Conditions *conditions,
                                   f64 temperature_core_C, f64 hydration, bool satiated, const BodyInputs *inputs);

// Within the voluntary temperatures and at or above the voluntary minimum hydration.
static bool within_voluntary_limits(const Parameters *pars, f64 temperature_core_C, f64 hydration);
// A clutch (or a male's release): within the voluntary temperatures, in one of spawning_places.
static bool can_spawn(const Parameters *pars, f64 temperature_core_C, MicrohabitatKind kind);
// In an active place, within the voluntary temperatures and above the voluntary minimum hydration.
static bool is_active(const BehaviourRules *rules, const Animal *animal, const Choice *choice, f64 temperature_core_C,
                      f64 body_mass_kg);
// For the hour from time_s to next_time_s (hour: index of time_s), from the body state at time_s
// (shell and limbs predicted at their steady state for the core).
static Choice choose_place(const BehaviourRules *rules, BehaviourMemory *memory, const Animal *animal,
                           const InputsByKind *inputs, const Habitat *habitat, ConditionsCache *cache, u64 hour,
                           f64 time_s, f64 next_time_s, f64 temperature_core_C, f64 body_mass_kg, const Choice *current,
                           f64 time_since_contact_s);
// A move into or out of water under ice while enters_water_under_ice is off.
static bool blocked_by_ice(const Animal *animal, const Microclimate *climate, u64 hour, const Choice *from,
                           const Choice *to);
// Behaviour's usual choice, or without behaviour the posture of the parameters (the place's kind is
// the table's row, every hour).
static Choice start_choice(const BehaviourRules *rules, const Animal *animal);
// Over a run (run/output.h add_behaviour_info).
struct BehaviourCounts
{
    f64 hours_by_kind[MicrohabitatKind_count];
    f64 hours_active, hours_dry_bed, hours_waiting_ice;
    s64 place_changes;
    bool on_dry_bed; // on the bed of a dried pond now
};
static void count_hour(BehaviourCounts *counts, const Choice *choice, f64 hours, bool active);
// posture_forced: by a change of animal (posture_after).
static void count_place_change(BehaviourCounts *counts, bool same_choice, bool posture_forced);
// Counts only a fraction of the hour since `before`: a run stopped within it.
static void count_hours_until(BehaviourCounts *counts, const BehaviourCounts *before, f64 fraction);
// on_dry_pond = surface: the surface at the shade of the parameters.
static Choice choice_on_dry_pond(const Animal *animal);
// Makes `next` takeable (dry pond bed, ice, the hour's shade) and counts those hours. False when a
// dried pond stops the run (on_dry_pond = stop).
static bool settle_choice(const BehaviourRules *rules, const Animal *animal, const Microclimate *climate, u64 hour,
                          f64 hours, const Choice *current, Choice *next, BehaviourCounts *counts);

#endif
