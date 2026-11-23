// Internals of a behaviour decision shared by the rule sets, defined in decision.cpp,
// target_range.cpp, shelter.cpp and thresholds.cpp (NicheMapR's threshold rules).

#ifndef ECTOPHYS_BEHAVIOUR_DECISION_H
#define ECTOPHYS_BEHAVIOUR_DECISION_H

// within this of the target range counts as in it (the shade is solved to this precision)
const f64 thermal_tolerance_C = 0.05;
// shortfalls closer than these are ties
const f64 thermal_tie_C = 0.05;
const f64 hydric_tie = 1e-4;

struct HourState
{
    u64 hour; // index into the habitat's times
    f64 duration_s;
    f64 temperature_core_C, body_mass_kg, hydration;
    f64 hydration_target;
    Choice current;
    f64 time_since_contact_s;
    f64 conditions_time_s; // mid-hour (target_range) or start of the hour (thresholds)
};

struct Decision
{
    const BehaviourRules *rules;
    BehaviourMemory *memory;
    const Animal *animal;
    const InputsByKind *inputs;
    const Habitat *habitat;
    ConditionsCache *cache;
    const char *step; // the step being predicted, for the explanation
};

struct OptionSearch
{
    PredictedChoice best, current;
    bool have_best, have_current;
    // the first options predicted, reused when their choice comes back (the shade search ends at
    // shades the usual place or a posture already tried)
    PredictedChoice predicted[8];
    u64 predicted_count;
};

static bool is_explaining(Decision *decision)
{
    return decision->memory->explanation != 0;
}
__attribute__((format(printf, 2, 3))) static void note(Decision *decision, const char *format, ...)
{
    BehaviourExplanation *explanation = decision->memory->explanation;
    if (explanation->step_count == array_count(explanation->steps))
    {
        return;
    }
    LongText text;
    va_list values;
    va_start(values, format);
    vsnprintf(text.chars, sizeof(text.chars), format, values);
    va_end(values);
    explanation->steps[explanation->step_count++] = copy_text(explanation->arena, text.chars);
}
static LongText choice_words(Decision *decision, const Choice *choice)
{
    return describe_choice(choice, decision->habitat->microclimate, decision->animal);
}

static Choice surface_choice(f64 shade_percent, const Posture *posture);
// false for a dry pond, or a move into or out of water under ice (blocked_by_ice)
static bool is_available(Decision *decision, const HourState *hour_state, const Choice *choice);
// Kept for the explanation and the search.
static void record_option(Decision *decision, const PredictedChoice *option);
// Time on the soil of a place, elapsed_s into the hour.
static f64 soil_contact_of(const HourState *hour_state, const Choice *choice, f64 elapsed_s);
static bool meets_targets(const PredictedChoice *option);
static LongText option_verdict(Decision *decision, const PredictedChoice *option);
static bool is_better(Decision *decision, const PredictedChoice *a, const PredictedChoice *b); // strictly
// true when it meets the targets
static bool consider_choice(Decision *decision, OptionSearch *search, const HourState *hour_state, const Choice *choice,
                            PredictedChoice *result);
// the current place if as good as the best
static Choice best_or_current(Decision *decision, const OptionSearch *search, const HourState *hour_state);
// Sets the hour's state and targets, then applies behaviour_active's rule set.
static Choice decide_choice(Decision *decision, u64 hour, f64 time_s, f64 next_time_s, f64 temperature_core_C,
                            f64 body_mass_kg, const Choice *current, f64 time_since_contact_s);
static bool in_active_period(Decision *decision, u64 hour);
static Choice choose_by_target_range(Decision *decision, const HourState *hour_state);
static bool can_shelter(Decision *decision);
// choose_shelter, else the best place found or where it is; in a retreat and short of water, a body
// state for dry if it does better. search: options predicted so far, or 0.
static Choice shelter_choice(Decision *decision, OptionSearch *search, const HourState *hour_state, bool usual_first);
static Choice choose_by_thresholds(Decision *decision, const HourState *hour_state);

#endif
