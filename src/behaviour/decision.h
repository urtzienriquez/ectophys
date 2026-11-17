// The internals of a decision of behaviour, shared by behaviour.cpp (target_range and the
// shelters) and thresholds.cpp (NicheMapR's threshold rules): the hour, the decision and a
// search, the explanation, and the functions both use.

#ifndef ECTOPHYS_BEHAVIOUR_DECISION_H
#define ECTOPHYS_BEHAVIOUR_DECISION_H

#include "../base/types.h"

#include <stdarg.h>
#include <stdio.h>

#include "../animal/animal.h"
#include "../base/numbers.h"
#include "../base/text.h"
#include "behaviour.h"
#include "../environment/microhabitats.h"

static bool same_posture(const Posture *a, const Posture *b)
{
    return a->orientation == b->orientation && a->body_state == b->body_state;
}

static ShortText decimal_text(f64 value, s32 decimals)
{
    ShortText text;
    snprintf(text.chars, sizeof(text.chars), "%.*f", decimals, value);
    return text;
}
static ShortText degrees_text(f64 value)
{
    ShortText text;
    snprintf(text.chars, sizeof(text.chars), "%.2f C", value);
    return text;
}

struct HourState
{
    u64 hour; // the index of the hour's time in the habitat's times
    f64 duration_s;
    f64 temperature_core_C, body_mass_kg, hydration;
    f64 hydration_target;
    Choice current;
    f64 time_since_contact_s;
    // mid-hour (target_range) or start of the hour (thresholds)
    f64 conditions_time_s;
};

struct Decision
{
    const BehaviourRules *rules;
    BehaviourMemory *memory;
    const Animal *animal;
    const InputsByKind *inputs;
    const Habitat *habitat;
    ConditionsCache *cache;
    const char *step; // the step whose options are being predicted (for the explanation)
};

struct OptionSearch
{
    PredictedChoice best, current;
    bool have_best, have_current;
    // the first options predicted in the decision, reused when their choice comes back (the shade
    // search ends at shades the usual place or a posture already tried)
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
static Choice refuge_choice(Decision *decision, const Microhabitat *refuge);
static Choice water_choice(Decision *decision, f64 depth_fraction);
// false for a dry pond, or a move into or out of water under ice (blocked_by_ice)
static bool is_available(Decision *decision, const HourState *hour_state, const Choice *choice);
static PredictedChoice predict_option(Decision *decision, const HourState *hour_state, const Choice *choice);
static PredictedChoice predict_steady_state(Decision *decision, const HourState *hour_state, const Choice *choice);
static bool meets_targets(const PredictedChoice *option);
static LongText option_verdict(Decision *decision, const PredictedChoice *option);
static LongText describe_period(Decision *decision, u64 hour);
static bool is_better(Decision *decision, const PredictedChoice *a, const PredictedChoice *b); // strictly
// true when the place meets the targets
static bool consider_choice(Decision *decision, OptionSearch *search, const HourState *hour_state, const Choice *choice,
                            PredictedChoice *result);
// the current place if as good as the best
static Choice best_or_current(Decision *decision, const OptionSearch *search, const HourState *hour_state);
static bool can_shelter(Decision *decision);
// False when no refuge, or none meets the targets (first_in_range).
static bool choose_shelter(Decision *decision, OptionSearch *search, const HourState *hour_state, bool usual_first,
                           Choice *chosen);
// Sheltered in a retreat and still short of water there (no depth avoids it): its first body state
// for dry (when=dry), when that does better (regulation_priority).
static Choice conserve_water(Decision *decision, OptionSearch *search, const HourState *hour_state,
                             const Choice *chosen);
// It shelters (choose_shelter; without a refuge meeting the targets, the best place found or where it
// is), then saves water if it must (conserve_water). usual_first: its usual place first, if a shelter.
static Choice shelter_choice(Decision *decision, OptionSearch *search, const HourState *hour_state, bool usual_first);
static Choice decide_choice(Decision *decision, u64 hour, f64 time_s, f64 next_time_s, f64 temperature_core_C,
                            f64 body_mass_kg, const Choice *current, f64 time_since_contact_s);
// target_range options; true when one meets the targets. usual: the usual place's option, if
// predicted
static bool try_surface_places(Decision *decision, OptionSearch *search, const HourState *hour_state,
                               const PredictedChoice *usual, Choice *chosen);
static bool try_water_places(Decision *decision, OptionSearch *search, const HourState *hour_state,
                             const PredictedChoice *usual, Choice *chosen);
static bool in_active_period(Decision *decision, u64 hour);
static f64 soil_temperature_C(Decision *decision, const Microhabitat *retreat, u64 hour);
static Choice retreat_by_soil_temperature(Decision *decision, u64 hour);
static Choice choose_by_thresholds(Decision *decision, const HourState *hour_state);

#endif
