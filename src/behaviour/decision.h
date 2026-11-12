// The internals of a decision of behaviour, shared by behaviour.cpp (target_range and the
// shelters) and thresholds.cpp (NicheMapR's threshold rules): the hour, the decision and a
// search, the explanation, and the functions both use.

#ifndef ECTOPHYS_BEHAVIOUR_DECISION_H
#define ECTOPHYS_BEHAVIOUR_DECISION_H

#include "../base/types.h"

#include <stdarg.h>
#include <stdio.h>

#include "../base/numbers.h"
#include "../base/text.h"
#include "behaviour.h"

static bool same_posture(const Posture *a, const Posture *b)
{
    return a->orientation == b->orientation && a->body_state == b->body_state;
}

static ShortText number(f64 x, s32 decimals)
{
    ShortText text;
    snprintf(text.chars, sizeof(text.chars), "%.*f", decimals, x);
    return text;
}
static ShortText degrees(f64 x)
{
    ShortText text;
    snprintf(text.chars, sizeof(text.chars), "%.2f C", x);
    return text;
}

struct HourState
{
    u64 index;
    f64 time_s, duration_s;
    f64 temperature_core_C, body_mass_kg, hydration;
    f64 hydration_target;
    Place current;
    f64 time_since_contact_s;
    // mid-hour (target_range) or start of the hour (thresholds)
    f64 conditions_time_s;
    NodeTemperatures node_temperatures; // NaN: none, or at the core temperature
};

struct Decision
{
    const BehaviourRules *rules;
    BehaviourMemory *memory;
    const Animal *animal;
    const BodyInputs *inputs;
    const PlaceConditions *places;
    PlaceRowCache *cache;
    const char *step; // the step whose options are being predicted (for the explanation)
};

struct OptionSearch
{
    BehaviourOption best, current;
    bool have_best, have_current;
};

static bool is_explaining(Decision *decision)
{
    return decision->memory->explanation != 0;
}
__attribute__((format(printf, 2, 3))) static void note(Decision *decision, const char *format, ...)
{
    BehaviourExplanation *e = decision->memory->explanation;
    if (e->step_count == array_count(e->steps))
        return;
    LongText text;
    va_list values;
    va_start(values, format);
    vsnprintf(text.chars, sizeof(text.chars), format, values);
    va_end(values);
    e->steps[e->step_count++] = copy_text(e->arena, text.chars);
}
static LongText describe(Decision *decision, const Place *place)
{
    return describe_place(place, decision->places->climate, &decision->animal->options);
}

static Place surface_place(f64 shade_percent, const Posture *posture);
static Place refuge_place(Decision *decision, const Microhabitat *refuge, bool dry);
static Place water_place(Decision *decision, f64 depth_fraction);
// false for a dry pond, or one under ice the animal cannot enter
static bool is_available(Decision *decision, const HourState *hour_state, const Place *place);
static BehaviourOption predict(Decision *decision, const HourState *hour_state, const Place *place);
static BehaviourOption predict_steady_state(Decision *decision, const HourState *hour_state, const Place *place);
static bool meets_targets(const BehaviourOption *option);
static LongText verdict(Decision *decision, const BehaviourOption *option);
static LongText describe_period(Decision *decision, u64 hour);
static bool is_better(Decision *decision, const BehaviourOption *a, const BehaviourOption *b); // strictly
// true when the place meets the targets
static bool consider_place(Decision *decision, OptionSearch *search, const HourState *hour_state, const Place *place,
                           BehaviourOption *result);
// the current place if as good as the best
static Place best_or_current(Decision *decision, const OptionSearch *search, const HourState *hour_state);
static bool can_shelter(Decision *decision);
// dry: the water-conserving posture in retreats. False when no refuge, or none meets the
// targets (first_in_range).
static bool choose_shelter(Decision *decision, OptionSearch *search, const HourState *hour_state, bool dry,
                           bool usual_first, Place *chosen);
static Place shelter_place(Decision *decision, const HourState *hour_state);
static Place decide_place(Decision *decision, u64 hour, f64 time_s, f64 next_time_s, f64 temperature_core_C,
                          f64 body_mass_kg, const Place *current, f64 time_since_contact_s,
                          const NodeTemperatures *node_temperatures);
// target_range options; true when one meets the targets. usual: the usual place's option, if
// predicted; dry: set when short of water there
static bool try_surface_places(Decision *decision, OptionSearch *search, const HourState *hour_state,
                               const BehaviourOption *usual, Place *chosen, bool *dry);
static bool try_water_places(Decision *decision, OptionSearch *search, const HourState *hour_state,
                             const BehaviourOption *usual, Place *chosen, bool *dry);
static bool in_active_period(Decision *decision, u64 hour);
static f64 soil_temperature_C(Decision *decision, const Microhabitat *retreat, u64 hour);
static bool in_threshold_active_period(Decision *decision, u64 hour); // with NicheMapR's crepuscular rule
static Place burrow_by_soil_temperature(Decision *decision, u64 hour);
static Place choose_by_thresholds(Decision *decision, const HourState *hour_state);

#endif
