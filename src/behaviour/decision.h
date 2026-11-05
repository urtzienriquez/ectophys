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

struct Hour
{
    u64 index;
    f64 time_s, duration_s;
    f64 temperature_core_C, body_mass_kg, hydration;
    f64 hydration_target;
    Place current;
    f64 time_since_contact_s;
    // mid-hour (target_range) or start of the hour (thresholds)
    f64 conditions_time_s;
    BodyNodes nodes; // NaN: none, or at the core temperature
};

struct Decision
{
    const BehaviourRules *rules;
    BehaviourMemory *memory;
    const Animal *animal;
    const BodyInputs *inputs;
    const PlaceConditions *places;
    PlaceRows *rows;
    const char *step; // the step whose options are being predicted (for the explanation)
};

struct Search
{
    BehaviourOption best, current;
    bool have_best, have_current;
};

static bool explaining(Decision *d)
{
    return d->memory->explanation != 0;
}
__attribute__((format(printf, 2, 3))) static void note(Decision *d, const char *format, ...)
{
    BehaviourExplanation *e = d->memory->explanation;
    if (e->step_count == array_count(e->steps))
        return;
    LongText text;
    va_list values;
    va_start(values, format);
    vsnprintf(text.chars, sizeof(text.chars), format, values);
    va_end(values);
    e->steps[e->step_count++] = copy_text(e->arena, text.chars);
}
static LongText describe(Decision *d, const Place *place)
{
    return describe_place(place, d->places->climate, &d->animal->options);
}

static Place surface_place(f64 shade_percent, const Posture *posture);
static Place refuge_place(Decision *d, const Microhabitat *refuge, bool dry);
static Place water_place(Decision *d, f64 depth_fraction);
// false for a dry pond, or one under ice the animal cannot enter
static bool available(Decision *d, const Hour *h, const Place *place);
static BehaviourOption predict(Decision *d, const Hour *hour, const Place *place);
static BehaviourOption predict_steady(Decision *d, const Hour *hour, const Place *place);
static bool acceptable(const BehaviourOption *option);
static LongText verdict(Decision *d, const BehaviourOption *option);
static LongText period_of(Decision *d, u64 hour);
static bool better(Decision *d, const BehaviourOption *a, const BehaviourOption *b); // strictly
// true when the place meets the targets
static bool consider_place(Decision *d, Search *search, const Hour *hour, const Place *place, BehaviourOption *result);
// the current place if as good as the best
static Place best_or_current(Decision *d, const Search *search, const Hour *hour);
static bool can_shelter(Decision *d);
// dry: the water-conserving posture in retreats. False when no refuge, or none meets the
// targets (first_in_range).
static bool choose_shelter(Decision *d, Search *search, const Hour *hour, bool dry, bool usual_first, Place *chosen);
static Place shelter(Decision *d, const Hour *hour);
static Place choose(Decision *d, u64 hour, f64 time_s, f64 next_time_s, f64 temperature_core_C, f64 body_mass_kg,
                    const Place *current, f64 time_since_contact_s, const BodyNodes *nodes);
// target_range options; true when one meets the targets. usual: the usual place's option, if
// predicted; dry: set when short of water there
static bool surface_options(Decision *d, Search *search, const Hour *hour, const BehaviourOption *usual, Place *chosen,
                            bool *dry);
static bool water_options(Decision *d, Search *search, const Hour *hour, const BehaviourOption *usual, Place *chosen,
                          bool *dry);
static bool in_active_period(Decision *d, u64 hour);
static f64 soil_temperature_C(Decision *d, const Microhabitat *retreat, u64 hour);
static bool in_threshold_active_period(Decision *d, u64 hour); // with NicheMapR's crepuscular rule
static Place burrow_by_soil_temperature(Decision *d, u64 hour);
static Place choose_by_thresholds(Decision *d, const Hour *hour);

#endif
