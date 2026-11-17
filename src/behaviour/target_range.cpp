// behaviour_active = "target_range": the first option that meets the targets (the target range of
// the body temperature, the hydration target) is taken, in order: the usual place, the active
// places (the surface: its shade and postures, to the edge of the range; the water: its depths),
// else a shelter (shelter.cpp).

#include "decision.h"
#include "../base/types.h"

#include <math.h>

#include "../base/numbers.h"
#include "../numerics/root_finding.h"

const f64 shade_tolerance_percent = 0.5;
const f64 depth_tolerance_fraction = 0.005; // of the pond depth

static Choice water_choice(Decision *decision, f64 depth_fraction)
{
    Choice choice = {};
    choice.place.microhabitat.kind = MicrohabitatKind_water;
    choice.place.water_depth_fraction = depth_fraction;
    choice.posture = decision->animal->usual_posture;
    return choice;
}

static bool take_choice(Choice *chosen, const Choice *choice)
{
    *chosen = *choice;
    return true;
}

// predicted T at a trial shade or depth minus the edge of the target range; keeps the trial value
// and its option
struct EdgeSearch
{
    Decision *decision;
    OptionSearch *search;
    const HourState *hour_state;
    const Posture *posture;
    f64 edge_C;
    f64 at;               // the last trial shade or depth
    PredictedChoice last; // and its option
};

static f64 shade_excess(void *data, f64 shade)
{
    EdgeSearch *edge_search = (EdgeSearch *)data;
    const Choice shaded = surface_choice(shade, edge_search->posture);
    edge_search->at = shade;
    consider_choice(edge_search->decision, edge_search->search, edge_search->hour_state, &shaded, &edge_search->last);
    return edge_search->last.temperature_predicted_C - edge_search->edge_C;
}

static f64 depth_excess(void *data, f64 depth)
{
    EdgeSearch *edge_search = (EdgeSearch *)data;
    const Choice at_depth = water_choice(edge_search->decision, depth);
    edge_search->at = depth;
    consider_choice(edge_search->decision, edge_search->search, edge_search->hour_state, &at_depth, &edge_search->last);
    return edge_search->last.temperature_predicted_C - edge_search->edge_C;
}

// The range of an edge search (the shade, or the depth in water), and how the explanation names
// it: the step ("4. the shade"), the range ("the minimum 0.0% and the maximum 90.0% of the
// hour"), the quantity, its ends ("the minimum shade") and the unit of the tolerance.
struct EdgeRange
{
    RootFunction *excess; // shade_excess or depth_excess
    f64 lower, upper, tolerance;
    const char *step, *quantity, *lower_end, *upper_end, *unit;
    LongText range_text;
};

// The value of the range with T(t + dt) at the edge of the targets (T_high when hot, T_low
// when cold), by Brent's method, then the ends of the range; true when one meets the targets.
static bool take_edge(EdgeSearch *edge_search, const EdgeRange *range, bool hot, Choice *chosen)
{
    Decision *decision = edge_search->decision;
    const f64 at_lower = range->excess(edge_search, range->lower);
    const PredictedChoice lower_option = edge_search->last;
    const f64 at_upper = range->excess(edge_search, range->upper);
    const PredictedChoice upper_option = edge_search->last;
    if (is_explaining(decision))
    {
        note(decision, "%s, between %s, at which the predicted temperature is at the %s edge, %s: at %s %s, at %s %s",
             range->step, range->range_text.chars, hot ? "upper" : "lower", degrees_text(edge_search->edge_C).chars,
             range->lower_end, degrees_text(lower_option.temperature_predicted_C).chars, range->upper_end,
             degrees_text(upper_option.temperature_predicted_C).chars);
    }
    if (at_lower * at_upper < 0.0)
    {
        const f64 value =
            brent_root(range->excess, edge_search, range->lower, at_lower, range->upper, at_upper, range->tolerance);
        if (edge_search->at != value)
        {
            range->excess(edge_search, value);
        }
        const bool meets = meets_targets(&edge_search->last);
        if (is_explaining(decision))
        {
            note(decision, "  found by Brent's method (to %g%s): %s: %s%s", range->tolerance, range->unit,
                 choice_words(decision, &edge_search->last.choice).chars,
                 option_verdict(decision, &edge_search->last).chars, meets ? ": it takes it" : "");
        }
        if (meets)
        {
            return take_choice(chosen, &edge_search->last.choice);
        }
    }
    else if (is_explaining(decision))
    {
        note(decision, "  not bracketed: no %s in the range brings it to the edge", range->quantity);
    }
    const PredictedChoice *const ends[] = {&lower_option, &upper_option};
    const char *const end_names[] = {range->lower_end, range->upper_end};
    for (u64 i = 0; i < array_count(ends); ++i)
    {
        if (meets_targets(ends[i]))
        {
            if (is_explaining(decision))
            {
                note(decision, "  %s meets the targets: it takes it", end_names[i]);
            }
            return take_choice(chosen, &ends[i]->choice);
        }
    }
    return false;
}

// 2. staying: the prediction at `base` (that of step 1 when it is the usual place); true when it
// meets the targets. The explanation names where it is ("at the surface") and how it gets
// there ("staying where it is, ").
static bool stays(Decision *decision, OptionSearch *search, const HourState *hour_state, const PredictedChoice *usual,
                  const Choice *base, const char *where, const char *how, PredictedChoice *base_option)
{
    if (usual && same_choice(base, &decision->rules->usual_choice))
    {
        *base_option = *usual;
        if (is_explaining(decision))
        {
            note(decision, "2. %s, staying: %s is its usual place, predicted in step 1", where,
                 choice_words(decision, base).chars);
        }
        return false;
    }
    const bool meets = consider_choice(decision, search, hour_state, base, base_option);
    if (is_explaining(decision))
    {
        note(decision, "2. %s, %s%s: %s%s", where, how, choice_words(decision, base).chars,
             option_verdict(decision, base_option).chars, meets ? ": it takes it" : "");
    }
    return meets;
}

// beyond the target temperatures by more than thermal_tolerance_C, with thermoregulation
static bool too_hot(const Decision *decision, const PredictedChoice *option)
{
    return decision->animal->parameters.thermoregulation &&
           option->temperature_predicted_C > decision->rules->target_high_C + thermal_tolerance_C;
}
static bool too_cold(const Decision *decision, const PredictedChoice *option)
{
    return decision->animal->parameters.thermoregulation &&
           option->temperature_predicted_C < decision->rules->target_low_C - thermal_tolerance_C;
}

// the surface's and the water's options; true when one meets the targets. usual: the usual place's
// option, if predicted
static bool try_surface_places(Decision *decision, OptionSearch *search, const HourState *hour_state,
                               const PredictedChoice *usual, Choice *chosen)
{
    const Choice *current = &hour_state->current;
    // 2. staying (from elsewhere: the shade of the parameters)
    const bool at_surface = current->place.microhabitat.kind == MicrohabitatKind_surface;
    const Choice base = at_surface ? *current : choice_on_dry_pond(decision->animal);
    PredictedChoice base_option = {};
    decision->step = "2 surface: stay";
    if (stays(decision, search, hour_state, usual, &base, "at the surface",
              at_surface ? "staying where it is, " : "from elsewhere, ", &base_option))
    {
        return take_choice(chosen, &base);
    }
    const bool hot = too_hot(decision, &base_option), cold = too_cold(decision, &base_option);
    const bool short_of_water = decision->animal->parameters.hydroregulation && base_option.hydration_shortfall > 0.0;

    // 3. the orientation of the need, with each body state whose `when` answers an unmet need
    // (else the orientation alone); step 4 uses the first of these postures
    Orientation orientation = base.posture.orientation;
    const bool orientable = orientation_matters(&decision->animal->options);
    if (orientable)
    {
        if (hot)
        {
            orientation = Orientation_parallel_to_sun;
        }
        if (cold)
        {
            orientation = Orientation_normal_to_sun;
        }
    }
    const Animal *animal = decision->animal;
    Posture *postures = push_array(decision->memory->arena, Posture, animal->options.body_states.count + 1);
    u64 posture_count = 0;
    for (u64 i = 0; i < animal->options.body_states.count; ++i)
    {
        const BodyState *state = &animal->options.body_states.states[i];
        if ((hot && state->when_hot) || (cold && state->when_cold) || (short_of_water && state->when_dry))
        {
            Posture candidate = {};
            candidate.orientation = orientation;
            candidate.body_state = i;
            postures[posture_count++] = candidate;
        }
    }
    if (posture_count == 0)
    {
        Posture candidate = base.posture;
        candidate.orientation = orientation;
        postures[posture_count++] = candidate;
    }
    const Posture posture = postures[0];
    decision->step = "3 surface: posture";
    bool tried = false;
    for (u64 k = 0; k < posture_count; ++k)
    {
        const Posture *candidate = &postures[k];
        if (same_posture(candidate, &base.posture))
        {
            continue;
        }
        tried = true;
        Choice choice = base;
        choice.posture = *candidate;
        PredictedChoice option = {};
        const bool meets = consider_choice(decision, search, hour_state, &choice, &option);
        if (is_explaining(decision))
        {
            note(decision, "3. a posture, %s: %s%s", choice_words(decision, &choice).chars,
                 option_verdict(decision, &option).chars, meets ? ": it takes it" : "");
        }
        if (meets)
        {
            return take_choice(chosen, &choice);
        }
    }
    if (!tried && is_explaining(decision))
    {
        note(decision, "3. no other posture to try%s",
             (hot || cold) && !orientable ? " (the orientation does not matter with silhouette = zenith)" : "");
    }

    // 4. the shade s with T(t + dt; s) = T_high (hot) or T_low (cold)
    const Microclimate *climate = decision->habitat->microclimate;
    const f64 shade_min = climate->shade_min_percent.values[hour_state->hour],
              shade_max = climate->shade_max_percent.values[hour_state->hour];
    decision->step = "4 surface: shade";
    if (shade_max > shade_min && (hot || cold))
    {
        const f64 edge = hot ? decision->rules->target_high_C : decision->rules->target_low_C;
        EdgeSearch edge_search = {decision, search, hour_state, &posture, edge, NAN, {}};
        EdgeRange range = {shade_excess,
                           shade_min,
                           shade_max,
                           shade_tolerance_percent,
                           "4. the shade",
                           "shade",
                           "the minimum shade",
                           "the maximum shade",
                           "%",
                           {}};
        snprintf(range.range_text.chars, sizeof(range.range_text.chars),
                 "the minimum %s%% and the maximum %s%% of the hour", decimal_text(shade_min, 1).chars,
                 decimal_text(shade_max, 1).chars);
        return take_edge(&edge_search, &range, hot, chosen);
    }
    if (shade_max > shade_min && short_of_water)
    {
        const Choice choice = surface_choice(shade_max, &posture);
        PredictedChoice option = {};
        const bool meets = consider_choice(decision, search, hour_state, &choice, &option);
        if (is_explaining(decision))
        {
            note(decision, "4. short of water only: the maximum shade, %s: %s%s", choice_words(decision, &choice).chars,
                 option_verdict(decision, &option).chars, meets ? ": it takes it" : "");
        }
        return meets && take_choice(chosen, &choice);
    }
    if (is_explaining(decision))
    {
        if (shade_max > shade_min)
        {
            note(decision, "4. the shade is not tried (neither too hot, too cold nor short of water)");
        }
        else
        {
            note(decision, "4. the shade cannot change this hour (minimum and maximum shade %s%%)",
                 decimal_text(shade_min, 1).chars);
        }
    }
    return false;
}

static bool try_water_places(Decision *decision, OptionSearch *search, const HourState *hour_state,
                             const PredictedChoice *usual, Choice *chosen)
{
    const BehaviourRules *rules = decision->rules;
    const Choice water = water_choice(decision, rules->water_depth_fraction_min);
    if (!is_available(decision, hour_state, &water))
    {
        if (is_explaining(decision))
        {
            note(decision, "2. in the water: not available (the pond is dry, or under ice)");
        }
        return false;
    }
    // 2. staying, at its depth within the range (from elsewhere: the usual depth)
    const Choice *current = &hour_state->current;
    const bool in_water = current->place.microhabitat.kind == MicrohabitatKind_water;
    const f64 depth = in_water ? minimum(maximum(current->place.water_depth_fraction, rules->water_depth_fraction_min),
                                         rules->water_depth_fraction_max)
                               : decision->animal->parameters.water_depth_fraction;
    const Choice base = water_choice(decision, depth);
    PredictedChoice base_option = {};
    decision->step = "2 water: stay";
    if (stays(decision, search, hour_state, usual, &base, "in the water",
              in_water ? "staying where it is, " : "from elsewhere, at its usual depth, ", &base_option))
    {
        return take_choice(chosen, &base);
    }
    const bool hot = too_hot(decision, &base_option), cold = too_cold(decision, &base_option);

    // 3. the depth d with T(t + dt; d) = T_high (hot) or T_low (cold)
    decision->step = "3 water: depth";
    if (rules->water_depth_fraction_max > rules->water_depth_fraction_min && (hot || cold))
    {
        const f64 edge = hot ? rules->target_high_C : rules->target_low_C;
        EdgeSearch edge_search = {decision, search, hour_state, 0, edge, NAN, {}};
        EdgeRange range = {depth_excess,
                           rules->water_depth_fraction_min,
                           rules->water_depth_fraction_max,
                           depth_tolerance_fraction,
                           "3. the depth",
                           "depth",
                           "the shallowest depth",
                           "the deepest depth",
                           "",
                           {}};
        snprintf(range.range_text.chars, sizeof(range.range_text.chars), "%s and %s (water_depth_range)",
                 decimal_text(rules->water_depth_fraction_min, 3).chars,
                 decimal_text(rules->water_depth_fraction_max, 3).chars);
        return take_edge(&edge_search, &range, hot, chosen);
    }
    if (is_explaining(decision))
    {
        note(decision, "%s",
             rules->water_depth_fraction_max > rules->water_depth_fraction_min
                 ? "3. the depth is not tried (neither too hot nor too cold)"
                 : "3. a single depth (water_depth_range): no thermoregulation in water");
    }
    return false;
}

static Choice choose_by_target_range(Decision *decision, const HourState *hour_state)
{
    if (is_explaining(decision))
    {
        if (decision->animal->parameters.thermoregulation)
        {
            note(decision,
                 "the target range of the body temperature: %s to %s (T_pref %s, VT_min %s, VT_max %s, "
                 "temperature_precision %s; met within %g C)",
                 degrees_text(decision->rules->target_low_C).chars, degrees_text(decision->rules->target_high_C).chars,
                 degrees_text(decision->animal->parameters.temperature_preferred_C).chars,
                 degrees_text(decision->animal->parameters.temperature_voluntary_min_C).chars,
                 degrees_text(decision->animal->parameters.temperature_voluntary_max_C).chars,
                 decimal_text(decision->animal->parameters.temperature_precision, 2).chars, thermal_tolerance_C);
        }
        if (decision->animal->parameters.hydroregulation)
        {
            if (decision->memory->recovering)
            {
                note(decision,
                     "the hydration target: %s (hydration_resume: it fell below hydration_voluntary_min %s and has "
                     "not yet recovered)",
                     decimal_text(hour_state->hydration_target, 3).chars,
                     decimal_text(decision->animal->parameters.hydration_voluntary_min, 3).chars);
            }
            else
            {
                note(decision, "the hydration target: %s (hydration_voluntary_min)",
                     decimal_text(hour_state->hydration_target, 3).chars);
            }
        }
        note(decision,
             "each option is predicted for the end of the hour, in the conditions of the middle of the hour; the "
             "first that meets the targets is taken (behaviour_active = target_range)");
    }

    OptionSearch search = {};

    Choice chosen = {};
    if (!in_active_period(decision, hour_state->hour))
    {
        if (is_explaining(decision))
        {
            note(decision, "the hour is not in an active period: it shelters");
        }
        return shelter_choice(decision, &search, hour_state, true);
    }
    if (is_explaining(decision))
    {
        note(decision, "the hour is in an active period");
    }

    // 1. the place of the parameters
    PredictedChoice default_option = {};
    const bool usual_available = is_available(decision, hour_state, &decision->rules->usual_choice);
    decision->step = "1 usual place";
    if (usual_available)
    {
        const bool meets =
            consider_choice(decision, &search, hour_state, &decision->rules->usual_choice, &default_option);
        if (is_explaining(decision))
        {
            note(decision, "1. its usual place, %s: %s%s", choice_words(decision, &decision->rules->usual_choice).chars,
                 option_verdict(decision, &default_option).chars, meets ? ": it goes (or stays) there" : "");
        }
        if (meets)
        {
            return decision->rules->usual_choice;
        }
    }
    else if (is_explaining(decision))
    {
        note(decision, "1. its usual place, %s: not available (the pond is dry, or under ice)",
             choice_words(decision, &decision->rules->usual_choice).chars);
    }

    // 2-4. the active places, in order
    const PredictedChoice *usual = usual_available ? &default_option : 0;
    for (u64 kind_index = 0; kind_index < decision->animal->options.active_places.count; ++kind_index)
    {
        const ActivePlace place_kind = (ActivePlace)decision->animal->options.active_places.values[kind_index];
        const bool found = place_kind == ActivePlace_surface
                               ? try_surface_places(decision, &search, hour_state, usual, &chosen)
                               : try_water_places(decision, &search, hour_state, usual, &chosen);
        if (found)
        {
            return chosen;
        }
    }

    // 5. shelter
    if (is_explaining(decision))
    {
        note(decision, "5. no place where it can be active meets the targets: it shelters");
    }
    return shelter_choice(decision, &search, hour_state, false);
}
