// The shelters of both rule sets (behaviour_shelter: first_in_range, the first refuge that meets
// the targets, the refuges in their order and the retreats from the shallowest to the deepest;
// wettest, when water is short; thresholds, NicheMapR's retreat by its soil temperature,
// retreat_by_soil_temperature), and a body state for dry when the animal is still short of water
// there.

#include "decision.h"
#include "../base/types.h"

#include <assert.h>
#include <math.h>

#include "../base/numbers.h"
#include "../environment/conditions.h"
#include "../environment/microhabitats.h"

const f64 wettest_tie_J_kg = 0.01;

static Choice refuge_choice(Decision *decision, const Microhabitat *refuge)
{
    Choice choice = {};
    choice.place.microhabitat = *refuge;
    choice.posture = decision->animal->usual_posture;
    if (refuge->kind == MicrohabitatKind_water)
    {
        choice.place.water_depth_fraction = decision->animal->parameters.water_depth_fraction;
    }
    return choice;
}

static Choice retreat_by_soil_temperature(Decision *decision, u64 hour)
{
    // NicheMapR's SELDEP.f: the shallowest retreat with soil within CT_min and
    // CT_max - (CT_max - VT_max) / 2, else the deepest (at each depth, the grounds in the order of
    // retreat_ground; the deepest of the last)
    const f64 lowest = decision->animal->parameters.temperature_critical_min_C;
    const f64 highest = decision->animal->parameters.temperature_critical_max_C -
                        0.5 * (decision->animal->parameters.temperature_critical_max_C -
                               decision->animal->parameters.temperature_voluntary_max_C);
    Choice choice = {};
    choice.posture = decision->animal->usual_posture;
    choice.place.microhabitat = decision->rules->retreats[decision->rules->retreat_count - 1];
    if (is_explaining(decision))
    {
        note(decision,
             "shelter (behaviour_shelter = thresholds, NicheMapR's SELDEP.f): the shallowest retreat whose soil is "
             "between CT_min %s and CT_max - (CT_max - VT_max) / 2 = %s, or the deepest",
             degrees_text(lowest).chars, degrees_text(highest).chars);
    }
    bool found = false;
    for (u64 retreat_index = 0; retreat_index < decision->rules->retreat_count; ++retreat_index)
    {
        const Microhabitat *retreat = &decision->rules->retreats[retreat_index];
        const f64 soil = retreat_temperature_C(decision->habitat->microclimate, retreat, hour);
        const bool within = soil > lowest && soil < highest;
        if (is_explaining(decision))
        {
            Choice at = choice;
            at.place.microhabitat = *retreat;
            note(decision, "  %s: soil %s%s", choice_words(decision, &at).chars, degrees_text(soil).chars,
                 within ? ", within: it takes it" : ", outside");
        }
        if (within)
        {
            choice.place.microhabitat = *retreat;
            found = true;
            break;
        }
    }
    if (is_explaining(decision) && !found)
    {
        note(decision, "  none is within: the deepest, %s", choice_words(decision, &choice).chars);
    }
    return choice;
}

static bool can_shelter(Decision *decision)
{
    return decision->animal->options.behaviour_shelter == BehaviourShelter_thresholds
               ? decision->rules->retreat_count > 0
               : decision->rules->refuge_count > 0;
}

static bool try_refuge(Decision *decision, OptionSearch *search, const HourState *hour_state, const Choice *choice)
{
    if (!is_available(decision, hour_state, choice))
    {
        if (is_explaining(decision))
        {
            note(decision, "  %s: not available (the pond is dry, or under ice)", choice_words(decision, choice).chars);
        }
        return false;
    }
    PredictedChoice option = {};
    const bool meets = consider_choice(decision, search, hour_state, choice, &option);
    if (is_explaining(decision))
    {
        note(decision, "  %s: %s%s", choice_words(decision, choice).chars, option_verdict(decision, &option).chars,
             meets ? ": it takes it" : "");
    }
    return meets;
}

struct RankedRefuge
{
    Choice choice;
    f64 outside_C, potential_J_kg;
};

static RankedRefuge rank_refuge(Decision *decision, OptionSearch *search, const HourState *hour_state,
                                const Choice *choice, f64 lowest, f64 highest)
{
    PredictedChoice option = {};
    consider_choice(decision, search, hour_state, choice, &option);
    const f64 temperature_C = option.temperature_predicted_C;
    f64 potential = conditions_at(decision->habitat, decision->cache, &choice->place, hour_state->conditions_time_s)
                        .soil_water_potential_J_kg;
    if (isnan(potential))
    {
        potential = -INFINITY;
    }
    const f64 outside = maximum(maximum(lowest - temperature_C, 0.0), temperature_C - highest);
    if (is_explaining(decision))
    {
        const ShortText by = decimal_text(outside, 2), water = decimal_text(potential, 1);
        note(decision, "  %s: predicted %s, %s%s%s, soil water potential %s%s", choice_words(decision, choice).chars,
             degrees_text(temperature_C).chars,
             outside > 0.0 ? "outside the critical limits by " : "within the critical limits",
             outside > 0.0 ? by.chars : "", outside > 0.0 ? " C" : "", isfinite(potential) ? water.chars : "not given",
             isfinite(potential) ? " J/kg" : "");
    }
    return RankedRefuge{*choice, outside, potential};
}

// strictly better: closer to within the critical temperatures, then wetter
static bool better_refuge(const RankedRefuge *a, const RankedRefuge *b)
{
    if (fabs(a->outside_C - b->outside_C) > thermal_tie_C)
    {
        return a->outside_C < b->outside_C;
    }
    return a->potential_J_kg > b->potential_J_kg + wettest_tie_J_kg;
}

// Sheltered in a retreat and still short of water there (no depth avoids it): its first body state
// for dry (when=dry), when that does better (regulation_priority).
static Choice conserve_water(Decision *decision, OptionSearch *search, const HourState *hour_state,
                             const Choice *chosen)
{
    const Animal *animal = decision->animal;
    if (chosen->place.microhabitat.kind != MicrohabitatKind_retreat || !animal->parameters.hydroregulation)
    {
        return *chosen;
    }
    u64 dry_state = animal->options.body_states.count;
    for (u64 i = 0; i < animal->options.body_states.count && dry_state == animal->options.body_states.count; ++i)
    {
        dry_state = animal->options.body_states.states[i].when_dry ? i : dry_state;
    }
    if (dry_state == animal->options.body_states.count || chosen->posture.body_state == dry_state)
    {
        return *chosen;
    }
    PredictedChoice option = {};
    consider_choice(decision, search, hour_state, chosen, &option);
    if (!(option.hydration_shortfall > 0.0))
    {
        return *chosen;
    }
    Choice conserving = *chosen;
    conserving.posture.body_state = dry_state;
    PredictedChoice conserving_option = {};
    decision->step = "retreat: body state for dry";
    consider_choice(decision, search, hour_state, &conserving, &conserving_option);
    const bool better = is_better(decision, &conserving_option, &option);
    if (is_explaining(decision))
    {
        note(decision, "still short of water in the retreat: in its body state %s %s",
             animal->options.body_states.states[dry_state].name,
             better ? "it does better, and takes it" : "it does no better, and keeps its body state");
    }
    return better ? conserving : *chosen;
}

// False when no refuge, or none meets the targets (first_in_range).
static bool choose_shelter(Decision *decision, OptionSearch *search, const HourState *hour_state, bool usual_first,
                           Choice *chosen)
{
    if (is_explaining(decision) && decision->rules->refuge_count == 0)
    {
        note(decision, "it has no refuges (refuges is empty)");
    }
    // its usual place first, when that is a shelter
    const bool usual_shelter_first =
        usual_first && decision->rules->usual_choice.place.microhabitat.kind != MicrohabitatKind_surface;
    switch (decision->animal->options.behaviour_shelter)
    {
        case BehaviourShelter_first_in_range:
        {
            decision->step = "refuge (first_in_range)";
            if (is_explaining(decision) && decision->rules->refuge_count > 0)
            {
                note(decision,
                     "shelter (behaviour_shelter = first_in_range): the first refuge, in the order of refuges, that "
                     "meets the targets%s",
                     usual_shelter_first ? ", its usual place first" : "");
            }
            if (usual_shelter_first && try_refuge(decision, search, hour_state, &decision->rules->usual_choice))
            {
                *chosen = decision->rules->usual_choice;
                return true;
            }
            for (u64 refuge_index = 0; refuge_index < decision->rules->refuge_count; ++refuge_index)
            {
                const Microhabitat *refuge = &decision->rules->refuges[refuge_index];
                const Choice choice = refuge_choice(decision, refuge);
                if (try_refuge(decision, search, hour_state, &choice))
                {
                    *chosen = choice;
                    return true;
                }
            }
            if (is_explaining(decision) && decision->rules->refuge_count > 0)
            {
                note(decision, "no refuge meets the targets");
            }
            return false;
        }
        case BehaviourShelter_wettest:
        {
            // ranked by d_CT = max(CT_min - T(t + dt), 0, T(t + dt) - CT_max), then by -Psi_soil
            // (no soil water given: the driest). Psi_soil, not the hour's water gain: over days
            // the animal comes to equilibrium with its soil.
            Choice *candidates = push_array(decision->memory->arena, Choice, decision->rules->refuge_count + 1);
            u64 place_count = 0;
            if (usual_shelter_first && is_available(decision, hour_state, &decision->rules->usual_choice))
            {
                candidates[place_count++] = decision->rules->usual_choice;
            }
            for (u64 refuge_index = 0; refuge_index < decision->rules->refuge_count; ++refuge_index)
            {
                const Microhabitat *refuge = &decision->rules->refuges[refuge_index];
                const Choice choice = refuge_choice(decision, refuge);
                if (is_available(decision, hour_state, &choice))
                {
                    candidates[place_count++] = choice;
                }
            }
            if (place_count == 0)
            {
                return false;
            }
            const f64 lowest = decision->animal->parameters.temperature_critical_min_C,
                      highest = decision->animal->parameters.temperature_critical_max_C;
            decision->step = "refuge (wettest)";
            if (is_explaining(decision))
            {
                note(decision,
                     "shelter (behaviour_shelter = wettest): the refuge with the wettest soil among those whose "
                     "predicted temperature is between CT_min %s and CT_max %s (outside them, the closest to them); "
                     "ties within %g C and %g J/kg keep it where it is",
                     degrees_text(lowest).chars, degrees_text(highest).chars, thermal_tie_C, wettest_tie_J_kg);
            }
            RankedRefuge best = rank_refuge(decision, search, hour_state, &candidates[0], lowest, highest),
                         current = best;
            bool have_current = same_choice(&candidates[0], &hour_state->current);
            for (u64 i = 1; i < place_count; ++i)
            {
                const RankedRefuge ranked = rank_refuge(decision, search, hour_state, &candidates[i], lowest, highest);
                if (better_refuge(&ranked, &best))
                {
                    best = ranked;
                }
                if (same_choice(&candidates[i], &hour_state->current))
                {
                    current = ranked;
                    have_current = true;
                }
            }
            *chosen = have_current && !better_refuge(&best, &current) ? hour_state->current : best.choice;
            if (is_explaining(decision))
            {
                note(decision, "%s%s",
                     same_choice(chosen, &hour_state->current) && !same_choice(&best.choice, &hour_state->current)
                         ? "staying where it is is as good as the wettest: it stays, "
                         : "the wettest: ",
                     choice_words(decision, chosen).chars);
            }
            return true;
        }
        case BehaviourShelter_thresholds:
        {
            if (decision->rules->retreat_count == 0)
            {
                if (is_explaining(decision))
                {
                    note(decision, "shelter (behaviour_shelter = thresholds): it has no retreats");
                }
                return false;
            }
            *chosen = retreat_by_soil_temperature(decision, hour_state->hour);
            return true;
        }
        case BehaviourShelter_count:
        {
            assert(false && "not a behaviour_shelter value");
            break;
        }
    }
    return false;
}

static Choice shelter_choice(Decision *decision, OptionSearch *search, const HourState *hour_state, bool usual_first)
{
    OptionSearch own = {}; // none given: a search of its own
    search = search ? search : &own;
    Choice chosen = {};
    if (!choose_shelter(decision, search, hour_state, usual_first, &chosen))
    {
        chosen = best_or_current(decision, search, hour_state); // without refuges: stays
    }
    return conserve_water(decision, search, hour_state, &chosen);
}
