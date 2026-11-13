#include "behaviour.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

#include "../balance/skin_balance.h"
#include "../base/numbers.h"
#include "../base/profiler.h"
#include "decision.h"
#include "../environment/conditions.h"
#include "../numerics/root_finding.h"

// within this of the target range counts as in it (the shade is solved to this precision)
const f64 thermal_tolerance_C = 0.05;
const f64 shade_tolerance_percent = 0.5;
const f64 depth_tolerance_fraction = 0.005; // of the pond depth
// shortfalls closer than these are ties
const f64 thermal_tie_C = 0.05;
const f64 hydric_tie = 1e-4;
const f64 wettest_tie_J_kg = 0.01;

static LongText join(const TextList *words)
{
    LongText text = {};
    if (words->count == 0)
    {
        snprintf(text.chars, sizeof(text.chars), "none");
        return text;
    }
    u64 used = 0;
    for (u64 i = 0; i < words->count && used < sizeof(text.chars); ++i)
        used += (u64)maximum(
            snprintf(text.chars + used, sizeof(text.chars) - used, "%s%s", i ? ", " : "", words->texts[i]), 0);
    return text;
}

static LongText describe_choice(const Choice *choice, const Microclimate *climate, const ModelOptions *opts)
{
    LongText text = {};
    u64 used = 0;
    const Microhabitat *microhabitat = &choice->place.microhabitat;
    switch (microhabitat->kind)
    {
        case MicrohabitatKind_surface:
            used = (u64)snprintf(text.chars, sizeof(text.chars), "the surface at %.1f%% shade",
                                 choice->place.shade_percent);
            break;
        case MicrohabitatKind_retreat:
            used = (u64)snprintf(text.chars, sizeof(text.chars), "a retreat %g cm deep under %s ground",
                                 climate->depths_cm.values[microhabitat->soil_depth_index],
                                 microhabitat->shaded_ground ? "shaded" : "open");
            break;
        case MicrohabitatKind_water:
            used = (u64)snprintf(text.chars, sizeof(text.chars), "the water at depth fraction %.3f",
                                 choice->place.water_depth_fraction);
            break;
        case MicrohabitatKind_count:
            assert(false && "not a microhabitat");
            break;
    }
    const char *orientation = "";
    switch (choice->posture.orientation)
    {
        case Orientation_average:
            break;
        case Orientation_normal_to_sun:
            orientation = ", normal to the sun";
            break;
        case Orientation_parallel_to_sun:
            orientation = ", parallel to the sun";
            break;
        case Orientation_count:
            assert(false && "not an orientation");
            break;
    }
    const char *state = "";
    if (choice->posture.body_state != 0)
    {
        assert(choice->posture.body_state < opts->body_state_count);
        state = opts->body_states[choice->posture.body_state].name;
    }
    if (used < sizeof(text.chars))
        snprintf(text.chars + used, sizeof(text.chars) - used, "%s%s%s", orientation, state[0] ? ", " : "", state);
    return text;
}

static bool same_soil(const Place *a, const Place *b)
{
    return a->microhabitat.kind == b->microhabitat.kind &&
           a->microhabitat.soil_depth_index == b->microhabitat.soil_depth_index &&
           a->microhabitat.shaded_ground == b->microhabitat.shaded_ground;
}

static bool same_choice(const Choice *a, const Choice *b)
{
    return same_place(&a->place, &b->place) && same_posture(&a->posture, &b->posture);
}

static BehaviourRules make_behaviour_rules(const Parameters *pars, const Animal *animal, const Habitat *habitat)
{
    BehaviourRules rules = {};
    rules.water_depth_max = 1.0;
    rules.active_at_surface = true;
    const Microclimate *climate = habitat->microclimate;
    rules.default_choice.place.microhabitat = parse_microhabitat(pars->microhabitat, climate, 0);
    rules.default_choice.place.shade_percent = pars->shade_percent;
    rules.default_choice.place.water_depth_fraction = pars->water_depth_fraction;
    rules.default_choice.posture = animal->default_posture;
    if (rules.default_choice.place.microhabitat.kind == MicrohabitatKind_surface)
        check_shade(climate, pars->shade_percent);
    if (failed())
        return {};

    const Numbers *range = &pars->water_depth_range;
    if (range->count != 2 ||
        !(0.0 <= range->values[0] && range->values[0] <= range->values[1] && range->values[1] <= 1.0))
    {
        fail("water_depth_range must be two depth fractions, 0 <= shallowest <= deepest <= 1");
        return {};
    }
    rules.water_depth_min = range->values[0];
    rules.water_depth_max = range->values[1];
    if (!(pars->water_depth_fraction >= rules.water_depth_min && pars->water_depth_fraction <= rules.water_depth_max))
    {
        fail("water_depth_fraction must be within water_depth_range");
        return {};
    }
    const ModelOptions *opts = &animal->options;
    rules.active_at_surface = has(&opts->active_places, ActivePlace_surface);
    rules.active_in_water = has(&opts->active_places, ActivePlace_water);
    if (rules.active_in_water && !climate_has_water(climate))
    {
        fail("active_places: water needs the water temperature in the microclimate");
        return {};
    }
    if (!rules.active_at_surface && rules.default_choice.place.microhabitat.kind == MicrohabitatKind_surface &&
        (pars->thermoregulation || pars->hydroregulation))
    {
        fail("an animal that is not active at the surface (active_places) needs another usual place (microhabitat)");
        return {};
    }
    if (rules.active_in_water && opts->behaviour_active == BehaviourActive_thresholds)
    {
        fail("the threshold rules (behaviour_active = thresholds) are for the surface: active_places must be "
             "surface");
        return {};
    }

    const OptionList *refuges = &animal->options.refuges;
    // retreat_depths_cm empty: every soil depth below the surface
    f64 depths[64];
    u64 depth_count = 0;
    if (has(refuges, Refuge_soil))
    {
        if (pars->retreat_depths_cm.count > array_count(depths))
        {
            fail("retreat_depths_cm: at most %d depths", (s32)array_count(depths));
            return {};
        }
        if (pars->retreat_depths_cm.count == 0)
        {
            depth_count = soil_depths_below_surface(climate, depths, array_count(depths));
        }
        else
        {
            depth_count = pars->retreat_depths_cm.count;
            memcpy(depths, pars->retreat_depths_cm.values, depth_count * sizeof(f64));
        }
    }
    sort_increasing(depths, depth_count);
    for (u64 i = 0; i < depth_count; ++i)
    {
        f64 depth = depths[i];
        if (depth <= 0.0)
        {
            fail("retreat_depths_cm: retreats must be below the surface");
            return {};
        }
        const u64 soil_depth_index = find_soil_depth_index(climate, depth, "retreat_depths_cm");
        for (u64 ground_index = 0; ground_index < animal->options.retreat_ground.count; ++ground_index)
        {
            u32 ground = animal->options.retreat_ground.values[ground_index];
            if (ground == RetreatGround_shaded && !shaded_ground_available(climate))
                return {};
            Microhabitat retreat = {};
            retreat.kind = MicrohabitatKind_retreat;
            retreat.shaded_ground = ground == RetreatGround_shaded;
            retreat.soil_depth_index = soil_depth_index;
            if (rules.retreat_count == array_count(rules.retreats))
            {
                fail("retreat_depths_cm: at most %d retreats (depths times grounds)", (s32)array_count(rules.retreats));
                return {};
            }
            rules.retreats[rules.retreat_count++] = retreat;
        }
    }

    for (u64 refuge_index = 0; refuge_index < refuges->count; ++refuge_index)
    {
        u32 refuge = refuges->values[refuge_index];
        if (refuge == Refuge_soil)
        {
            if (rules.refuge_count + rules.retreat_count > array_count(rules.refuges))
            {
                fail("refuges: at most %d refuges", (s32)array_count(rules.refuges));
                return {};
            }
            for (u64 i = 0; i < rules.retreat_count; ++i)
                rules.refuges[rules.refuge_count++] = rules.retreats[i];
        }
        else
        {
            if (!climate_has_water(climate))
            {
                fail("refuges: water needs the water temperature in the microclimate");
                return {};
            }
            Microhabitat water = {};
            water.kind = MicrohabitatKind_water;
            if (rules.refuge_count == array_count(rules.refuges))
            {
                fail("refuges: at most %d refuges", (s32)array_count(rules.refuges));
                return {};
            }
            rules.refuges[rules.refuge_count++] = water;
        }
    }

    const f64 precision = pars->temperature_precision;
    if (!(precision >= 0.0 && precision <= 1.0))
    {
        fail("temperature_precision must be between 0 and 1");
        return {};
    }
    const f64 t_pref = pars->temperature_preferred_C;
    if (!(pars->temperature_voluntary_min_C <= t_pref && t_pref <= pars->temperature_voluntary_max_C))
    {
        fail("temperature_preferred_C must be between the voluntary minimum and maximum");
        return {};
    }
    if (!(pars->hydration_voluntary_min <= pars->hydration_resume))
    {
        fail("hydration_resume must be at least hydration_voluntary_min");
        return {};
    }
    rules.target_low_C = t_pref - (1.0 - precision) * (t_pref - pars->temperature_voluntary_min_C);
    rules.target_high_C = t_pref + (1.0 - precision) * (pars->temperature_voluntary_max_C - t_pref);
    return rules;
}

static Choice surface_choice(f64 shade_percent, const Posture *posture)
{
    Choice choice = {};
    choice.place.microhabitat.kind = MicrohabitatKind_surface;
    choice.place.microhabitat.soil_depth_index = 0;
    choice.place.shade_percent = shade_percent;
    choice.posture = *posture;
    return choice;
}

static Choice refuge_choice(Decision *decision, const Microhabitat *refuge, bool dry)
{
    Choice choice = {};
    choice.place.microhabitat = *refuge;
    choice.posture = decision->animal->default_posture;
    // in a retreat, short of water: the first body state with when=dry
    if (refuge->kind == MicrohabitatKind_retreat && dry)
    {
        const ModelOptions *opts = &decision->animal->options;
        for (u64 i = 0; i < opts->body_state_count; ++i)
        {
            if (opts->body_states[i].when_dry)
            {
                choice.posture.body_state = i;
                break;
            }
        }
    }
    if (refuge->kind == MicrohabitatKind_water)
        choice.place.water_depth_fraction = decision->animal->parameters.water_depth_fraction;
    return choice;
}

static Choice water_choice(Decision *decision, f64 depth_fraction)
{
    Choice choice = {};
    choice.place.microhabitat.kind = MicrohabitatKind_water;
    choice.place.water_depth_fraction = depth_fraction;
    choice.posture = decision->animal->default_posture;
    return choice;
}

static bool is_available(Decision *decision, const HourState *hour_state, const Choice *choice)
{
    if (choice->place.microhabitat.kind != MicrohabitatKind_water)
        return true;
    return climate_water_present(decision->habitat->microclimate, hour_state->index) &&
           !blocked_by_ice(decision->animal, decision->habitat->microclimate, hour_state->index, &hour_state->current,
                           choice);
}

static PredictedChoice predict(Decision *decision, const HourState *hour_state, const Choice *choice)
{
    TimeBlock("behaviour prediction");
    ++decision->memory->prediction_count;
    const f64 dt = hour_state->duration_s;
    const Conditions conditions =
        conditions_at(decision->habitat, decision->cache, &choice->place, hour_state->conditions_time_s);
    const f64 elapsed = hour_state->conditions_time_s - hour_state->time_s;
    const f64 contact =
        same_soil(&choice->place, &hour_state->current.place) ? hour_state->time_since_contact_s + elapsed : elapsed;
    // Eq. 7 linearised at T, dT/dt = (T_ss - T) / tau:
    //   T_ss = T + tau dT/dt,  T(t + dt) = T_ss + (T - T_ss) exp(-dt / tau)
    //   T_mean = T_ss + (T - T_ss) (tau / dt) (1 - exp(-dt / tau))
    const Fluxes now = fluxes(decision->animal, decision->inputs, &conditions, contact, hour_state->temperature_core_C,
                              hour_state->body_mass_kg, &choice->posture, true, 0, &hour_state->node_temperatures);
    const f64 tau = now.time_constant_s;
    f64 end_temperature = hour_state->temperature_core_C, mean_temperature = hour_state->temperature_core_C;
    f64 steady_temperature = hour_state->temperature_core_C;
    // the whole-body rate: the core alone lags behind the shell
    if (tau > 0.0 && isfinite(tau))
    {
        const f64 target = hour_state->temperature_core_C + tau * now.temperature_body_rate_K_s;
        steady_temperature = target;
        const f64 decay = exp(-dt / tau);
        end_temperature = target + (hour_state->temperature_core_C - target) * decay;
        mean_temperature = target + (hour_state->temperature_core_C - target) * (tau / dt) * (1.0 - decay);
    }
    // theta(t + dt) = (m + m_st dt) / W, m_st at T_mean
    const SkinGuess guess = guess_from(&now.skin);
    const Fluxes mean =
        fluxes(decision->animal, decision->inputs, &conditions, contact, mean_temperature, hour_state->body_mass_kg,
               &choice->posture, false, &guess, &hour_state->node_temperatures);
    PredictedChoice option = {};
    option.choice = *choice;
    option.temperature_predicted_C = end_temperature;
    option.temperature_steady_C = steady_temperature;
    option.hydration_predicted =
        (hour_state->body_mass_kg + mean.storage_kg_s * dt) / decision->animal->standard_mass_kg;
    // zero when the regulation is off
    option.temperature_shortfall_C = decision->animal->parameters.thermoregulation
                                         ? maximum(maximum(decision->rules->target_low_C - end_temperature, 0.0),
                                                   end_temperature - decision->rules->target_high_C)
                                         : 0.0;
    option.hydration_shortfall = decision->animal->parameters.hydroregulation
                                     ? maximum(hour_state->hydration_target - option.hydration_predicted, 0.0)
                                     : 0.0;
    if (is_explaining(decision))
    {
        BehaviourExplanation *explanation = decision->memory->explanation;
        if (explanation->option_count < array_count(explanation->options))
            explanation->options[explanation->option_count++] = {option, decision->step};
    }
    return option;
}

static PredictedChoice predict_steady_state(Decision *decision, const HourState *hour_state, const Choice *choice)
{
    TimeBlock("behaviour prediction");
    ++decision->memory->prediction_count;
    const Conditions conditions =
        conditions_at(decision->habitat, decision->cache, &choice->place, hour_state->conditions_time_s);
    const f64 contact = same_soil(&choice->place, &hour_state->current.place) ? hour_state->time_since_contact_s : 0.0;
    const Fluxes steady = fluxes_at_steady_state(decision->animal, decision->inputs, &conditions, hour_state->hydration,
                                                 contact, &choice->posture, hour_state->temperature_core_C);
    PredictedChoice option = {};
    option.choice = *choice;
    option.temperature_predicted_C = steady.temperature_core_C;
    option.temperature_steady_C = steady.temperature_core_C;
    option.hydration_predicted = hour_state->hydration;
    option.temperature_shortfall_C = 0.0;
    option.hydration_shortfall = 0.0;
    if (is_explaining(decision))
    {
        BehaviourExplanation *explanation = decision->memory->explanation;
        if (explanation->option_count < array_count(explanation->options))
            explanation->options[explanation->option_count++] = {option, decision->step};
    }
    return option;
}

static bool meets_targets(const PredictedChoice *option)
{
    return option->temperature_shortfall_C <= thermal_tolerance_C && option->hydration_shortfall <= 0.0;
}

static LongText verdict(Decision *decision, const PredictedChoice *option)
{
    LongText text = {};
    const s32 used =
        snprintf(text.chars, sizeof(text.chars), "predicted %s at the end of the hour (steady state %s), hydration %s",
                 degrees(option->temperature_predicted_C).chars, degrees(option->temperature_steady_C).chars,
                 number(option->hydration_predicted, 3).chars);
    char *rest = text.chars + used;
    const u64 room = sizeof(text.chars) - (u64)used;
    if (meets_targets(option))
    {
        snprintf(rest, room, "%s",
                 option->temperature_shortfall_C > 0.0 ? ": meets the targets (within the 0.05 C tolerance)"
                                                       : ": meets the targets");
        return text;
    }
    char thermal[64] = {}, hydric[64] = {};
    const bool misses_temperature = option->temperature_shortfall_C > 0.0,
               misses_water = option->hydration_shortfall > 0.0;
    if (misses_temperature)
        snprintf(thermal, sizeof(thermal), "%s %s C",
                 option->temperature_predicted_C > decision->rules->target_high_C ? "too hot by" : "too cold by",
                 number(option->temperature_shortfall_C, 2).chars);
    if (misses_water)
        snprintf(hydric, sizeof(hydric), "short of water by %s", number(option->hydration_shortfall, 4).chars);
    if (!misses_temperature && !misses_water) // NaN
        snprintf(rest, room, ": not a number");
    else if (misses_temperature && misses_water)
        snprintf(rest, room, ": %s and %s", thermal, hydric);
    else
        snprintf(rest, room, ": %s", misses_temperature ? thermal : hydric);
    return text;
}

// night: no global radiation; twilight: light with the sun below the horizon; else day
static ActivePeriod period_of_hour(const Microclimate *climate, u64 hour)
{
    if (climate->solar_global_W_m2.values[hour] <= 0.0)
        return ActivePeriod_night;
    if (climate->zenith_deg.values[hour] >= 90.0)
        return ActivePeriod_twilight;
    return ActivePeriod_day;
}

static LongText describe_period(Decision *decision, u64 hour)
{
    const Microclimate *climate = decision->habitat->microclimate;
    const char *period = active_period_names[period_of_hour(climate, hour)];
    LongText text = {};
    snprintf(text.chars, sizeof(text.chars), "%s (global radiation %.0f W/m2, zenith angle %.1f deg)", period,
             climate->solar_global_W_m2.values[hour], climate->zenith_deg.values[hour]);
    return text;
}

static bool is_better(Decision *decision, const PredictedChoice *a, const PredictedChoice *b)
{
    const bool hydration_first = decision->animal->options.regulation_priority == RegulationPriority_hydration;
    const f64 tie1 = hydration_first ? hydric_tie : thermal_tie_C;
    const f64 tie2 = hydration_first ? thermal_tie_C : hydric_tie;
    const f64 a1 = hydration_first ? a->hydration_shortfall : a->temperature_shortfall_C;
    const f64 b1 = hydration_first ? b->hydration_shortfall : b->temperature_shortfall_C;
    if (fabs(a1 - b1) > tie1)
        return a1 < b1;
    const f64 a2 = hydration_first ? a->temperature_shortfall_C : a->hydration_shortfall;
    const f64 b2 = hydration_first ? b->temperature_shortfall_C : b->hydration_shortfall;
    return a2 < b2 - tie2;
}

static bool consider_choice(Decision *decision, OptionSearch *search, const HourState *hour_state, const Choice *choice,
                            PredictedChoice *result)
{
    const PredictedChoice option = predict(decision, hour_state, choice);
    if (!search->have_best || is_better(decision, &option, &search->best))
    {
        search->best = option;
        search->have_best = true;
    }
    if (same_choice(choice, &hour_state->current))
    {
        search->current = option;
        search->have_current = true;
    }
    if (result)
        *result = option;
    return meets_targets(&option);
}

static Choice best_or_current(Decision *decision, const OptionSearch *search, const HourState *hour_state)
{
    if (!search->have_best)
    {
        if (is_explaining(decision))
            note(decision, "no option was predicted: it stays where it is");
        return hour_state->current;
    }
    const char *first = regulation_priority_names[decision->animal->options.regulation_priority];
    if (search->have_current && !is_better(decision, &search->best, &search->current))
    {
        if (is_explaining(decision))
        {
            note(decision,
                 "no option meets the targets; staying where it is is as good as the best (%s first, "
                 "regulation_priority; ties within 0.05 C and 1e-4 of hydration): it stays, %s",
                 first, verdict(decision, &search->current).chars);
        }
        return hour_state->current;
    }
    if (is_explaining(decision))
    {
        note(decision,
             "no option meets the targets: the best, with the smallest shortfall in %s (regulation_priority), then in "
             "the other need: %s, %s",
             first, describe(decision, &search->best.choice).chars, verdict(decision, &search->best).chars);
    }
    return search->best.choice;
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
            note(decision, "  %s: not available (the pond is dry, or under ice)", describe(decision, choice).chars);
        return false;
    }
    PredictedChoice option = {};
    const bool meets = consider_choice(decision, search, hour_state, choice, &option);
    if (is_explaining(decision))
        note(decision, "  %s: %s%s", describe(decision, choice).chars, verdict(decision, &option).chars,
             meets ? ": it takes it" : "");
    return meets;
}

struct RankedRefuge
{
    Choice place;
    f64 outside_C, potential_J_kg;
};

static RankedRefuge rank_refuge(Decision *decision, OptionSearch *search, const HourState *hour_state,
                                const Choice *choice, f64 lowest, f64 highest)
{
    PredictedChoice option = {};
    consider_choice(decision, search, hour_state, choice, &option);
    const f64 t = option.temperature_predicted_C;
    f64 potential = conditions_at(decision->habitat, decision->cache, &choice->place, hour_state->conditions_time_s)
                        .soil_water_potential_J_kg;
    if (isnan(potential))
        potential = -INFINITY;
    const f64 outside = maximum(maximum(lowest - t, 0.0), t - highest);
    if (is_explaining(decision))
    {
        const ShortText by = number(outside, 2), water = number(potential, 1);
        note(decision, "  %s: predicted %s, %s%s%s, soil water potential %s%s", describe(decision, choice).chars,
             degrees(t).chars, outside > 0.0 ? "outside the critical limits by " : "within the critical limits",
             outside > 0.0 ? by.chars : "", outside > 0.0 ? " C" : "", isfinite(potential) ? water.chars : "not given",
             isfinite(potential) ? " J/kg" : "");
    }
    return RankedRefuge{*choice, outside, potential};
}

// strictly better
static bool wetter(const RankedRefuge *a, const RankedRefuge *b)
{
    if (fabs(a->outside_C - b->outside_C) > thermal_tie_C)
        return a->outside_C < b->outside_C;
    return a->potential_J_kg > b->potential_J_kg + wettest_tie_J_kg;
}

static bool choose_shelter(Decision *decision, OptionSearch *search, const HourState *hour_state, bool dry,
                           bool usual_first, Choice *chosen)
{
    if (is_explaining(decision) && decision->rules->refuge_count == 0)
        note(decision, "it has no refuges (refuges is empty)");
    switch (decision->animal->options.behaviour_shelter)
    {
        case BehaviourShelter_first_in_range:
        {
            decision->step = "refuge (first_in_range)";
            if (is_explaining(decision) && decision->rules->refuge_count > 0)
            {
                note(decision,
                     "shelter (behaviour_shelter = first_in_range): the first refuge, in the order of refuges, that "
                     "meets the targets%s%s",
                     usual_first && decision->rules->default_choice.place.microhabitat.kind != MicrohabitatKind_surface
                         ? ", its usual place first"
                         : "",
                     dry ? "; in its first body state for dry in the retreats, being short of water" : "");
            }
            if (usual_first && decision->rules->default_choice.place.microhabitat.kind != MicrohabitatKind_surface &&
                try_refuge(decision, search, hour_state, &decision->rules->default_choice))
            {
                *chosen = decision->rules->default_choice;
                return true;
            }
            for (u64 refuge_index = 0; refuge_index < decision->rules->refuge_count; ++refuge_index)
            {
                const Microhabitat *refuge = &decision->rules->refuges[refuge_index];
                const Choice choice = refuge_choice(decision, refuge, dry);
                if (try_refuge(decision, search, hour_state, &choice))
                {
                    *chosen = choice;
                    return true;
                }
            }
            if (is_explaining(decision) && decision->rules->refuge_count > 0)
                note(decision, "no refuge meets the targets");
            return false;
        }
        case BehaviourShelter_wettest:
        {
            // ranked by d_CT = max(CT_min - T(t + dt), 0, T(t + dt) - CT_max), then by -Psi_soil
            // (no soil water given: the driest). Psi_soil, not the hour's water gain: over days
            // the animal comes to equilibrium with its soil.
            Choice *candidates = push_array(decision->memory->arena, Choice, decision->rules->refuge_count + 1);
            u64 place_count = 0;
            if (usual_first && decision->rules->default_choice.place.microhabitat.kind != MicrohabitatKind_surface &&
                is_available(decision, hour_state, &decision->rules->default_choice))
            {
                candidates[place_count++] = decision->rules->default_choice;
            }
            for (u64 refuge_index = 0; refuge_index < decision->rules->refuge_count; ++refuge_index)
            {
                const Microhabitat *refuge = &decision->rules->refuges[refuge_index];
                const Choice choice = refuge_choice(decision, refuge, dry);
                if (is_available(decision, hour_state, &choice))
                    candidates[place_count++] = choice;
            }
            if (place_count == 0)
                return false;
            const f64 lowest = decision->animal->parameters.temperature_critical_min_C,
                      highest = decision->animal->parameters.temperature_critical_max_C;
            decision->step = "refuge (wettest)";
            if (is_explaining(decision))
            {
                note(decision,
                     "shelter (behaviour_shelter = wettest): the refuge with the wettest soil among those whose "
                     "predicted temperature is between CT_min %s and CT_max %s (outside them, the closest to them); "
                     "ties within 0.05 C and 0.01 J/kg keep it where it is",
                     degrees(lowest).chars, degrees(highest).chars);
            }
            RankedRefuge best = rank_refuge(decision, search, hour_state, &candidates[0], lowest, highest),
                         current = best;
            bool have_current = same_choice(&candidates[0], &hour_state->current);
            for (u64 i = 1; i < place_count; ++i)
            {
                const RankedRefuge ranked = rank_refuge(decision, search, hour_state, &candidates[i], lowest, highest);
                if (wetter(&ranked, &best))
                    best = ranked;
                if (same_choice(&candidates[i], &hour_state->current))
                {
                    current = ranked;
                    have_current = true;
                }
            }
            *chosen = have_current && !wetter(&best, &current) ? hour_state->current : best.place;
            if (is_explaining(decision))
            {
                note(decision, "%s%s",
                     same_choice(chosen, &hour_state->current) && !same_choice(&best.place, &hour_state->current)
                         ? "staying where it is is as good as the wettest: it stays, "
                         : "the wettest: ",
                     describe(decision, chosen).chars);
            }
            return true;
        }
        case BehaviourShelter_thresholds:
            if (decision->rules->retreat_count == 0)
            {
                if (is_explaining(decision))
                    note(decision, "shelter (behaviour_shelter = thresholds): it has no retreats");
                return false;
            }
            *chosen = retreat_by_soil_temperature(decision, hour_state->index);
            return true;
        case BehaviourShelter_count:
            assert(false && "not a behaviour_shelter value");
            break;
    }
    return false;
}

static Choice shelter_choice(Decision *decision, const HourState *hour_state)
{
    OptionSearch search = {};
    Choice chosen = {};
    if (choose_shelter(decision, &search, hour_state, false, false, &chosen))
        return chosen;
    return best_or_current(decision, &search, hour_state);
}

static Choice decide(Decision *decision, u64 hour, f64 time_s, f64 next_time_s, f64 temperature_core_C,
                     f64 body_mass_kg, const Choice *current, f64 time_since_contact_s,
                     const NodeTemperatures *node_temperatures)
{
    HourState hour_state = {};
    hour_state.node_temperatures = *node_temperatures;
    hour_state.index = hour;
    hour_state.time_s = time_s;
    hour_state.duration_s = next_time_s - time_s;
    hour_state.temperature_core_C = temperature_core_C;
    hour_state.body_mass_kg = body_mass_kg;
    hour_state.hydration = body_mass_kg / decision->animal->standard_mass_kg;
    // hysteresis: theta_resume from when theta falls below theta_min until it is back there
    if (hour_state.hydration < decision->animal->parameters.hydration_voluntary_min)
        decision->memory->recovering = true;
    if (hour_state.hydration >= decision->animal->parameters.hydration_resume)
        decision->memory->recovering = false;
    hour_state.hydration_target = decision->memory->recovering ? decision->animal->parameters.hydration_resume
                                                               : decision->animal->parameters.hydration_voluntary_min;
    hour_state.current = *current;
    hour_state.time_since_contact_s = time_since_contact_s;
    hour_state.conditions_time_s = time_s + 0.5 * hour_state.duration_s;
    if (is_explaining(decision))
    {
        note(decision,
             "the state: body temperature %s, hydration %s (body mass %s g of a standard %s g), in %s, on its soil for "
             "%s min",
             degrees(temperature_core_C).chars, number(hour_state.hydration, 3).chars,
             number(body_mass_kg * 1000.0, 3).chars, number(decision->animal->parameters.standard_mass_g, 3).chars,
             describe(decision, current).chars, number(time_since_contact_s / 60.0, 0).chars);
        note(decision, "regulated: %s%s%s%s", decision->animal->parameters.thermoregulation ? "temperature" : "",
             decision->animal->parameters.thermoregulation && decision->animal->parameters.hydroregulation ? " and "
                                                                                                           : "",
             decision->animal->parameters.hydroregulation ? "water" : "",
             !decision->animal->parameters.thermoregulation && !decision->animal->parameters.hydroregulation
                 ? "nothing (the setting regulation is empty)"
                 : "");
    }
    if (!decision->animal->parameters.thermoregulation && !decision->animal->parameters.hydroregulation)
    {
        if (is_explaining(decision))
            note(decision, "without regulation the animal is at its usual place, %s",
                 describe(decision, &decision->rules->default_choice).chars);
        return decision->rules->default_choice;
    }
    if (is_explaining(decision))
        note(decision, "the period of the hour: %s; active_periods: %s", describe_period(decision, hour).chars,
             join(&decision->animal->parameters.active_periods).chars);
    if (decision->animal->options.behaviour_active == BehaviourActive_thresholds)
    {
        hour_state.conditions_time_s = time_s;
        return choose_by_thresholds(decision, &hour_state);
    }

    if (is_explaining(decision))
    {
        if (decision->animal->parameters.thermoregulation)
        {
            note(decision,
                 "the target range of the body temperature: %s to %s (T_pref %s, VT_min %s, VT_max %s, "
                 "temperature_precision %s; met within 0.05 C)",
                 degrees(decision->rules->target_low_C).chars, degrees(decision->rules->target_high_C).chars,
                 degrees(decision->animal->parameters.temperature_preferred_C).chars,
                 degrees(decision->animal->parameters.temperature_voluntary_min_C).chars,
                 degrees(decision->animal->parameters.temperature_voluntary_max_C).chars,
                 number(decision->animal->parameters.temperature_precision, 2).chars);
        }
        if (decision->animal->parameters.hydroregulation)
        {
            if (decision->memory->recovering)
                note(decision,
                     "the hydration target: %s (hydration_resume: it fell below hydration_voluntary_min %s and has "
                     "not yet recovered)",
                     number(hour_state.hydration_target, 3).chars,
                     number(decision->animal->parameters.hydration_voluntary_min, 3).chars);
            else
                note(decision, "the hydration target: %s (hydration_voluntary_min)",
                     number(hour_state.hydration_target, 3).chars);
        }
        note(decision,
             "each option is predicted for the end of the hour, in the conditions of the middle of the hour; the "
             "first that meets the targets is taken (behaviour_active = target_range)");
    }

    OptionSearch search = {};

    Choice chosen = {};
    if (!in_active_period(decision, hour))
    {
        if (is_explaining(decision))
            note(decision, "the hour is not in an active period: it shelters");
        if (choose_shelter(decision, &search, &hour_state, false, true, &chosen))
            return chosen;
        return best_or_current(decision, &search, &hour_state); // without refuges: stays
    }
    if (is_explaining(decision))
        note(decision, "the hour is in an active period");

    // 1. the place of the parameters
    PredictedChoice default_option = {};
    const bool usual_available = is_available(decision, &hour_state, &decision->rules->default_choice);
    decision->step = "1 usual place";
    if (usual_available)
    {
        const bool meets =
            consider_choice(decision, &search, &hour_state, &decision->rules->default_choice, &default_option);
        if (is_explaining(decision))
        {
            note(decision, "1. its usual place, %s: %s%s", describe(decision, &decision->rules->default_choice).chars,
                 verdict(decision, &default_option).chars, meets ? ": it goes (or stays) there" : "");
        }
        if (meets)
            return decision->rules->default_choice;
    }
    else if (is_explaining(decision))
    {
        note(decision, "1. its usual place, %s: not available (the pond is dry, or under ice)",
             describe(decision, &decision->rules->default_choice).chars);
    }

    // 2-4. the active places, in order
    bool dry = false; // short of water at the places tried
    const PredictedChoice *usual = usual_available ? &default_option : 0;
    for (u64 kind_index = 0; kind_index < decision->animal->options.active_places.count; ++kind_index)
    {
        u32 kind = decision->animal->options.active_places.values[kind_index];
        const bool found = kind == ActivePlace_surface
                               ? try_surface_places(decision, &search, &hour_state, usual, &chosen, &dry)
                               : try_water_places(decision, &search, &hour_state, usual, &chosen, &dry);
        if (found)
            return chosen;
    }

    // 5. shelter
    if (is_explaining(decision))
        note(decision, "5. no place where it can be active meets the targets: it shelters");
    if (choose_shelter(decision, &search, &hour_state, dry, false, &chosen))
        return chosen;
    return best_or_current(decision, &search, &hour_state);
}

static bool take_choice(Choice *chosen, const Choice *choice)
{
    *chosen = *choice;
    return true;
}

// predicted T at a trial shade or depth minus the edge of the target range; keeps the last option
struct EdgeSearch
{
    Decision *decision;
    OptionSearch *search;
    const HourState *hour_state;
    const Posture *posture;
    f64 edge;
    PredictedChoice last;
};

static f64 shade_excess(void *data, f64 shade)
{
    EdgeSearch *edge_search = (EdgeSearch *)data;
    const Choice shaded = surface_choice(shade, edge_search->posture);
    consider_choice(edge_search->decision, edge_search->search, edge_search->hour_state, &shaded, &edge_search->last);
    return edge_search->last.temperature_predicted_C - edge_search->edge;
}

static f64 depth_excess(void *data, f64 depth)
{
    EdgeSearch *edge_search = (EdgeSearch *)data;
    const Choice at_depth = water_choice(edge_search->decision, depth);
    consider_choice(edge_search->decision, edge_search->search, edge_search->hour_state, &at_depth, &edge_search->last);
    return edge_search->last.temperature_predicted_C - edge_search->edge;
}

static bool try_surface_places(Decision *decision, OptionSearch *search, const HourState *hour_state,
                               const PredictedChoice *usual, Choice *chosen, bool *dry)
{
    const Choice *current = &hour_state->current;
    // 2. staying (from elsewhere: the shade of the parameters)
    const bool at_surface = current->place.microhabitat.kind == MicrohabitatKind_surface;
    const Choice base =
        at_surface ? *current
                   : surface_choice(decision->animal->parameters.shade_percent, &decision->animal->default_posture);
    PredictedChoice base_option = {};
    decision->step = "2 surface: stay";
    if (usual && same_choice(&base, &decision->rules->default_choice))
    {
        base_option = *usual;
        if (is_explaining(decision))
            note(decision, "2. at the surface, staying: %s is its usual place, predicted in step 1",
                 describe(decision, &base).chars);
    }
    else
    {
        const bool meets = consider_choice(decision, search, hour_state, &base, &base_option);
        if (is_explaining(decision))
        {
            note(decision, "2. at the surface, %s%s: %s%s", at_surface ? "staying where it is, " : "from elsewhere, ",
                 describe(decision, &base).chars, verdict(decision, &base_option).chars, meets ? ": it takes it" : "");
        }
        if (meets)
            return take_choice(chosen, &base);
    }
    const bool hot = decision->animal->parameters.thermoregulation &&
                     base_option.temperature_predicted_C > decision->rules->target_high_C + thermal_tolerance_C;
    const bool cold = decision->animal->parameters.thermoregulation &&
                      base_option.temperature_predicted_C < decision->rules->target_low_C - thermal_tolerance_C;
    const bool short_of_water = decision->animal->parameters.hydroregulation && base_option.hydration_shortfall > 0.0;
    *dry = *dry || short_of_water;

    // 3. the orientation of the need, with each body state whose `when` answers an unmet need
    // (else the orientation alone); step 4 uses the first of these postures
    Orientation orientation = base.posture.orientation;
    const bool orientable = orientation_matters(&decision->animal->options);
    if (orientable)
    {
        if (hot)
            orientation = Orientation_parallel_to_sun;
        if (cold)
            orientation = Orientation_normal_to_sun;
    }
    const ModelOptions *opts = &decision->animal->options;
    Posture *postures = push_array(decision->memory->arena, Posture, opts->body_state_count + 1);
    u64 posture_count = 0;
    for (u64 i = 0; i < opts->body_state_count; ++i)
    {
        const BodyState *state = &opts->body_states[i];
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
            continue;
        tried = true;
        Choice choice = base;
        choice.posture = *candidate;
        PredictedChoice option = {};
        const bool meets = consider_choice(decision, search, hour_state, &choice, &option);
        if (is_explaining(decision))
            note(decision, "3. a posture, %s: %s%s", describe(decision, &choice).chars,
                 verdict(decision, &option).chars, meets ? ": it takes it" : "");
        if (meets)
            return take_choice(chosen, &choice);
    }
    if (!tried && is_explaining(decision))
    {
        note(decision, "3. no other posture to try%s",
             (hot || cold) && !orientable ? " (the orientation does not matter with silhouette = zenith)" : "");
    }

    // 4. the shade s with T(t + dt; s) = T_high (hot) or T_low (cold), by Brent's method
    const Microclimate *climate = decision->habitat->microclimate;
    const f64 shade_min = climate->shade_min_percent.values[hour_state->index],
              shade_max = climate->shade_max_percent.values[hour_state->index];
    decision->step = "4 surface: shade";
    if (shade_max > shade_min && (hot || cold))
    {
        const f64 edge = hot ? decision->rules->target_high_C : decision->rules->target_low_C;
        EdgeSearch edge_search = {decision, search, hour_state, &posture, edge, {}};
        const f64 at_minimum = shade_excess(&edge_search, shade_min);
        const PredictedChoice minimum_option = edge_search.last;
        const f64 at_maximum = shade_excess(&edge_search, shade_max);
        const PredictedChoice maximum_option = edge_search.last;
        if (is_explaining(decision))
        {
            note(decision,
                 "4. the shade, between the minimum %s%% and the maximum %s%% of the hour, at which the predicted "
                 "temperature is at the %s edge, %s: at the minimum %s, at the maximum %s",
                 number(shade_min, 1).chars, number(shade_max, 1).chars, hot ? "upper" : "lower", degrees(edge).chars,
                 degrees(minimum_option.temperature_predicted_C).chars,
                 degrees(maximum_option.temperature_predicted_C).chars);
        }
        if (at_minimum * at_maximum < 0.0)
        {
            const f64 shade = brent_root(shade_excess, &edge_search, shade_min, at_minimum, shade_max, at_maximum,
                                         shade_tolerance_percent);
            if (edge_search.last.choice.place.shade_percent != shade)
                shade_excess(&edge_search, shade);
            const bool meets = meets_targets(&edge_search.last);
            if (is_explaining(decision))
            {
                note(decision, "  found by Brent's method (to 0.5%%): %s: %s%s",
                     describe(decision, &edge_search.last.choice).chars, verdict(decision, &edge_search.last).chars,
                     meets ? ": it takes it" : "");
            }
            if (meets)
                return take_choice(chosen, &edge_search.last.choice);
        }
        else if (is_explaining(decision))
        {
            note(decision, "  not bracketed: no shade in the range brings it to the edge");
        }
        if (meets_targets(&minimum_option))
        {
            if (is_explaining(decision))
                note(decision, "  the minimum shade meets the targets: it takes it");
            return take_choice(chosen, &minimum_option.choice);
        }
        if (meets_targets(&maximum_option))
        {
            if (is_explaining(decision))
                note(decision, "  the maximum shade meets the targets: it takes it");
            return take_choice(chosen, &maximum_option.choice);
        }
    }
    else if (shade_max > shade_min && short_of_water)
    {
        const Choice choice = surface_choice(shade_max, &posture);
        PredictedChoice option = {};
        const bool meets = consider_choice(decision, search, hour_state, &choice, &option);
        if (is_explaining(decision))
        {
            note(decision, "4. short of water only: the maximum shade, %s: %s%s", describe(decision, &choice).chars,
                 verdict(decision, &option).chars, meets ? ": it takes it" : "");
        }
        if (meets)
            return take_choice(chosen, &choice);
    }
    else if (is_explaining(decision))
    {
        if (shade_max > shade_min)
            note(decision, "4. the shade is not tried (neither too hot, too cold nor short of water)");
        else
            note(decision, "4. the shade cannot change this hour (minimum and maximum shade %s%%)",
                 number(shade_min, 1).chars);
    }
    return false;
}

static bool try_water_places(Decision *decision, OptionSearch *search, const HourState *hour_state,
                             const PredictedChoice *usual, Choice *chosen, bool *dry)
{
    if (!climate_water_present(decision->habitat->microclimate, hour_state->index))
    {
        if (is_explaining(decision))
            note(decision, "2. in the water: the pond is dry");
        return false;
    }
    const Choice water = water_choice(decision, decision->rules->water_depth_min);
    if (blocked_by_ice(decision->animal, decision->habitat->microclimate, hour_state->index, &hour_state->current,
                       &water))
    {
        if (is_explaining(decision))
            note(decision, "2. in the water: ice covers the pond");
        return false;
    }
    // 2. staying, at its depth within the range (from elsewhere: the usual depth)
    const Choice *current = &hour_state->current;
    const bool in_water = current->place.microhabitat.kind == MicrohabitatKind_water;
    const f64 depth = in_water ? minimum(maximum(current->place.water_depth_fraction, decision->rules->water_depth_min),
                                         decision->rules->water_depth_max)
                               : decision->animal->parameters.water_depth_fraction;
    const Choice base = water_choice(decision, depth);
    PredictedChoice base_option = {};
    decision->step = "2 water: stay";
    if (usual && same_choice(&base, &decision->rules->default_choice))
    {
        base_option = *usual;
        if (is_explaining(decision))
            note(decision, "2. in the water, staying: %s is its usual place, predicted in step 1",
                 describe(decision, &base).chars);
    }
    else
    {
        const bool meets = consider_choice(decision, search, hour_state, &base, &base_option);
        if (is_explaining(decision))
        {
            note(decision, "2. in the water, %s%s: %s%s",
                 in_water ? "staying where it is, " : "from elsewhere, at its usual depth, ",
                 describe(decision, &base).chars, verdict(decision, &base_option).chars, meets ? ": it takes it" : "");
        }
        if (meets)
            return take_choice(chosen, &base);
    }
    const bool hot = decision->animal->parameters.thermoregulation &&
                     base_option.temperature_predicted_C > decision->rules->target_high_C + thermal_tolerance_C;
    const bool cold = decision->animal->parameters.thermoregulation &&
                      base_option.temperature_predicted_C < decision->rules->target_low_C - thermal_tolerance_C;
    *dry = *dry || (decision->animal->parameters.hydroregulation && base_option.hydration_shortfall > 0.0);

    // 3. the depth d with T(t + dt; d) = T_high (hot) or T_low (cold), by Brent's method
    decision->step = "3 water: depth";
    if (decision->rules->water_depth_max > decision->rules->water_depth_min && (hot || cold))
    {
        const f64 edge = hot ? decision->rules->target_high_C : decision->rules->target_low_C;
        EdgeSearch edge_search = {decision, search, hour_state, 0, edge, {}};
        const f64 at_shallowest = depth_excess(&edge_search, decision->rules->water_depth_min);
        const PredictedChoice shallowest = edge_search.last;
        const f64 at_deepest = depth_excess(&edge_search, decision->rules->water_depth_max);
        const PredictedChoice deepest = edge_search.last;
        if (is_explaining(decision))
        {
            note(decision,
                 "3. the depth, between %s and %s (water_depth_range), at which the predicted temperature is at the %s "
                 "edge, %s: shallowest %s, deepest %s",
                 number(decision->rules->water_depth_min, 3).chars, number(decision->rules->water_depth_max, 3).chars,
                 hot ? "upper" : "lower", degrees(edge).chars, degrees(shallowest.temperature_predicted_C).chars,
                 degrees(deepest.temperature_predicted_C).chars);
        }
        if (at_shallowest * at_deepest < 0.0)
        {
            const f64 edge_depth =
                brent_root(depth_excess, &edge_search, decision->rules->water_depth_min, at_shallowest,
                           decision->rules->water_depth_max, at_deepest, depth_tolerance_fraction);
            if (edge_search.last.choice.place.water_depth_fraction != edge_depth)
                depth_excess(&edge_search, edge_depth);
            const bool meets = meets_targets(&edge_search.last);
            if (is_explaining(decision))
            {
                note(decision, "  found by Brent's method (to 0.005): %s: %s%s",
                     describe(decision, &edge_search.last.choice).chars, verdict(decision, &edge_search.last).chars,
                     meets ? ": it takes it" : "");
            }
            if (meets)
                return take_choice(chosen, &edge_search.last.choice);
        }
        else if (is_explaining(decision))
        {
            note(decision, "  not bracketed: no depth in the range brings it to the edge");
        }
        if (meets_targets(&shallowest))
        {
            if (is_explaining(decision))
                note(decision, "  the shallowest depth meets the targets: it takes it");
            return take_choice(chosen, &shallowest.choice);
        }
        if (meets_targets(&deepest))
        {
            if (is_explaining(decision))
                note(decision, "  the deepest depth meets the targets: it takes it");
            return take_choice(chosen, &deepest.choice);
        }
    }
    else if (is_explaining(decision))
    {
        note(decision, "%s",
             decision->rules->water_depth_max > decision->rules->water_depth_min
                 ? "3. the depth is not tried (neither too hot nor too cold)"
                 : "3. a single depth (water_depth_range): no thermoregulation in water");
    }
    return false;
}

static bool in_active_period(Decision *decision, u64 hour)
{
    return has(&decision->animal->options.active_periods, period_of_hour(decision->habitat->microclimate, hour));
}

static f64 soil_temperature_C(Decision *decision, const Microhabitat *retreat, u64 hour)
{
    const Microclimate *climate = decision->habitat->microclimate;
    const SoilProfile *soil = &(retreat->shaded_ground ? climate->shaded_soil : climate->open_soil);
    return depth_value(&soil->temperature_C, retreat->soil_depth_index, hour);
}

// within the voluntary temperatures and at or above the voluntary minimum hydration
static bool within_voluntary_limits(const Parameters *pars, f64 temperature_core_C, f64 hydration)
{
    return temperature_core_C >= pars->temperature_voluntary_min_C &&
           temperature_core_C <= pars->temperature_voluntary_max_C && hydration >= pars->hydration_voluntary_min;
}

static bool is_active(const BehaviourRules *rules, const Animal *animal, const Choice *choice, f64 temperature_core_C,
                      f64 body_mass_kg)
{
    const MicrohabitatKind kind = choice->place.microhabitat.kind;
    return ((kind == MicrohabitatKind_surface && rules->active_at_surface) ||
            (kind == MicrohabitatKind_water && rules->active_in_water)) &&
           within_voluntary_limits(&animal->parameters, temperature_core_C, body_mass_kg / animal->standard_mass_kg);
}

static bool forages(const Parameters *pars, const ModelOptions *opts, bool born, MicrohabitatKind kind,
                    f64 temperature_core_C, f64 hydration, bool satiated)
{
    const bool can = has(&opts->foraging_places, kind);
    return born && can && !satiated && within_voluntary_limits(pars, temperature_core_C, hydration);
}

static Choice make_choice(const BehaviourRules *rules, BehaviourMemory *memory, const Animal *animal,
                          const BodyInputs *inputs, const Habitat *habitat, ConditionsCache *cache, u64 hour,
                          f64 time_s, f64 next_time_s, f64 temperature_core_C, f64 body_mass_kg, const Choice *current,
                          f64 time_since_contact_s, const NodeTemperatures *node_temperatures)
{
    TimeBlock("behaviour decision");
    const NodeTemperatures no_nodes = no_node_temperatures;
    if (!node_temperatures)
        node_temperatures = &no_nodes;
    TemporaryMemory temporary = begin_temporary_memory(memory->arena);
    Decision decision = {rules, memory, animal, inputs, habitat, cache, ""};
    const Choice chosen = decide(&decision, hour, time_s, next_time_s, temperature_core_C, body_mass_kg, current,
                                 time_since_contact_s, node_temperatures);
    end_temporary_memory(temporary);
    return chosen;
}

static bool blocked_by_ice(const Animal *animal, const Microclimate *climate, u64 hour, const Choice *from,
                           const Choice *to)
{
    return to->place.microhabitat.kind == MicrohabitatKind_water &&
           from->place.microhabitat.kind != MicrohabitatKind_water && climate_water_iced(climate, hour) &&
           !animal->parameters.enters_water_under_ice;
}

static Choice choice_on_dry_pond(const Animal *animal)
{
    Choice choice = {};
    choice.place.microhabitat.kind = MicrohabitatKind_surface;
    choice.place.microhabitat.soil_depth_index = 0;
    choice.place.shade_percent = animal->parameters.shade_percent;
    choice.posture = animal->default_posture;
    return choice;
}
