// behaviour_active = "thresholds": NicheMapR's ectotherm (Kearney and Porter 2020). The full
// steady state T_ss at the start of the hour is compared with thresholds (T_B_min, T_pref,
// VT_max, CT_max, ...) to choose between the surface, its shade and postures, and the burrow
// (behaviour_shelter = "thresholds": the shallowest soil within CT_min and
// CT_max - (CT_max - VT_max) / 2, SELDEP.f).

#include "decision.h"
#include "../base/types.h"

#include <math.h>

#include "behaviour.h"
#include "../environment/conditions.h"
#include "../environment/microhabitats.h"
#include "../numerics/root_finding.h"
#include "../parameters/options.h"
#include "../parameters/parameters.h"

// the hour in an active period, with NicheMapR's crepuscular rule
static bool in_threshold_active_period(Decision *decision, u64 hour)
{
    // NicheMapR: an animal active only at twilight may be at the surface at every hour (its
    // checks cover diurnal, nocturnal and none)
    const OptionList *periods = &decision->animal->options.active_periods;
    if (has_option(periods, ActivePeriod_twilight) && !has_option(periods, ActivePeriod_day) &&
        !has_option(periods, ActivePeriod_night))
    {
        return true;
    }
    return in_active_period(decision, hour);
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
    choice.posture = decision->animal->default_posture;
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
        const f64 soil = soil_temperature_C(decision, retreat, hour);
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

// T_ss - target at a trial shade (below: target - T_ss)
struct SteadyExcess
{
    Decision *decision;
    const HourState *hour_state;
    const Posture *posture;
    f64 target_C;
    bool below;
};

static f64 steady_temperature(Decision *decision, const HourState *hour_state, const Choice *choice)
{
    return predict_steady_state(decision, hour_state, choice).temperature_steady_C;
}

static f64 steady_excess(void *data, f64 shade)
{
    SteadyExcess *excess = (SteadyExcess *)data;
    const Choice shaded = surface_choice(shade, excess->posture);
    const f64 steady = steady_temperature(excess->decision, excess->hour_state, &shaded);
    return excess->below ? excess->target_C - steady : steady - excess->target_C;
}

struct ThresholdHour
{
    Decision *decision;
    const HourState *hour_state;
    bool can_burrow;
    f64 shade_min_percent, shade_max_percent; // the shade of the hour (%)
    Posture usual;
    bool orientable;
    Choice open_choice;     // in the open, usual posture
    Choice start_choice;    // in the open, in the posture the hour starts in
    bool kept_cold_posture; // the start is in the cold posture of the last hour
    f64 steady_at_start_C;  // T_ss at the start
    f64 steady_in_open_C;   // T_ss at open_choice; NaN until predicted
};

// without retreats, the surface place reached so far
static Choice underground_or(ThresholdHour *threshold_hour, const Choice *at_surface)
{
    Decision *decision = threshold_hour->decision;
    if (threshold_hour->can_burrow)
    {
        if (is_explaining(decision))
        {
            note(decision, "it goes underground");
        }
        OptionSearch fresh = {}; // a search of its own
        return shelter_choice(decision, &fresh, threshold_hour->hour_state, false);
    }
    if (is_explaining(decision))
    {
        note(decision, "it would go underground, but has no retreats: it stays at %s",
             choice_words(decision, at_surface).chars);
    }
    return *at_surface;
}

// NicheMapR's SHADEADJUST.f: the least shade, in steps of shade_step_percent, with T_ss at most
// the target (below: at least); the minimum must miss it and the maximum not
static Choice least_shade(ThresholdHour *threshold_hour, const Posture *posture, bool below, f64 target_C,
                          f64 excess_at_minimum_K, f64 excess_at_maximum_K)
{
    Decision *decision = threshold_hour->decision;
    const f64 shade_min = threshold_hour->shade_min_percent, shade_max = threshold_hour->shade_max_percent;
    decision->step = "shade (steps)";
    SteadyExcess excess = {decision, threshold_hour->hour_state, posture, target_C, below};
    f64 shade = brent_root(steady_excess, &excess, shade_min, excess_at_minimum_K, shade_max, excess_at_maximum_K, 0.1);
    const f64 step = decision->animal->parameters.shade_step_percent;
    // s = s_min + step ceil((s - s_min) / step)
    if (step > 0.0)
    {
        const f64 steps = ceil((shade - shade_min) / step - 1e-9);
        shade = minimum(shade_max, shade_min + step * steps);
        if (shade < shade_max && steady_excess(&excess, shade) > 0.0)
        {
            shade = minimum(shade_max, shade + step);
        }
        // Brent's root is only within its tolerance, so the step below can be enough too: the
        // least shade on the steps that keeps T_ss at the target
        else if (steps >= 1.0 && steady_excess(&excess, shade_min + step * (steps - 1.0)) <= 0.0)
        {
            shade = shade_min + step * (steps - 1.0);
        }
    }
    const Choice choice = surface_choice(shade, posture);
    if (is_explaining(decision))
    {
        note(decision,
             "  the least shade, in steps of shade_step_percent %s%% from the minimum (NicheMapR's SHADEADJUST.f; the "
             "crossing found by Brent's method and rounded up to a step): %s: it takes it",
             decimal_text(step, 1).chars, choice_words(decision, &choice).chars);
    }
    return choice;
}

// predicted once
static f64 predict_steady_in_open(ThresholdHour *threshold_hour)
{
    Decision *decision = threshold_hour->decision;
    if (!threshold_hour->kept_cold_posture)
    {
        return threshold_hour->steady_at_start_C;
    }
    if (isnan(threshold_hour->steady_in_open_C))
    {
        decision->step = "open, usual posture";
        threshold_hour->steady_in_open_C =
            steady_temperature(decision, threshold_hour->hour_state, &threshold_hour->open_choice);
        if (is_explaining(decision))
        {
            note(decision, "  in the open in the posture of the parameters, %s: T_ss %s",
                 choice_words(decision, &threshold_hour->open_choice).chars,
                 degrees_text(threshold_hour->steady_in_open_C).chars);
        }
    }
    return threshold_hour->steady_in_open_C;
}

// below T_B_min: normal to the sun, pressed against warmer ground; kept once taken
static Posture cold_posture(ThresholdHour *threshold_hour)
{
    Decision *decision = threshold_hour->decision;
    if (threshold_hour->kept_cold_posture)
    {
        return threshold_hour->start_choice.posture;
    }
    Posture posture = threshold_hour->usual;
    if (threshold_hour->orientable)
    {
        posture.orientation = Orientation_normal_to_sun;
    }
    const Conditions conditions = conditions_at(decision->habitat, decision->cache, &threshold_hour->open_choice.place,
                                                threshold_hour->hour_state->conditions_time_s);
    const bool pressed = conditions.temperature_substrate_C > threshold_hour->steady_at_start_C;
    if (pressed)
    {
        posture.body_state = decision->animal->pressed_body_state;
    }
    if (is_explaining(decision))
    {
        const char *turns = threshold_hour->orientable ? "it turns normal to the sun"
                                                       : "the orientation does not matter (silhouette = zenith)";
        if (pressed)
        {
            note(decision,
                 "  too cold: %s; the ground, %s, is warmer than T_ss: pressed against it (body state pressed, "
                 "contact x %s)",
                 turns, degrees_text(conditions.temperature_substrate_C).chars,
                 decimal_text(decision->animal->body_states[decision->animal->pressed_body_state].contact, 2).chars);
        }
        else
        {
            note(decision, "  too cold: %s; the ground, %s, is not warmer than T_ss: not pressed against it", turns,
                 degrees_text(conditions.temperature_substrate_C).chars);
        }
    }
    return posture;
}

static f64 facing_temperature(ThresholdHour *threshold_hour, const Choice *facing)
{
    Decision *decision = threshold_hour->decision;
    decision->step = "cold posture";
    const f64 temperature = same_posture(&facing->posture, &threshold_hour->start_choice.posture)
                                ? threshold_hour->steady_at_start_C
                                : steady_temperature(decision, threshold_hour->hour_state, facing);
    if (is_explaining(decision))
    {
        note(decision, "  %s: T_ss %s", choice_words(decision, facing).chars, degrees_text(temperature).chars);
    }
    return temperature;
}

static Choice choose_by_thresholds(Decision *decision, const HourState *hour_state)
{
    const Parameters *pars = &decision->animal->parameters;
    if (is_explaining(decision))
    {
        note(decision,
             "the threshold rules (behaviour_active = thresholds, NicheMapR's ECTOTHERM.f and THERMO.f): each option "
             "is judged by its steady-state body temperature T_ss in the conditions of the start of the hour; T_pref "
             "%s, VT_min %s, VT_max %s, T_B_min %s, T_RB_min %s",
             degrees_text(pars->temperature_preferred_C).chars, degrees_text(pars->temperature_voluntary_min_C).chars,
             degrees_text(pars->temperature_voluntary_max_C).chars, degrees_text(pars->temperature_basking_min_C).chars,
             degrees_text(pars->temperature_emergence_min_C).chars);
    }
    // 1. NicheMapR's emergence: in a burrow colder than T_RB_min, stay underground
    if (hour_state->current.place.microhabitat.kind == MicrohabitatKind_retreat)
    {
        const f64 soil = soil_temperature_C(decision, &hour_state->current.place.microhabitat, hour_state->hour);
        const bool stays = soil < pars->temperature_emergence_min_C;
        if (is_explaining(decision))
        {
            note(decision, "1. emergence: in %s, whose soil is %s%s",
                 choice_words(decision, &hour_state->current).chars, degrees_text(soil).chars,
                 stays ? ", below T_RB_min: it stays underground" : ", at least T_RB_min: it may come out");
        }
        if (stays)
        {
            OptionSearch fresh = {}; // a search of its own
            return shelter_choice(decision, &fresh, hour_state, false);
        }
    }
    else if (is_explaining(decision))
    {
        note(decision, "1. emergence: not in a retreat");
    }
    // 2. outside its active periods, underground (without retreats, at the surface)
    const bool can_burrow = can_shelter(decision);
    const bool active_period = in_threshold_active_period(decision, hour_state->hour);
    if (is_explaining(decision))
    {
        const bool twilight_only = active_period && !in_active_period(decision, hour_state->hour);
        note(decision, "2. activity period: %s%s",
             twilight_only   ? "active only at twilight, so at every hour (NicheMapR's checks)"
             : active_period ? "an active period"
                             : "not an active period",
             !active_period ? (can_burrow ? ": it goes underground" : ": without retreats it stays at the surface")
                            : "");
    }
    if (can_burrow && !active_period)
    {
        OptionSearch fresh = {}; // a search of its own
        return shelter_choice(decision, &fresh, hour_state, false);
    }
    // 2b. NicheMapR's satiation: underground unless T_b has reached T_pref and T_RB_min
    if (can_burrow && decision->memory->satiated &&
        (hour_state->temperature_core_C < pars->temperature_preferred_C ||
         hour_state->temperature_core_C < pars->temperature_emergence_min_C))
    {
        if (is_explaining(decision))
        {
            note(decision, "2b. satiated, and its body below T_pref or T_RB_min: it goes underground");
        }
        OptionSearch fresh = {}; // a search of its own
        return shelter_choice(decision, &fresh, hour_state, false);
    }
    if (is_explaining(decision) && decision->memory->satiated)
    {
        note(decision,
             "2b. satiated, but its body has reached T_pref and T_RB_min: it thermoregulates without foraging");
    }

    // 3. at the surface, in the open
    const Microclimate *climate = decision->habitat->microclimate;
    const f64 shade_min = climate->shade_min_percent.values[hour_state->hour],
              shade_max = climate->shade_max_percent.values[hour_state->hour];
    const Posture usual = decision->animal->default_posture;
    const bool orientable = orientation_matters(&decision->animal->options);
    const Choice open = surface_choice(shade_min, &usual);
    const f64 basking = pars->temperature_basking_min_C;
    // NicheMapR keeps the cold posture (normal to the sun, pressed) until T_b reaches VT_min; the hot
    // one (parallel to the sun) it drops once T_b is at most T_pref (THERMO.f, POSTUR 1 and 2), so it is
    // never kept below VT_min
    const bool kept_cold_posture = hour_state->current.place.microhabitat.kind == MicrohabitatKind_surface &&
                                   !same_posture(&hour_state->current.posture, &usual) &&
                                   hour_state->current.posture.orientation != Orientation_parallel_to_sun &&
                                   hour_state->temperature_core_C < pars->temperature_voluntary_min_C;
    const Choice start = kept_cold_posture ? surface_choice(shade_min, &hour_state->current.posture) : open;
    decision->step = "start";
    const f64 at_start = steady_temperature(decision, hour_state, &start);
    if (is_explaining(decision))
    {
        note(decision, "3. the start: %s%s: T_ss %s", choice_words(decision, &start).chars,
             kept_cold_posture ? " (it keeps the cold posture of the last hour, its body being still below VT_min)"
                               : "",
             degrees_text(at_start).chars);
    }
    ThresholdHour threshold_hour = {decision,   hour_state, can_burrow, shade_min,         shade_max, usual,
                                    orientable, open,       start,      kept_cold_posture, at_start,  NAN};

    if (climate->zenith_deg.values[hour_state->hour] >= 90.0)
    {
        // sun below the horizon: stay within T_B_min to VT_max; too hot, underground; too cold,
        // normal to the sun, then the least shade (less cold sky) reaching T_B_min, else underground
        if (is_explaining(decision))
        {
            note(decision, "4. the sun is at or below the horizon: it stays between T_B_min and VT_max");
        }
        if (at_start >= pars->temperature_voluntary_max_C)
        {
            if (is_explaining(decision))
            {
                note(decision, "  T_ss is at least VT_max: too hot");
            }
            return underground_or(&threshold_hour, &start);
        }
        if (at_start >= basking)
        {
            if (is_explaining(decision))
            {
                note(decision, "  T_ss is between T_B_min and VT_max: it stays at the start");
            }
            return start;
        }
        const Posture facing = cold_posture(&threshold_hour);
        const Choice facing_open = surface_choice(shade_min, &facing);
        const f64 facing_open_temperature = facing_temperature(&threshold_hour, &facing_open);
        if (facing_open_temperature >= basking)
        {
            if (is_explaining(decision))
            {
                note(decision, "  at least T_B_min: it takes it");
            }
            return facing_open;
        }
        if (shade_max > shade_min)
        {
            decision->step = "maximum shade";
            const Choice most_shaded = surface_choice(shade_max, &facing);
            const f64 at_maximum = basking - steady_temperature(decision, hour_state, &most_shaded);
            if (is_explaining(decision))
            {
                note(decision,
                     "  below T_B_min; shade reduces the radiation to the cold night sky: at the maximum shade %s%%, "
                     "T_ss %s",
                     decimal_text(shade_max, 1).chars, degrees_text(basking - at_maximum).chars);
            }
            if (at_maximum <= 0.0)
            {
                return least_shade(&threshold_hour, &facing, true, basking, basking - facing_open_temperature,
                                   at_maximum);
            }
            if (is_explaining(decision))
            {
                note(decision, "  even the maximum shade leaves it below T_B_min");
            }
            return underground_or(&threshold_hour, &most_shaded);
        }
        if (is_explaining(decision))
        {
            note(decision, "  below T_B_min, and the shade cannot change this hour");
        }
        return underground_or(&threshold_hour, &facing_open);
    }

    // sun above the horizon: stay within T_B_min (basking below VT_min) to T_pref
    if (is_explaining(decision))
    {
        note(decision, "4. the sun is above the horizon: it stays between T_B_min and T_pref (basking below VT_min)");
    }
    if (at_start >= basking && at_start <= pars->temperature_preferred_C)
    {
        if (is_explaining(decision))
        {
            note(decision, "  T_ss is between T_B_min and T_pref: it stays at the start, %s",
                 at_start < pars->temperature_voluntary_min_C ? "basking (below VT_min)" : "foraging");
        }
        return start;
    }
    if (at_start > pars->temperature_preferred_C)
    {
        // too hot: parallel to the sun (above VT_max, not from the cold posture), then shade
        if (is_explaining(decision))
        {
            note(decision, "  T_ss is above T_pref: too hot");
        }
        const f64 steady_open_C = predict_steady_in_open(&threshold_hour);
        if (kept_cold_posture && steady_open_C <= pars->temperature_preferred_C)
        { // as NicheMapR: back to the usual posture, one step of shade
            const Choice choice =
                surface_choice(minimum(shade_max, shade_min + maximum(pars->shade_step_percent, 0.0)), &usual);
            if (is_explaining(decision))
            {
                note(decision,
                     "  in the posture of the parameters it is at most T_pref: as NicheMapR, back to that posture with "
                     "one step of shade, %s",
                     choice_words(decision, &choice).chars);
            }
            return choice;
        }
        Choice parallel = open;
        parallel.posture.orientation = Orientation_parallel_to_sun;
        f64 parallel_C = NAN; // T_ss parallel to the sun, when it turns
        if (!kept_cold_posture && steady_open_C > pars->temperature_voluntary_max_C && orientable)
        {
            decision->step = "parallel to the sun";
            parallel_C = steady_temperature(decision, hour_state, &parallel);
            if (is_explaining(decision))
            {
                note(decision, "  above VT_max: it turns parallel to the sun, %s: T_ss %s%s",
                     choice_words(decision, &parallel).chars, degrees_text(parallel_C).chars,
                     parallel_C <= pars->temperature_preferred_C ? ", at most T_pref: it takes it"
                                                                 : ", still above T_pref");
            }
            if (parallel_C <= pars->temperature_preferred_C)
            {
                return parallel;
            }
        }
        if (shade_max > shade_min)
        {
            const Choice most_shade = surface_choice(shade_max, &usual);
            decision->step = "maximum shade";
            const f64 at_maximum = steady_temperature(decision, hour_state, &most_shade);
            if (is_explaining(decision))
            {
                note(decision, "  at the maximum shade, %s: T_ss %s", choice_words(decision, &most_shade).chars,
                     degrees_text(at_maximum).chars);
            }
            if (at_maximum <= pars->temperature_preferred_C)
            {
                return least_shade(&threshold_hour, &usual, false, pars->temperature_preferred_C,
                                   steady_open_C - pars->temperature_preferred_C,
                                   at_maximum - pars->temperature_preferred_C);
            }
            // at maximum shade it tolerates up to VT_max (NicheMapR raises TPREF up to TMAXPR)
            if (at_maximum <= pars->temperature_voluntary_max_C)
            {
                if (is_explaining(decision))
                {
                    note(decision,
                         "  above T_pref but at most VT_max: it tolerates it at the maximum shade (NicheMapR raises "
                         "TPREF up to TMAXPR)");
                }
                return most_shade;
            }
            if (is_explaining(decision))
            {
                note(decision, "  above VT_max even at the maximum shade");
            }
        }
        else if (steady_open_C <= pars->temperature_voluntary_max_C)
        {
            if (is_explaining(decision))
            {
                note(decision, "  the shade cannot change this hour, and T_ss is at most VT_max: it stays in the open");
            }
            return open;
        }
        else if (parallel_C <= pars->temperature_voluntary_max_C)
        {
            // parallel to the sun it tolerates up to VT_max (NicheMapR raises TPREF up to TMAXPR in its posture)
            if (is_explaining(decision))
            {
                note(decision, "  the shade cannot change this hour; parallel to the sun T_ss is at most VT_max: it "
                               "tolerates it (NicheMapR raises TPREF up to TMAXPR)");
            }
            return parallel;
        }
        else if (is_explaining(decision))
        {
            note(decision, "  the shade cannot change this hour, and T_ss is above VT_max");
        }
        const Choice best = shade_max > shade_min ? surface_choice(shade_max, &usual) : open;
        return underground_or(&threshold_hour, &best);
    }
    // too cold: normal to the sun (and pressed against warmer ground), else underground
    if (is_explaining(decision))
    {
        note(decision, "  T_ss is below T_B_min: too cold");
    }
    const Posture cold_facing = cold_posture(&threshold_hour);
    const Choice facing = surface_choice(shade_min, &cold_facing);
    if (!same_posture(&facing.posture, &start.posture) && facing_temperature(&threshold_hour, &facing) >= basking)
    {
        if (is_explaining(decision))
        {
            note(decision, "  at least T_B_min: it takes it, basking");
        }
        return facing;
    }
    if (is_explaining(decision))
    {
        note(decision, "%s",
             same_posture(&facing.posture, &start.posture) ? "  it is already in that posture, and still below T_B_min"
                                                           : "  still below T_B_min");
    }
    return underground_or(&threshold_hour, &facing);
}
