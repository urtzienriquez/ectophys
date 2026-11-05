// behaviour_active = "thresholds": NicheMapR's ectotherm (Kearney and Porter 2020). The full
// steady state T_ss at the start of the hour is compared with thresholds (T_B_min, T_pref,
// VT_max, CT_max, ...) to choose between the surface, its shade and postures, and the burrow
// (behaviour_shelter = "thresholds": the shallowest soil within CT_min and
// CT_max - (CT_max - VT_max) / 2, SELDEP.f).

#include "decision.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <math.h>

#include "../base/profiler.h"
#include "../numerics/root_finding.h"

static bool in_threshold_active_period(Decision *d, u64 hour)
{
    // NicheMapR: an animal active only at twilight may be at the surface at every hour (its
    // checks cover diurnal, nocturnal and none)
    const OptionList *periods = &d->animal->options.active_periods;
    if (has(periods, ActivePeriod_twilight) && !has(periods, ActivePeriod_day) && !has(periods, ActivePeriod_night))
    {
        return true;
    }
    return in_active_period(d, hour);
}

static Place burrow_by_soil_temperature(Decision *d, u64 hour)
{
    // NicheMapR's SELDEP.f: the shallowest retreat with soil within CT_min and
    // CT_max - (CT_max - VT_max) / 2, else the deepest (open ground before shaded)
    const f64 lowest = d->animal->parameters.temperature_critical_min_C;
    const f64 highest =
        d->animal->parameters.temperature_critical_max_C -
        0.5 * (d->animal->parameters.temperature_critical_max_C - d->animal->parameters.temperature_voluntary_max_C);
    Place place = {};
    place.posture = d->animal->default_posture;
    place.microhabitat = d->rules->retreats[d->rules->retreat_count - 1];
    if (explaining(d))
    {
        note(d,
             "shelter (behaviour_shelter = thresholds, NicheMapR's SELDEP.f): the shallowest retreat whose soil is "
             "between CT_min %s and CT_max - (CT_max - VT_max) / 2 = %s, or the deepest",
             degrees(lowest).chars, degrees(highest).chars);
    }
    bool found = false;
    for (u64 retreat_index = 0; retreat_index < d->rules->retreat_count; ++retreat_index)
    {
        const Microhabitat *retreat = &d->rules->retreats[retreat_index];
        const f64 soil = soil_temperature_C(d, retreat, hour);
        const bool within = soil > lowest && soil < highest;
        if (explaining(d))
        {
            Place at = place;
            at.microhabitat = *retreat;
            note(d, "  %s: soil %s%s", describe(d, &at).chars, degrees(soil).chars,
                 within ? ", within: it takes it" : ", outside");
        }
        if (within)
        {
            place.microhabitat = *retreat;
            found = true;
            break;
        }
    }
    if (explaining(d) && !found)
        note(d, "  none is within: the deepest, %s", describe(d, &place).chars);
    return place;
}

// T_ss - target at a trial shade (below: target - T_ss)
struct SteadyExcess
{
    Decision *d;
    const Hour *h;
    const Posture *posture;
    f64 target;
    bool below;
};

static f64 steady_excess(void *data, f64 shade)
{
    SteadyExcess *e = (SteadyExcess *)data;
    const Place shaded = surface_place(shade, e->posture);
    const f64 steady = predict_steady(e->d, e->h, &shaded).temperature_steady_C;
    return e->below ? e->target - steady : steady - e->target;
}

static f64 steady_temperature(Decision *d, const Hour *h, const Place *place)
{
    return predict_steady(d, h, place).temperature_steady_C;
}

struct ThresholdHour
{
    Decision *d;
    const Hour *h;
    bool can_burrow;
    f64 minimum, maximum; // the shade of the hour (%)
    Posture usual;
    bool orientable;
    Place open;    // in the open, usual posture
    Place start;   // in the open, in the posture the hour starts in
    bool carried;  // the start is in the cold posture of the last hour
    f64 at_start;  // T_ss at the start
    f64 in_open_C; // T_ss at `open`; NaN until predicted
};

// without retreats, the surface place reached so far
static Place underground_or(ThresholdHour *t, const Place *at_surface)
{
    Decision *d = t->d;
    if (t->can_burrow)
    {
        if (explaining(d))
            note(d, "it goes underground");
        return shelter(d, t->h);
    }
    if (explaining(d))
        note(d, "it would go underground, but has no retreats: it stays at %s", describe(d, at_surface).chars);
    return *at_surface;
}

// NicheMapR's SHADEADJUST.f: the least shade, in steps of shade_step_percent, with T_ss at most
// the target (below: at least); the minimum must miss it and the maximum not
static Place least_shade(ThresholdHour *t, const Posture *posture, bool below, f64 target, f64 at_minimum,
                         f64 at_maximum)
{
    Decision *d = t->d;
    const f64 shade_min = t->minimum, shade_max = t->maximum;
    d->step = "shade (steps)";
    SteadyExcess e = {d, t->h, posture, target, below};
    f64 shade = brent_root(steady_excess, &e, shade_min, at_minimum, shade_max, at_maximum, 0.1);
    const f64 step = d->animal->parameters.shade_step_percent;
    // s = s_min + step ceil((s - s_min) / step)
    if (step > 0.0)
    {
        shade = minimum(shade_max, shade_min + step * ceil((shade - shade_min) / step - 1e-9));
        if (shade < shade_max && steady_excess(&e, shade) > 0.0)
            shade = minimum(shade_max, shade + step);
    }
    const Place place = surface_place(shade, posture);
    if (explaining(d))
    {
        note(d,
             "  the least shade, in steps of shade_step_percent %s%% from the minimum (NicheMapR's SHADEADJUST.f; the "
             "crossing found by Brent's method and rounded up to a step): %s: it takes it",
             number(step, 1).chars, describe(d, &place).chars);
    }
    return place;
}

// predicted once
static f64 in_open(ThresholdHour *t)
{
    Decision *d = t->d;
    if (!t->carried)
        return t->at_start;
    if (isnan(t->in_open_C))
    {
        d->step = "open, usual posture";
        t->in_open_C = steady_temperature(d, t->h, &t->open);
        if (explaining(d))
            note(d, "  in the open in the posture of the parameters, %s: T_ss %s", describe(d, &t->open).chars,
                 degrees(t->in_open_C).chars);
    }
    return t->in_open_C;
}

// below T_B_min: normal to the sun, pressed against warmer ground; kept once taken
static Posture cold_posture(ThresholdHour *t)
{
    Decision *d = t->d;
    if (t->carried)
        return t->start.posture;
    Posture posture = t->usual;
    if (t->orientable)
        posture.orientation = Orientation_normal_to_sun;
    const Conditions c =
        conditions_at(d->places, d->rows, &t->open.microhabitat, position(&t->open), t->h->conditions_time_s);
    const bool pressed = c.temperature_substrate_C > t->at_start;
    if (pressed)
        posture.body_state = d->animal->options.pressed_state;
    if (explaining(d))
    {
        const char *turns =
            t->orientable ? "it turns normal to the sun" : "the orientation does not matter (silhouette = zenith)";
        if (pressed)
            note(d,
                 "  too cold: %s; the ground, %s, is warmer than T_ss: pressed against it (body state pressed, "
                 "contact x %s)",
                 turns, degrees(c.temperature_substrate_C).chars,
                 number(d->animal->options.body_states[d->animal->options.pressed_state].contact, 2).chars);
        else
            note(d, "  too cold: %s; the ground, %s, is not warmer than T_ss: not pressed against it", turns,
                 degrees(c.temperature_substrate_C).chars);
    }
    return posture;
}

static f64 facing_temperature(ThresholdHour *t, const Place *facing)
{
    Decision *d = t->d;
    d->step = "cold posture";
    const f64 temperature =
        same_posture(&facing->posture, &t->start.posture) ? t->at_start : steady_temperature(d, t->h, facing);
    if (explaining(d))
        note(d, "  %s: T_ss %s", describe(d, facing).chars, degrees(temperature).chars);
    return temperature;
}

static Place choose_by_thresholds(Decision *d, const Hour *h)
{
    const Parameters *p = &d->animal->parameters;
    if (explaining(d))
    {
        note(d,
             "the threshold rules (behaviour_active = thresholds, NicheMapR's ECTOTHERM.f and THERMO.f): each option "
             "is judged by its steady-state body temperature T_ss in the conditions of the start of the hour; T_pref "
             "%s, VT_min %s, VT_max %s, T_B_min %s, T_RB_min %s",
             degrees(p->temperature_preferred_C).chars, degrees(p->temperature_voluntary_min_C).chars,
             degrees(p->temperature_voluntary_max_C).chars, degrees(p->temperature_basking_min_C).chars,
             degrees(p->temperature_emergence_min_C).chars);
    }
    // 1. NicheMapR's emergence: in a burrow colder than T_RB_min, stay underground
    if (h->current.microhabitat.kind == MicrohabitatKind_retreat)
    {
        const f64 soil = soil_temperature_C(d, &h->current.microhabitat, h->index);
        const bool stays = soil < p->temperature_emergence_min_C;
        if (explaining(d))
        {
            note(d, "1. emergence: in %s, whose soil is %s%s", describe(d, &h->current).chars, degrees(soil).chars,
                 stays ? ", below T_RB_min: it stays underground" : ", at least T_RB_min: it may come out");
        }
        if (stays)
            return shelter(d, h);
    }
    else if (explaining(d))
    {
        note(d, "1. emergence: not in a retreat");
    }
    // 2. outside its active periods, underground (without retreats, at the surface)
    const bool can_burrow = can_shelter(d);
    const bool active_period = in_threshold_active_period(d, h->index);
    if (explaining(d))
    {
        const bool twilight_only = active_period && !in_active_period(d, h->index);
        note(d, "2. activity period: %s%s",
             twilight_only   ? "active only at twilight, so at every hour (NicheMapR's checks)"
             : active_period ? "an active period"
                             : "not an active period",
             !active_period ? (can_burrow ? ": it goes underground" : ": without retreats it stays at the surface")
                            : "");
    }
    if (can_burrow && !active_period)
        return shelter(d, h);
    // 2b. NicheMapR's satiation: underground unless T_b has reached T_pref and T_RB_min
    if (can_burrow && d->memory->satiated &&
        (h->temperature_core_C < p->temperature_preferred_C || h->temperature_core_C < p->temperature_emergence_min_C))
    {
        if (explaining(d))
            note(d, "2b. satiated, and its body below T_pref or T_RB_min: it goes underground");
        return shelter(d, h);
    }
    if (explaining(d) && d->memory->satiated)
        note(d, "2b. satiated, but its body has reached T_pref and T_RB_min: it thermoregulates without foraging");

    // 3. at the surface, in the open
    const Microclimate *climate = d->places->climate;
    const f64 shade_min = climate->shade_min_percent.values[h->index],
              shade_max = climate->shade_max_percent.values[h->index];
    const Posture usual = d->animal->default_posture;
    const bool orientable = orientation_matters(&d->animal->options);
    const Place open = surface_place(shade_min, &usual);
    const f64 basking = p->temperature_basking_min_C;
    // NicheMapR does not reset the posture: the cold posture is kept until T_b reaches VT_min
    const bool carried = h->current.microhabitat.kind == MicrohabitatKind_surface &&
                         h->current.posture.orientation == Orientation_normal_to_sun &&
                         !same_posture(&h->current.posture, &usual) &&
                         h->temperature_core_C < p->temperature_voluntary_min_C;
    const Place start = carried ? surface_place(shade_min, &h->current.posture) : open;
    d->step = "start";
    const f64 at_start = steady_temperature(d, h, &start);
    if (explaining(d))
    {
        note(d, "3. the start: %s%s: T_ss %s", describe(d, &start).chars,
             carried ? " (it keeps the cold posture of the last hour, its body being still below VT_min)" : "",
             degrees(at_start).chars);
    }
    ThresholdHour hour = {d,          h,    can_burrow, shade_min, shade_max, usual,
                          orientable, open, start,      carried,   at_start,  NAN};

    if (climate->zenith_deg.values[h->index] >= 90.0)
    {
        // sun below the horizon: stay within T_B_min to VT_max; too hot, underground; too cold,
        // normal to the sun, then the least shade (less cold sky) reaching T_B_min, else underground
        if (explaining(d))
            note(d, "4. the sun is at or below the horizon: it stays between T_B_min and VT_max");
        if (at_start >= p->temperature_voluntary_max_C)
        {
            if (explaining(d))
                note(d, "  T_ss is at least VT_max: too hot");
            return underground_or(&hour, &start);
        }
        if (at_start >= basking)
        {
            if (explaining(d))
                note(d, "  T_ss is between T_B_min and VT_max: it stays at the start");
            return start;
        }
        const Posture facing = cold_posture(&hour);
        const Place facing_open = surface_place(shade_min, &facing);
        const f64 facing_open_temperature = facing_temperature(&hour, &facing_open);
        if (facing_open_temperature >= basking)
        {
            if (explaining(d))
                note(d, "  at least T_B_min: it takes it");
            return facing_open;
        }
        if (shade_max > shade_min)
        {
            d->step = "maximum shade";
            const Place most_shaded = surface_place(shade_max, &facing);
            const f64 at_maximum = basking - steady_temperature(d, h, &most_shaded);
            if (explaining(d))
            {
                note(d,
                     "  below T_B_min; shade reduces the radiation to the cold night sky: at the maximum shade %s%%, "
                     "T_ss %s",
                     number(shade_max, 1).chars, degrees(basking - at_maximum).chars);
            }
            if (at_maximum <= 0.0)
                return least_shade(&hour, &facing, true, basking, basking - facing_open_temperature, at_maximum);
            if (explaining(d))
                note(d, "  even the maximum shade leaves it below T_B_min");
            return underground_or(&hour, &most_shaded);
        }
        if (explaining(d))
            note(d, "  below T_B_min, and the shade cannot change this hour");
        return underground_or(&hour, &facing_open);
    }

    // sun above the horizon: stay within T_B_min (basking below VT_min) to T_pref
    if (explaining(d))
        note(d, "4. the sun is above the horizon: it stays between T_B_min and T_pref (basking below VT_min)");
    if (at_start >= basking && at_start <= p->temperature_preferred_C)
    {
        if (explaining(d))
        {
            note(d, "  T_ss is between T_B_min and T_pref: it stays at the start, %s",
                 at_start < p->temperature_voluntary_min_C ? "basking (below VT_min)" : "foraging");
        }
        return start;
    }
    if (at_start > p->temperature_preferred_C)
    {
        // too hot: parallel to the sun (above VT_max, not from the cold posture), then shade
        if (explaining(d))
            note(d, "  T_ss is above T_pref: too hot");
        const f64 hot = in_open(&hour);
        if (carried && hot <= p->temperature_preferred_C)
        { // as NicheMapR: back to the usual posture, one step of shade
            const Place place =
                surface_place(minimum(shade_max, shade_min + maximum(p->shade_step_percent, 0.0)), &usual);
            if (explaining(d))
            {
                note(d,
                     "  in the posture of the parameters it is at most T_pref: as NicheMapR, back to that posture with "
                     "one step of shade, %s",
                     describe(d, &place).chars);
            }
            return place;
        }
        if (!carried && hot > p->temperature_voluntary_max_C && orientable)
        {
            Place parallel = open;
            parallel.posture.orientation = Orientation_parallel_to_sun;
            d->step = "parallel to the sun";
            const f64 t = steady_temperature(d, h, &parallel);
            if (explaining(d))
            {
                note(d, "  above VT_max: it turns parallel to the sun, %s: T_ss %s%s", describe(d, &parallel).chars,
                     degrees(t).chars,
                     t <= p->temperature_preferred_C ? ", at most T_pref: it takes it" : ", still above T_pref");
            }
            if (t <= p->temperature_preferred_C)
                return parallel;
        }
        if (shade_max > shade_min)
        {
            const Place most_shade = surface_place(shade_max, &usual);
            d->step = "maximum shade";
            const f64 at_maximum = steady_temperature(d, h, &most_shade);
            if (explaining(d))
                note(d, "  at the maximum shade, %s: T_ss %s", describe(d, &most_shade).chars,
                     degrees(at_maximum).chars);
            if (at_maximum <= p->temperature_preferred_C)
            {
                return least_shade(&hour, &usual, false, p->temperature_preferred_C, hot - p->temperature_preferred_C,
                                   at_maximum - p->temperature_preferred_C);
            }
            // at maximum shade it tolerates up to VT_max (NicheMapR raises TPREF up to TMAXPR)
            if (at_maximum <= p->temperature_voluntary_max_C)
            {
                if (explaining(d))
                    note(d, "  above T_pref but at most VT_max: it tolerates it at the maximum shade (NicheMapR raises "
                            "TPREF up to TMAXPR)");
                return most_shade;
            }
            if (explaining(d))
                note(d, "  above VT_max even at the maximum shade");
        }
        else if (hot <= p->temperature_voluntary_max_C)
        {
            if (explaining(d))
                note(d, "  the shade cannot change this hour, and T_ss is at most VT_max: it stays in the open");
            return open;
        }
        else if (explaining(d))
        {
            note(d, "  the shade cannot change this hour, and T_ss is above VT_max");
        }
        const Place best = shade_max > shade_min ? surface_place(shade_max, &usual) : open;
        return underground_or(&hour, &best);
    }
    // too cold: normal to the sun (and pressed against warmer ground), else underground
    if (explaining(d))
        note(d, "  T_ss is below T_B_min: too cold");
    const Posture cold_facing = cold_posture(&hour);
    const Place facing = surface_place(shade_min, &cold_facing);
    if (!same_posture(&facing.posture, &start.posture) && facing_temperature(&hour, &facing) >= basking)
    {
        if (explaining(d))
            note(d, "  at least T_B_min: it takes it, basking");
        return facing;
    }
    if (explaining(d))
    {
        note(d, "%s",
             same_posture(&facing.posture, &start.posture) ? "  it is already in that posture, and still below T_B_min"
                                                           : "  still below T_B_min");
    }
    return underground_or(&hour, &facing);
}
