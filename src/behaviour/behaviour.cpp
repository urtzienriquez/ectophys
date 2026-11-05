#include "behaviour.h"
#include "../core/types.h"
#include "../core/errors.h"

#include <assert.h>
#include <math.h>
#include <stdio.h>

#include "../core/profiler.h"
#include "../numerics/root_finding.h"

// within this of the target range counts as in it (the shade is solved to this precision)
const f64 thermal_tolerance_C = 0.05;
const f64 shade_tolerance_percent = 0.5;
const f64 depth_tolerance_fraction = 0.005; // of the pond depth
// shortfalls closer than these are ties
const f64 thermal_tie_C = 0.05;
const f64 hydric_tie = 1e-4;
const f64 wettest_tie_J_kg = 0.01;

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

static LongText describe_place(const Place *place, const Microclimate *climate, const ModelOptions *options)
{
    LongText text = {};
    u64 used = 0;
    const Microhabitat *m = &place->microhabitat;
    if (m->kind == MicrohabitatKind_surface)
        used = (u64)snprintf(text.chars, sizeof(text.chars), "the surface at %.1f%% shade", place->shade_percent);
    else if (m->kind == MicrohabitatKind_water)
        used = (u64)snprintf(text.chars, sizeof(text.chars), "the water at depth fraction %.3f",
                             place->water_depth_fraction);
    else
        used = (u64)snprintf(text.chars, sizeof(text.chars), "a retreat %g cm deep under %s ground",
                             climate->depths_cm.values[m->node], m->shaded_ground ? "shaded" : "open");
    const char *orientation = place->posture.orientation == Orientation_normal_to_sun     ? ", normal to the sun"
                              : place->posture.orientation == Orientation_parallel_to_sun ? ", parallel to the sun"
                                                                                          : "";
    const char *state = "";
    if (place->posture.body_state != 0)
    {
        assert(place->posture.body_state < options->body_state_count);
        state = options->body_states[place->posture.body_state].name;
    }
    if (used < sizeof(text.chars))
        snprintf(text.chars + used, sizeof(text.chars) - used, "%s%s%s", orientation, state[0] ? ", " : "", state);
    return text;
}

static bool same_soil(const Place *a, const Place *b)
{
    return a->microhabitat.kind == b->microhabitat.kind && a->microhabitat.node == b->microhabitat.node &&
           a->microhabitat.shaded_ground == b->microhabitat.shaded_ground;
}

static bool same_place(const Place *a, const Place *b)
{
    return same_soil(a, b) && same_posture(&a->posture, &b->posture) &&
           (a->microhabitat.kind == MicrohabitatKind_retreat || position(a) == position(b));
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

static BehaviourRules make_behaviour_rules(const Parameters *p, const Animal *animal, const PlaceConditions *places)
{
    BehaviourRules rules = {};
    rules.water_depth_max = 1.0;
    rules.active_at_surface = true;
    const Microclimate *climate = places->climate;
    rules.default_place.microhabitat = parse_microhabitat(p->microhabitat, climate, 0);
    rules.default_place.shade_percent = p->shade_percent;
    rules.default_place.water_depth_fraction = p->water_depth_fraction;
    rules.default_place.posture = animal->default_posture;
    if (rules.default_place.microhabitat.kind == MicrohabitatKind_surface)
        check_shade(climate, p->shade_percent);
    if (failed())
        return {};

    const Numbers *range = &p->water_depth_range;
    if (range->count != 2 ||
        !(0.0 <= range->values[0] && range->values[0] <= range->values[1] && range->values[1] <= 1.0))
    {
        fail("water_depth_range must be two depth fractions, 0 <= shallowest <= deepest <= 1");
        return {};
    }
    rules.water_depth_min = range->values[0];
    rules.water_depth_max = range->values[1];
    if (!(p->water_depth_fraction >= rules.water_depth_min && p->water_depth_fraction <= rules.water_depth_max))
    {
        fail("water_depth_fraction must be within water_depth_range");
        return {};
    }
    const ModelOptions *o = &animal->options;
    rules.active_at_surface = has(&o->active_places, ActivePlace_surface);
    rules.active_in_water = has(&o->active_places, ActivePlace_water);
    if (rules.active_in_water && !climate_has_water(climate))
    {
        fail("active_places: water needs the water temperature in the microclimate");
        return {};
    }
    if (!rules.active_at_surface && rules.default_place.microhabitat.kind == MicrohabitatKind_surface &&
        (p->thermoregulation || p->hydroregulation))
    {
        fail("an animal that is not active at the surface (active_places) needs another usual place (microhabitat)");
        return {};
    }
    if (rules.active_in_water && o->behaviour_active == BehaviourActive_thresholds)
    {
        fail("the threshold rules (behaviour_active = thresholds) are for the surface: active_places must be "
             "surface");
        return {};
    }

    const OptionList *refuges = &animal->options.refuges;
    // retreat_depths_cm empty: every soil node below the surface
    f64 depths[64];
    u64 depth_count = 0;
    if (has(refuges, Refuge_soil))
    {
        if (p->retreat_depths_cm.count > array_count(depths))
        {
            fail("retreat_depths_cm: at most %d depths", (s32)array_count(depths));
            return {};
        }
        if (p->retreat_depths_cm.count == 0)
        {
            depth_count = soil_depths_below_surface(climate, depths, array_count(depths));
        }
        else
        {
            depth_count = p->retreat_depths_cm.count;
            memcpy(depths, p->retreat_depths_cm.values, depth_count * sizeof(f64));
        }
    }
    sort_increasing(depths, depth_count);
    for (u64 depth_index = 0; depth_index < depth_count; ++depth_index)
    {
        f64 depth = depths[depth_index];
        if (depth <= 0.0)
        {
            fail("retreat_depths_cm: retreats must be below the surface");
            return {};
        }
        const u64 node = soil_node_at(climate, depth, "retreat_depths_cm");
        for (u64 ground_index = 0; ground_index < animal->options.retreat_ground.count; ++ground_index)
        {
            u32 ground = animal->options.retreat_ground.values[ground_index];
            if (ground == RetreatGround_shaded && !shaded_ground_available(climate))
                return {};
            Microhabitat retreat = {};
            retreat.kind = MicrohabitatKind_retreat;
            retreat.shaded_ground = ground == RetreatGround_shaded;
            retreat.node = node;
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

    const f64 precision = p->temperature_precision;
    if (!(precision >= 0.0 && precision <= 1.0))
    {
        fail("temperature_precision must be between 0 and 1");
        return {};
    }
    const f64 t_pref = p->temperature_preferred_C;
    if (!(p->temperature_voluntary_min_C <= t_pref && t_pref <= p->temperature_voluntary_max_C))
    {
        fail("temperature_preferred_C must be between the voluntary minimum and maximum");
        return {};
    }
    if (!(p->hydration_voluntary_min <= p->hydration_resume))
    {
        fail("hydration_resume must be at least hydration_voluntary_min");
        return {};
    }
    rules.target_low_C = t_pref - (1.0 - precision) * (t_pref - p->temperature_voluntary_min_C);
    rules.target_high_C = t_pref + (1.0 - precision) * (p->temperature_voluntary_max_C - t_pref);
    return rules;
}

static Place surface_place(f64 shade_percent, const Posture *posture)
{
    Place place = {};
    place.microhabitat.kind = MicrohabitatKind_surface;
    place.microhabitat.node = 0;
    place.shade_percent = shade_percent;
    place.posture = *posture;
    return place;
}

static Place refuge_place(Decision *d, const Microhabitat *refuge, bool dry)
{
    Place place = {};
    place.microhabitat = *refuge;
    place.posture = d->animal->default_posture;
    // in a retreat, short of water: the first body state with when=dry
    if (refuge->kind == MicrohabitatKind_retreat && dry)
    {
        const ModelOptions *options = &d->animal->options;
        for (u64 i = 0; i < options->body_state_count; ++i)
        {
            if (options->body_states[i].when_dry)
            {
                place.posture.body_state = i;
                break;
            }
        }
    }
    if (refuge->kind == MicrohabitatKind_water)
        place.water_depth_fraction = d->animal->parameters.water_depth_fraction;
    return place;
}

static Place water_place(Decision *d, f64 depth_fraction)
{
    Place place = {};
    place.microhabitat.kind = MicrohabitatKind_water;
    place.water_depth_fraction = depth_fraction;
    place.posture = d->animal->default_posture;
    return place;
}

static bool available(Decision *d, const Hour *h, const Place *place)
{
    if (place->microhabitat.kind != MicrohabitatKind_water)
        return true;
    return climate_water_present(d->places->climate, h->index) &&
           !blocked_by_ice(d->animal, d->places->climate, h->index, &h->current, place);
}

static BehaviourOption predict(Decision *d, const Hour *h, const Place *place)
{
    TimeBlock("behaviour prediction");
    ++d->memory->predictions;
    const f64 dt = h->duration_s;
    const Conditions c = conditions_at(d->places, d->rows, &place->microhabitat, position(place), h->conditions_time_s);
    const f64 elapsed = h->conditions_time_s - h->time_s;
    const f64 contact = same_soil(place, &h->current) ? h->time_since_contact_s + elapsed : elapsed;
    // Eq. 7 linearised at T, dT/dt = (T_ss - T) / tau:
    //   T_ss = T + tau dT/dt,  T(t + dt) = T_ss + (T - T_ss) exp(-dt / tau)
    //   T_mean = T_ss + (T - T_ss) (tau / dt) (1 - exp(-dt / tau))
    const Fluxes now = fluxes(d->animal, d->inputs, &c, contact, h->temperature_core_C, h->body_mass_kg,
                              &place->posture, true, 0, &h->nodes);
    const f64 tau = now.time_constant_s;
    f64 end_temperature = h->temperature_core_C, mean_temperature = h->temperature_core_C;
    f64 steady_temperature = h->temperature_core_C;
    // the whole-body rate: the core alone lags behind the shell
    if (tau > 0.0 && isfinite(tau))
    {
        const f64 target = h->temperature_core_C + tau * now.temperature_body_rate_K_s;
        steady_temperature = target;
        const f64 decay = exp(-dt / tau);
        end_temperature = target + (h->temperature_core_C - target) * decay;
        mean_temperature = target + (h->temperature_core_C - target) * (tau / dt) * (1.0 - decay);
    }
    // theta(t + dt) = (m + m_st dt) / W, m_st at T_mean
    const SkinGuess guess = guess_from(&now.skin);
    const Fluxes mean = fluxes(d->animal, d->inputs, &c, contact, mean_temperature, h->body_mass_kg, &place->posture,
                               false, &guess, &h->nodes);
    BehaviourOption option = {};
    option.place = *place;
    option.temperature_predicted_C = end_temperature;
    option.temperature_steady_C = steady_temperature;
    option.hydration_predicted = (h->body_mass_kg + mean.storage_kg_s * dt) / d->animal->standard_mass_kg;
    // zero when the regulation is off
    option.temperature_shortfall_C =
        d->animal->parameters.thermoregulation
            ? maximum(maximum(d->rules->target_low_C - end_temperature, 0.0), end_temperature - d->rules->target_high_C)
            : 0.0;
    option.hydration_shortfall =
        d->animal->parameters.hydroregulation ? maximum(h->hydration_target - option.hydration_predicted, 0.0) : 0.0;
    if (explaining(d))
    {
        BehaviourExplanation *e = d->memory->explanation;
        if (e->option_count < array_count(e->options))
            e->options[e->option_count++] = {option, d->step};
    }
    return option;
}

static BehaviourOption predict_steady(Decision *d, const Hour *h, const Place *place)
{
    TimeBlock("behaviour prediction");
    ++d->memory->predictions;
    const Conditions c = conditions_at(d->places, d->rows, &place->microhabitat, position(place), h->conditions_time_s);
    const f64 contact = same_soil(place, &h->current) ? h->time_since_contact_s : 0.0;
    const Fluxes steady =
        steady_state(d->animal, d->inputs, &c, h->hydration, contact, &place->posture, h->temperature_core_C);
    BehaviourOption option = {};
    option.place = *place;
    option.temperature_predicted_C = steady.temperature_core_C;
    option.temperature_steady_C = steady.temperature_core_C;
    option.hydration_predicted = h->hydration;
    option.temperature_shortfall_C = 0.0;
    option.hydration_shortfall = 0.0;
    if (explaining(d))
    {
        BehaviourExplanation *e = d->memory->explanation;
        if (e->option_count < array_count(e->options))
            e->options[e->option_count++] = {option, d->step};
    }
    return option;
}

static bool acceptable(const BehaviourOption *o)
{
    return o->temperature_shortfall_C <= thermal_tolerance_C && o->hydration_shortfall <= 0.0;
}

static LongText verdict(Decision *d, const BehaviourOption *o)
{
    LongText text = {};
    const s32 used =
        snprintf(text.chars, sizeof(text.chars), "predicted %s at the end of the hour (steady state %s), hydration %s",
                 degrees(o->temperature_predicted_C).chars, degrees(o->temperature_steady_C).chars,
                 number(o->hydration_predicted, 3).chars);
    char *rest = text.chars + used;
    const u64 room = sizeof(text.chars) - (u64)used;
    if (acceptable(o))
    {
        snprintf(rest, room, "%s",
                 o->temperature_shortfall_C > 0.0 ? ": meets the targets (within the 0.05 C tolerance)"
                                                  : ": meets the targets");
        return text;
    }
    char thermal[64] = {}, hydric[64] = {};
    const bool misses_temperature = o->temperature_shortfall_C > 0.0, misses_water = o->hydration_shortfall > 0.0;
    if (misses_temperature)
        snprintf(thermal, sizeof(thermal), "%s %s C",
                 o->temperature_predicted_C > d->rules->target_high_C ? "too hot by" : "too cold by",
                 number(o->temperature_shortfall_C, 2).chars);
    if (misses_water)
        snprintf(hydric, sizeof(hydric), "short of water by %s", number(o->hydration_shortfall, 4).chars);
    if (!misses_temperature && !misses_water) // NaN
        snprintf(rest, room, ": not a number");
    else if (misses_temperature && misses_water)
        snprintf(rest, room, ": %s and %s", thermal, hydric);
    else
        snprintf(rest, room, ": %s", misses_temperature ? thermal : hydric);
    return text;
}

static LongText period_of(Decision *d, u64 hour)
{
    const Microclimate *m = d->places->climate;
    const char *period = m->solar_global_W_m2.values[hour] <= 0.0 ? "night"
                         : m->zenith_deg.values[hour] >= 90.0     ? "twilight"
                                                                  : "day";
    LongText text = {};
    snprintf(text.chars, sizeof(text.chars), "%s (global radiation %.0f W/m2, zenith angle %.1f deg)", period,
             m->solar_global_W_m2.values[hour], m->zenith_deg.values[hour]);
    return text;
}

static bool better(Decision *d, const BehaviourOption *a, const BehaviourOption *b)
{
    const bool hydration_first = d->animal->options.regulation_priority == RegulationPriority_hydration;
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

static bool consider_place(Decision *d, Search *search, const Hour *h, const Place *place, BehaviourOption *result)
{
    const BehaviourOption option = predict(d, h, place);
    if (!search->have_best || better(d, &option, &search->best))
    {
        search->best = option;
        search->have_best = true;
    }
    if (same_place(place, &h->current))
    {
        search->current = option;
        search->have_current = true;
    }
    if (result)
        *result = option;
    return acceptable(&option);
}

static Place best_or_current(Decision *d, const Search *search, const Hour *h)
{
    if (!search->have_best)
    {
        if (explaining(d))
            note(d, "no option was predicted: it stays where it is");
        return h->current;
    }
    const char *first =
        d->animal->options.regulation_priority == RegulationPriority_hydration ? "hydration" : "temperature";
    if (search->have_current && !better(d, &search->best, &search->current))
    {
        if (explaining(d))
        {
            note(d,
                 "no option meets the targets; staying where it is is as good as the best (%s first, "
                 "regulation_priority; ties within 0.05 C and 1e-4 of hydration): it stays, %s",
                 first, verdict(d, &search->current).chars);
        }
        return h->current;
    }
    if (explaining(d))
    {
        note(d,
             "no option meets the targets: the best, with the smallest shortfall in %s (regulation_priority), then in "
             "the other need: %s, %s",
             first, describe(d, &search->best.place).chars, verdict(d, &search->best).chars);
    }
    return search->best.place;
}

static bool can_shelter(Decision *d)
{
    return d->animal->options.behaviour_shelter == BehaviourShelter_thresholds ? d->rules->retreat_count > 0
                                                                               : d->rules->refuge_count > 0;
}

static bool try_refuge(Decision *d, Search *search, const Hour *h, const Place *place)
{
    if (!available(d, h, place))
    {
        if (explaining(d))
            note(d, "  %s: not available (the pond is dry, or under ice)", describe(d, place).chars);
        return false;
    }
    BehaviourOption option = {};
    const bool meets = consider_place(d, search, h, place, &option);
    if (explaining(d))
        note(d, "  %s: %s%s", describe(d, place).chars, verdict(d, &option).chars, meets ? ": it takes it" : "");
    return meets;
}

struct RankedRefuge
{
    Place place;
    f64 outside_C, potential_J_kg;
};

static RankedRefuge rank_refuge(Decision *d, Search *search, const Hour *h, const Place *place, f64 lowest, f64 highest)
{
    BehaviourOption option = {};
    consider_place(d, search, h, place, &option);
    const f64 t = option.temperature_predicted_C;
    f64 potential = conditions_at(d->places, d->rows, &place->microhabitat, position(place), h->conditions_time_s)
                        .soil_water_potential_J_kg;
    if (isnan(potential))
        potential = -INFINITY;
    const f64 outside = maximum(maximum(lowest - t, 0.0), t - highest);
    if (explaining(d))
    {
        const ShortText by = number(outside, 2), water = number(potential, 1);
        note(d, "  %s: predicted %s, %s%s%s, soil water potential %s%s", describe(d, place).chars, degrees(t).chars,
             outside > 0.0 ? "outside the critical limits by " : "within the critical limits",
             outside > 0.0 ? by.chars : "", outside > 0.0 ? " C" : "", isfinite(potential) ? water.chars : "not given",
             isfinite(potential) ? " J/kg" : "");
    }
    return RankedRefuge{*place, outside, potential};
}

// strictly better
static bool wetter(const RankedRefuge *a, const RankedRefuge *b)
{
    if (fabs(a->outside_C - b->outside_C) > thermal_tie_C)
        return a->outside_C < b->outside_C;
    return a->potential_J_kg > b->potential_J_kg + wettest_tie_J_kg;
}

static bool choose_shelter(Decision *d, Search *search, const Hour *h, bool dry, bool usual_first, Place *chosen)
{
    if (explaining(d) && d->rules->refuge_count == 0)
        note(d, "it has no refuges (refuges is empty)");
    switch (d->animal->options.behaviour_shelter)
    {
        case BehaviourShelter_first_in_range:
        {
            d->step = "refuge (first_in_range)";
            if (explaining(d) && d->rules->refuge_count > 0)
            {
                note(d,
                     "shelter (behaviour_shelter = first_in_range): the first refuge, in the order of refuges, that "
                     "meets the targets%s%s",
                     usual_first && d->rules->default_place.microhabitat.kind != MicrohabitatKind_surface
                         ? ", its usual place first"
                         : "",
                     dry ? "; in its first body state for dry in the retreats, being short of water" : "");
            }
            if (usual_first && d->rules->default_place.microhabitat.kind != MicrohabitatKind_surface &&
                try_refuge(d, search, h, &d->rules->default_place))
            {
                *chosen = d->rules->default_place;
                return true;
            }
            for (u64 refuge_index = 0; refuge_index < d->rules->refuge_count; ++refuge_index)
            {
                const Microhabitat *refuge = &d->rules->refuges[refuge_index];
                const Place place = refuge_place(d, refuge, dry);
                if (try_refuge(d, search, h, &place))
                {
                    *chosen = place;
                    return true;
                }
            }
            if (explaining(d) && d->rules->refuge_count > 0)
                note(d, "no refuge meets the targets");
            return false;
        }
        case BehaviourShelter_wettest:
        {
            // ranked by d_CT = max(CT_min - T(t + dt), 0, T(t + dt) - CT_max), then by -Psi_soil
            // (no soil water given: the driest). Psi_soil, not the hour's water gain: over days
            // the animal comes to equilibrium with its soil.
            Place *places = push_array(d->memory->arena, Place, d->rules->refuge_count + 1);
            u64 place_count = 0;
            if (usual_first && d->rules->default_place.microhabitat.kind != MicrohabitatKind_surface &&
                available(d, h, &d->rules->default_place))
            {
                places[place_count++] = d->rules->default_place;
            }
            for (u64 refuge_index = 0; refuge_index < d->rules->refuge_count; ++refuge_index)
            {
                const Microhabitat *refuge = &d->rules->refuges[refuge_index];
                const Place place = refuge_place(d, refuge, dry);
                if (available(d, h, &place))
                    places[place_count++] = place;
            }
            if (place_count == 0)
                return false;
            const f64 lowest = d->animal->parameters.temperature_critical_min_C,
                      highest = d->animal->parameters.temperature_critical_max_C;
            d->step = "refuge (wettest)";
            if (explaining(d))
            {
                note(d,
                     "shelter (behaviour_shelter = wettest): the refuge with the wettest soil among those whose "
                     "predicted temperature is between CT_min %s and CT_max %s (outside them, the closest to them); "
                     "ties within 0.05 C and 0.01 J/kg keep it where it is",
                     degrees(lowest).chars, degrees(highest).chars);
            }
            RankedRefuge best = rank_refuge(d, search, h, &places[0], lowest, highest), current = best;
            bool have_current = same_place(&places[0], &h->current);
            for (u64 i = 1; i < place_count; ++i)
            {
                const RankedRefuge ranked = rank_refuge(d, search, h, &places[i], lowest, highest);
                if (wetter(&ranked, &best))
                    best = ranked;
                if (same_place(&places[i], &h->current))
                {
                    current = ranked;
                    have_current = true;
                }
            }
            *chosen = have_current && !wetter(&best, &current) ? h->current : best.place;
            if (explaining(d))
            {
                note(d, "%s%s",
                     same_place(chosen, &h->current) && !same_place(&best.place, &h->current)
                         ? "staying where it is is as good as the wettest: it stays, "
                         : "the wettest: ",
                     describe(d, chosen).chars);
            }
            return true;
        }
        case BehaviourShelter_thresholds:
            if (d->rules->retreat_count == 0)
            {
                if (explaining(d))
                    note(d, "shelter (behaviour_shelter = thresholds): it has no retreats");
                return false;
            }
            *chosen = burrow_by_soil_temperature(d, h->index);
            return true;
        case BehaviourShelter_count:
            assert(false && "not a behaviour_shelter value");
            break;
    }
    return false;
}

static Place shelter(Decision *d, const Hour *h)
{
    Search search = {};
    Place chosen = {};
    if (choose_shelter(d, &search, h, false, false, &chosen))
        return chosen;
    return best_or_current(d, &search, h);
}

static Place choose(Decision *d, u64 hour, f64 time_s, f64 next_time_s, f64 temperature_core_C, f64 body_mass_kg,
                    const Place *current, f64 time_since_contact_s, const BodyNodes *nodes)
{
    Hour h = {};
    h.nodes = *nodes;
    h.index = hour;
    h.time_s = time_s;
    h.duration_s = next_time_s - time_s;
    h.temperature_core_C = temperature_core_C;
    h.body_mass_kg = body_mass_kg;
    h.hydration = body_mass_kg / d->animal->standard_mass_kg;
    // hysteresis: theta_resume from when theta falls below theta_min until it is back there
    if (h.hydration < d->animal->parameters.hydration_voluntary_min)
        d->memory->recovering = true;
    if (h.hydration >= d->animal->parameters.hydration_resume)
        d->memory->recovering = false;
    h.hydration_target =
        d->memory->recovering ? d->animal->parameters.hydration_resume : d->animal->parameters.hydration_voluntary_min;
    h.current = *current;
    h.time_since_contact_s = time_since_contact_s;
    h.conditions_time_s = time_s + 0.5 * h.duration_s;
    if (explaining(d))
    {
        note(d,
             "the state: body temperature %s, hydration %s (body mass %s g of a standard %s g), in %s, on its soil for "
             "%s min",
             degrees(temperature_core_C).chars, number(h.hydration, 3).chars, number(body_mass_kg * 1000.0, 3).chars,
             number(d->animal->parameters.standard_mass_g, 3).chars, describe(d, current).chars,
             number(time_since_contact_s / 60.0, 0).chars);
        note(d, "regulated: %s%s%s%s", d->animal->parameters.thermoregulation ? "temperature" : "",
             d->animal->parameters.thermoregulation && d->animal->parameters.hydroregulation ? " and " : "",
             d->animal->parameters.hydroregulation ? "water" : "",
             !d->animal->parameters.thermoregulation && !d->animal->parameters.hydroregulation
                 ? "nothing (the setting regulation is empty)"
                 : "");
    }
    if (!d->animal->parameters.thermoregulation && !d->animal->parameters.hydroregulation)
    {
        if (explaining(d))
            note(d, "without regulation the animal is at its usual place, %s",
                 describe(d, &d->rules->default_place).chars);
        return d->rules->default_place;
    }
    if (explaining(d))
        note(d, "the period of the hour: %s; active_periods: %s", period_of(d, hour).chars,
             join(&d->animal->parameters.active_periods).chars);
    if (d->animal->options.behaviour_active == BehaviourActive_thresholds)
    {
        h.conditions_time_s = time_s;
        return choose_by_thresholds(d, &h);
    }

    if (explaining(d))
    {
        if (d->animal->parameters.thermoregulation)
        {
            note(d,
                 "the target range of the body temperature: %s to %s (T_pref %s, VT_min %s, VT_max %s, "
                 "temperature_precision %s; met within 0.05 C)",
                 degrees(d->rules->target_low_C).chars, degrees(d->rules->target_high_C).chars,
                 degrees(d->animal->parameters.temperature_preferred_C).chars,
                 degrees(d->animal->parameters.temperature_voluntary_min_C).chars,
                 degrees(d->animal->parameters.temperature_voluntary_max_C).chars,
                 number(d->animal->parameters.temperature_precision, 2).chars);
        }
        if (d->animal->parameters.hydroregulation)
        {
            if (d->memory->recovering)
                note(d,
                     "the hydration target: %s (hydration_resume: it fell below hydration_voluntary_min %s and has "
                     "not yet recovered)",
                     number(h.hydration_target, 3).chars,
                     number(d->animal->parameters.hydration_voluntary_min, 3).chars);
            else
                note(d, "the hydration target: %s (hydration_voluntary_min)", number(h.hydration_target, 3).chars);
        }
        note(d, "each option is predicted for the end of the hour, in the conditions of the middle of the hour; the "
                "first that meets the targets is taken (behaviour_active = target_range)");
    }

    Search search = {};

    Place chosen = {};
    if (!in_active_period(d, hour))
    {
        if (explaining(d))
            note(d, "the hour is not in an active period: it shelters");
        if (choose_shelter(d, &search, &h, false, true, &chosen))
            return chosen;
        return best_or_current(d, &search, &h); // without refuges: stays
    }
    if (explaining(d))
        note(d, "the hour is in an active period");

    // 1. the place of the parameters
    BehaviourOption default_option = {};
    const bool usual_available = available(d, &h, &d->rules->default_place);
    d->step = "1 usual place";
    if (usual_available)
    {
        const bool meets = consider_place(d, &search, &h, &d->rules->default_place, &default_option);
        if (explaining(d))
        {
            note(d, "1. its usual place, %s: %s%s", describe(d, &d->rules->default_place).chars,
                 verdict(d, &default_option).chars, meets ? ": it goes (or stays) there" : "");
        }
        if (meets)
            return d->rules->default_place;
    }
    else if (explaining(d))
    {
        note(d, "1. its usual place, %s: not available (the pond is dry, or under ice)",
             describe(d, &d->rules->default_place).chars);
    }

    // 2-4. the active places, in order
    bool dry = false; // short of water at the places tried
    const BehaviourOption *usual = usual_available ? &default_option : 0;
    for (u64 kind_index = 0; kind_index < d->animal->options.active_places.count; ++kind_index)
    {
        u32 kind = d->animal->options.active_places.values[kind_index];
        const bool found = kind == ActivePlace_surface ? surface_options(d, &search, &h, usual, &chosen, &dry)
                                                       : water_options(d, &search, &h, usual, &chosen, &dry);
        if (found)
            return chosen;
    }

    // 5. shelter
    if (explaining(d))
        note(d, "5. no place where it can be active meets the targets: it shelters");
    if (choose_shelter(d, &search, &h, dry, false, &chosen))
        return chosen;
    return best_or_current(d, &search, &h);
}

static bool take_place(Place *chosen, const Place *place)
{
    *chosen = *place;
    return true;
}

// predicted T at a trial shade or depth minus the edge of the target range; keeps the last option
struct EdgeSearch
{
    Decision *d;
    Search *search;
    const Hour *h;
    const Posture *posture;
    f64 edge;
    BehaviourOption last;
};

static f64 shade_excess(void *data, f64 shade)
{
    EdgeSearch *e = (EdgeSearch *)data;
    const Place shaded = surface_place(shade, e->posture);
    consider_place(e->d, e->search, e->h, &shaded, &e->last);
    return e->last.temperature_predicted_C - e->edge;
}

static f64 depth_excess(void *data, f64 depth)
{
    EdgeSearch *e = (EdgeSearch *)data;
    const Place at_depth = water_place(e->d, depth);
    consider_place(e->d, e->search, e->h, &at_depth, &e->last);
    return e->last.temperature_predicted_C - e->edge;
}

static bool surface_options(Decision *d, Search *search, const Hour *h, const BehaviourOption *usual, Place *chosen,
                            bool *dry)
{
    const Place *current = &h->current;
    // 2. staying (from elsewhere: the shade of the parameters)
    const bool at_surface = current->microhabitat.kind == MicrohabitatKind_surface;
    const Place base =
        at_surface ? *current : surface_place(d->animal->parameters.shade_percent, &d->animal->default_posture);
    BehaviourOption base_option = {};
    d->step = "2 surface: stay";
    if (usual && same_place(&base, &d->rules->default_place))
    {
        base_option = *usual;
        if (explaining(d))
            note(d, "2. at the surface, staying: %s is its usual place, predicted in step 1", describe(d, &base).chars);
    }
    else
    {
        const bool meets = consider_place(d, search, h, &base, &base_option);
        if (explaining(d))
        {
            note(d, "2. at the surface, %s%s: %s%s", at_surface ? "staying where it is, " : "from elsewhere, ",
                 describe(d, &base).chars, verdict(d, &base_option).chars, meets ? ": it takes it" : "");
        }
        if (meets)
            return take_place(chosen, &base);
    }
    const bool hot = d->animal->parameters.thermoregulation &&
                     base_option.temperature_predicted_C > d->rules->target_high_C + thermal_tolerance_C;
    const bool cold = d->animal->parameters.thermoregulation &&
                      base_option.temperature_predicted_C < d->rules->target_low_C - thermal_tolerance_C;
    const bool short_of_water = d->animal->parameters.hydroregulation && base_option.hydration_shortfall > 0.0;
    *dry = *dry || short_of_water;

    // 3. the orientation of the need, with each body state whose `when` answers an unmet need
    // (else the orientation alone); step 4 uses the first of these postures
    Orientation orientation = base.posture.orientation;
    const bool orientable = orientation_matters(&d->animal->options);
    if (orientable)
    {
        if (hot)
            orientation = Orientation_parallel_to_sun;
        if (cold)
            orientation = Orientation_normal_to_sun;
    }
    const ModelOptions *options = &d->animal->options;
    Posture *postures = push_array(d->memory->arena, Posture, options->body_state_count + 1);
    u64 posture_count = 0;
    for (u64 i = 0; i < options->body_state_count; ++i)
    {
        const BodyState *state = &options->body_states[i];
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
    d->step = "3 surface: posture";
    bool tried = false;
    for (u64 k = 0; k < posture_count; ++k)
    {
        const Posture *candidate = &postures[k];
        if (same_posture(candidate, &base.posture))
            continue;
        tried = true;
        Place place = base;
        place.posture = *candidate;
        BehaviourOption option = {};
        const bool meets = consider_place(d, search, h, &place, &option);
        if (explaining(d))
            note(d, "3. a posture, %s: %s%s", describe(d, &place).chars, verdict(d, &option).chars,
                 meets ? ": it takes it" : "");
        if (meets)
            return take_place(chosen, &place);
    }
    if (!tried && explaining(d))
    {
        note(d, "3. no other posture to try%s",
             (hot || cold) && !orientable ? " (the orientation does not matter with silhouette = zenith)" : "");
    }

    // 4. the shade s with T(t + dt; s) = T_high (hot) or T_low (cold), by Brent's method
    const Microclimate *climate = d->places->climate;
    const f64 shade_min = climate->shade_min_percent.values[h->index],
              shade_max = climate->shade_max_percent.values[h->index];
    d->step = "4 surface: shade";
    if (shade_max > shade_min && (hot || cold))
    {
        const f64 edge = hot ? d->rules->target_high_C : d->rules->target_low_C;
        EdgeSearch e = {d, search, h, &posture, edge, {}};
        const f64 at_minimum = shade_excess(&e, shade_min);
        const BehaviourOption minimum_option = e.last;
        const f64 at_maximum = shade_excess(&e, shade_max);
        const BehaviourOption maximum_option = e.last;
        if (explaining(d))
        {
            note(d,
                 "4. the shade, between the minimum %s%% and the maximum %s%% of the hour, at which the predicted "
                 "temperature is at the %s edge, %s: at the minimum %s, at the maximum %s",
                 number(shade_min, 1).chars, number(shade_max, 1).chars, hot ? "upper" : "lower", degrees(edge).chars,
                 degrees(minimum_option.temperature_predicted_C).chars,
                 degrees(maximum_option.temperature_predicted_C).chars);
        }
        if (at_minimum * at_maximum < 0.0)
        {
            const f64 shade =
                brent_root(shade_excess, &e, shade_min, at_minimum, shade_max, at_maximum, shade_tolerance_percent);
            if (e.last.place.shade_percent != shade)
                shade_excess(&e, shade);
            const bool meets = acceptable(&e.last);
            if (explaining(d))
            {
                note(d, "  found by Brent's method (to 0.5%%): %s: %s%s", describe(d, &e.last.place).chars,
                     verdict(d, &e.last).chars, meets ? ": it takes it" : "");
            }
            if (meets)
                return take_place(chosen, &e.last.place);
        }
        else if (explaining(d))
        {
            note(d, "  not bracketed: no shade in the range brings it to the edge");
        }
        if (acceptable(&minimum_option))
        {
            if (explaining(d))
                note(d, "  the minimum shade meets the targets: it takes it");
            return take_place(chosen, &minimum_option.place);
        }
        if (acceptable(&maximum_option))
        {
            if (explaining(d))
                note(d, "  the maximum shade meets the targets: it takes it");
            return take_place(chosen, &maximum_option.place);
        }
    }
    else if (shade_max > shade_min && short_of_water)
    {
        const Place place = surface_place(shade_max, &posture);
        BehaviourOption option = {};
        const bool meets = consider_place(d, search, h, &place, &option);
        if (explaining(d))
        {
            note(d, "4. short of water only: the maximum shade, %s: %s%s", describe(d, &place).chars,
                 verdict(d, &option).chars, meets ? ": it takes it" : "");
        }
        if (meets)
            return take_place(chosen, &place);
    }
    else if (explaining(d))
    {
        if (shade_max > shade_min)
            note(d, "4. the shade is not tried (neither too hot, too cold nor short of water)");
        else
            note(d, "4. the shade cannot change this hour (minimum and maximum shade %s%%)",
                 number(shade_min, 1).chars);
    }
    return false;
}

static bool water_options(Decision *d, Search *search, const Hour *h, const BehaviourOption *usual, Place *chosen,
                          bool *dry)
{
    if (!climate_water_present(d->places->climate, h->index))
    {
        if (explaining(d))
            note(d, "2. in the water: the pond is dry");
        return false;
    }
    const Place water = water_place(d, d->rules->water_depth_min);
    if (blocked_by_ice(d->animal, d->places->climate, h->index, &h->current, &water))
    {
        if (explaining(d))
            note(d, "2. in the water: ice covers the pond");
        return false;
    }
    // 2. staying, at its depth within the range (from elsewhere: the usual depth)
    const Place *current = &h->current;
    const bool in_water = current->microhabitat.kind == MicrohabitatKind_water;
    const f64 depth =
        in_water ? minimum(maximum(current->water_depth_fraction, d->rules->water_depth_min), d->rules->water_depth_max)
                 : d->animal->parameters.water_depth_fraction;
    const Place base = water_place(d, depth);
    BehaviourOption base_option = {};
    d->step = "2 water: stay";
    if (usual && same_place(&base, &d->rules->default_place))
    {
        base_option = *usual;
        if (explaining(d))
            note(d, "2. in the water, staying: %s is its usual place, predicted in step 1", describe(d, &base).chars);
    }
    else
    {
        const bool meets = consider_place(d, search, h, &base, &base_option);
        if (explaining(d))
        {
            note(d, "2. in the water, %s%s: %s%s",
                 in_water ? "staying where it is, " : "from elsewhere, at its usual depth, ", describe(d, &base).chars,
                 verdict(d, &base_option).chars, meets ? ": it takes it" : "");
        }
        if (meets)
            return take_place(chosen, &base);
    }
    const bool hot = d->animal->parameters.thermoregulation &&
                     base_option.temperature_predicted_C > d->rules->target_high_C + thermal_tolerance_C;
    const bool cold = d->animal->parameters.thermoregulation &&
                      base_option.temperature_predicted_C < d->rules->target_low_C - thermal_tolerance_C;
    *dry = *dry || (d->animal->parameters.hydroregulation && base_option.hydration_shortfall > 0.0);

    // 3. the depth d with T(t + dt; d) = T_high (hot) or T_low (cold), by Brent's method
    d->step = "3 water: depth";
    if (d->rules->water_depth_max > d->rules->water_depth_min && (hot || cold))
    {
        const f64 edge = hot ? d->rules->target_high_C : d->rules->target_low_C;
        EdgeSearch e = {d, search, h, 0, edge, {}};
        const f64 at_shallowest = depth_excess(&e, d->rules->water_depth_min);
        const BehaviourOption shallowest = e.last;
        const f64 at_deepest = depth_excess(&e, d->rules->water_depth_max);
        const BehaviourOption deepest = e.last;
        if (explaining(d))
        {
            note(d,
                 "3. the depth, between %s and %s (water_depth_range), at which the predicted temperature is at the %s "
                 "edge, %s: shallowest %s, deepest %s",
                 number(d->rules->water_depth_min, 3).chars, number(d->rules->water_depth_max, 3).chars,
                 hot ? "upper" : "lower", degrees(edge).chars, degrees(shallowest.temperature_predicted_C).chars,
                 degrees(deepest.temperature_predicted_C).chars);
        }
        if (at_shallowest * at_deepest < 0.0)
        {
            const f64 depth = brent_root(depth_excess, &e, d->rules->water_depth_min, at_shallowest,
                                         d->rules->water_depth_max, at_deepest, depth_tolerance_fraction);
            if (e.last.place.water_depth_fraction != depth)
                depth_excess(&e, depth);
            const bool meets = acceptable(&e.last);
            if (explaining(d))
            {
                note(d, "  found by Brent's method (to 0.005): %s: %s%s", describe(d, &e.last.place).chars,
                     verdict(d, &e.last).chars, meets ? ": it takes it" : "");
            }
            if (meets)
                return take_place(chosen, &e.last.place);
        }
        else if (explaining(d))
        {
            note(d, "  not bracketed: no depth in the range brings it to the edge");
        }
        if (acceptable(&shallowest))
        {
            if (explaining(d))
                note(d, "  the shallowest depth meets the targets: it takes it");
            return take_place(chosen, &shallowest.place);
        }
        if (acceptable(&deepest))
        {
            if (explaining(d))
                note(d, "  the deepest depth meets the targets: it takes it");
            return take_place(chosen, &deepest.place);
        }
    }
    else if (explaining(d))
    {
        note(d, "%s",
             d->rules->water_depth_max > d->rules->water_depth_min
                 ? "3. the depth is not tried (neither too hot nor too cold)"
                 : "3. a single depth (water_depth_range): no thermoregulation in water");
    }
    return false;
}

// night: no global radiation; twilight: light with the sun below the horizon; else day
static bool in_active_period(Decision *d, u64 hour)
{
    const Microclimate *m = d->places->climate;
    const OptionList *periods = &d->animal->options.active_periods;
    if (m->solar_global_W_m2.values[hour] <= 0.0)
        return has(periods, ActivePeriod_night);
    if (m->zenith_deg.values[hour] >= 90.0)
        return has(periods, ActivePeriod_twilight);
    return has(periods, ActivePeriod_day);
}

static f64 soil_temperature_C(Decision *d, const Microhabitat *retreat, u64 hour)
{
    const Microclimate *m = d->places->climate;
    const SoilProfile *soil = &(retreat->shaded_ground ? m->shaded_soil : m->open_soil);
    return node_value(&soil->temperature_C, retreat->node, hour);
}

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

static bool is_active(const BehaviourRules *rules, const Animal *animal, const Place *place, f64 temperature_core_C,
                      f64 body_mass_kg)
{
    const MicrohabitatKind kind = place->microhabitat.kind;
    return ((kind == MicrohabitatKind_surface && rules->active_at_surface) ||
            (kind == MicrohabitatKind_water && rules->active_in_water)) &&
           temperature_core_C >= animal->parameters.temperature_voluntary_min_C &&
           temperature_core_C <= animal->parameters.temperature_voluntary_max_C &&
           body_mass_kg / animal->standard_mass_kg >= animal->parameters.hydration_voluntary_min;
}

static Place choose_place(const BehaviourRules *rules, BehaviourMemory *memory, const Animal *animal,
                          const BodyInputs *inputs, const PlaceConditions *places, PlaceRows *rows, u64 hour,
                          f64 time_s, f64 next_time_s, f64 temperature_core_C, f64 body_mass_kg, const Place *current,
                          f64 time_since_contact_s, const BodyNodes *nodes)
{
    TimeBlock("behaviour decision");
    const BodyNodes no_nodes = no_body_nodes;
    if (!nodes)
        nodes = &no_nodes;
    TemporaryMemory temporary = begin_temporary_memory(memory->arena);
    Decision d = {rules, memory, animal, inputs, places, rows, ""};
    const Place chosen =
        choose(&d, hour, time_s, next_time_s, temperature_core_C, body_mass_kg, current, time_since_contact_s, nodes);
    end_temporary_memory(temporary);
    return chosen;
}

static bool blocked_by_ice(const Animal *animal, const Microclimate *climate, u64 hour, const Place *from,
                           const Place *to)
{
    return to->microhabitat.kind == MicrohabitatKind_water && from->microhabitat.kind != MicrohabitatKind_water &&
           climate_water_iced(climate, hour) && !animal->parameters.enters_water_under_ice;
}

static Place dry_bed(const Animal *animal)
{
    Place place = {};
    place.microhabitat.kind = MicrohabitatKind_surface;
    place.microhabitat.node = 0;
    place.shade_percent = animal->parameters.shade_percent;
    place.posture = animal->default_posture;
    return place;
}
