#include "behaviour.h"
#include "../core/types.h"
#include "../core/errors.h"

#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <string>
#include <vector>

#include "../core/profiler.h"
#include "../numerics/root_finding.h"

// a predicted temperature this close to the target range counts as in it (the shade is
// solved to this precision)
const f64 thermal_tolerance_C = 0.05;
const f64 shade_tolerance_percent = 0.5;
const f64 depth_tolerance_fraction = 0.005; // the depth in water, as a fraction of the pond depth
// options whose shortfalls differ by less than these are equally good
const f64 thermal_tie_C = 0.05;
const f64 hydric_tie = 1e-4;
// soil water potentials that differ by less than this are equally wet (J/kg)
const f64 wettest_tie_J_kg = 0.01;

static bool same_posture(const Posture *a, const Posture *b)
{
    return a->orientation == b->orientation && a->body_state == b->body_state;
}

// numbers in the words of an explanation
static std::string number(f64 x, s32 decimals)
{
    char text[48];
    snprintf(text, sizeof text, "%.*f", decimals, x);
    return text;
}
static std::string degrees(f64 x)
{
    return number(x, 2) + " C";
}
static std::string join(const std::vector<std::string> *words)
{
    if (words->empty())
        return "none";
    std::string text = (*words)[0];
    for (u64 i = 1; i < words->size(); ++i)
        text += ", " + (*words)[i];
    return text;
}

static std::string describe_place(const Place *place, const Microclimate *climate, const ModelOptions *options)
{
    std::string text;
    const Microhabitat &m = place->microhabitat;
    if (m.kind == MicrohabitatKind_surface)
    {
        text = "the surface at " + number(place->shade_percent, 1) + "% shade";
    }
    else if (m.kind == MicrohabitatKind_water)
    {
        text = "the water at depth fraction " + number(place->water_depth_fraction, 3);
    }
    else
    {
        char depth[32];
        snprintf(depth, sizeof depth, "%g", climate->depths_cm[m.node]);
        text =
            std::string("a retreat ") + depth + " cm deep under " + (m.shaded_ground ? "shaded" : "open") + " ground";
    }
    if (place->posture.orientation == Orientation_normal_to_sun)
        text += ", normal to the sun";
    if (place->posture.orientation == Orientation_parallel_to_sun)
        text += ", parallel to the sun";
    if (place->posture.body_state != 0)
    {
        assert(place->posture.body_state < options->body_states.size());
        text += ", " + options->body_states[place->posture.body_state].name;
    }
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

// the time, state and current place of a decision
struct Hour
{
    u64 index;
    f64 time_s, duration_s;
    f64 temperature_core_C, body_mass_kg, hydration;
    f64 hydration_target;
    Place current;
    f64 time_since_contact_s;
    // when the conditions of an option are taken: the middle of the hour (the target_range
    // rules predict the coming hour) or its start (the threshold rules use the steady state
    // of the hour)
    f64 conditions_time_s;
    BodyNodes nodes; // the shell and limbs (NaN: none, or at the core temperature)
};

// Everything a decision works with: the rules and the memory of the behaviour, the animal
// and what it brings to an evaluation, the places, and the step of the rules whose options
// are being predicted (for the explanation).
struct Decision
{
    const BehaviourRules *rules;
    BehaviourMemory *memory;
    const Animal *animal;
    const BodyInputs *inputs;
    const PlaceConditions *places;
    PlaceRows *rows; // the rows of places kept by the run
    const char *step;
};

// the options predicted in a decision: the best so far and that of the current place
struct Search
{
    BehaviourOption best, current;
    bool have_best, have_current;
};

// the record of a decision, only when explaining
static bool explaining(Decision *d)
{
    return d->memory->explanation != nullptr;
}
static void note(Decision *d, const char *text_text)
{
    const std::string text = text_text;
    d->memory->explanation->steps.push_back(text);
}
static std::string describe(Decision *d, const Place *place)
{
    return describe_place(place, d->places->climate, &d->animal->options);
}

// the steps of a decision, each a function of the decision (defined below, in the order of
// the rules)
static Place surface_place(f64 shade_percent, const Posture *posture);
static Place refuge_place(Decision *d, const Microhabitat *refuge, bool dry);
static Place water_place(Decision *d, f64 depth_fraction); // in water at a depth, the posture of the parameters
// false for the water of a dry pond, and for that of a pond under ice to an animal elsewhere
// that cannot enter it (enters_water_under_ice)
static bool available(Decision *d, const Hour *h, const Place *place);
static BehaviourOption predict(Decision *d, const Hour *hour, const Place *place);
static BehaviourOption predict_steady(Decision *d, const Hour *hour, const Place *place); // the full steady state
static bool acceptable(const BehaviourOption *option);
static std::string verdict(Decision *d,
                           const BehaviourOption *option); // the prediction of an option and how it meets the targets
static std::string period_of(Decision *d, u64 hour);       // the period of an hour and why
static bool better(Decision *d, const BehaviourOption *a, const BehaviourOption *b); // a strictly better than b
// predicts a place, keeps it in the search, and says whether it meets the targets
static bool consider_place(Decision *d, Search *search, const Hour *hour, const Place *place, BehaviourOption *result);
// the best option of the search, or the current place if that is as good
static Place best_or_current(Decision *d, const Search *search, const Hour *hour);
static bool can_shelter(Decision *d); // whether the animal has a refuge for behaviour_shelter
// The refuge for the hour by behaviour_shelter (`dry`: the water-conserving posture in
// the retreats; `usual_first`: the usual place first if that is a refuge). False when
// there is no refuge, or none meets the targets (first_in_range).
static bool choose_shelter(Decision *d, Search *search, const Hour *hour, bool dry, bool usual_first, Place *chosen);
static Place shelter(Decision *d, const Hour *hour); // the refuge for the hour, or the best one
static Place choose(Decision *d, u64 hour, f64 time_s, f64 next_time_s, f64 temperature_core_C, f64 body_mass_kg,
                    const Place *current, f64 time_since_contact_s, const BodyNodes *nodes);
// the options at the surface (staying, a posture, the shade) and in the water (staying,
// the depth) of the target-range rules: true, with the place, when one meets the targets;
// `usual` is the option of the usual place (if it was predicted), `dry` is set when the
// animal is short of water there
static bool surface_options(Decision *d, Search *search, const Hour *hour, const BehaviourOption *usual, Place *chosen,
                            bool *dry);
static bool water_options(Decision *d, Search *search, const Hour *hour, const BehaviourOption *usual, Place *chosen,
                          bool *dry);
static bool in_active_period(Decision *d, u64 hour);
static f64 soil_temperature_C(Decision *d, const Microhabitat *retreat, u64 hour);
static bool in_threshold_active_period(Decision *d, u64 hour); // with the crepuscular rule
static Place burrow_by_soil_temperature(Decision *d, u64 hour);
static Place choose_by_thresholds(Decision *d, const Hour *hour);

static BehaviourRules make_behaviour_rules(const Parameters *p, const Animal *animal, const PlaceConditions *places)
{
    BehaviourRules rules = {};
    rules.water_depth_max = 1.0;
    rules.active_at_surface = true;
    const Microclimate &climate = *places->climate;
    rules.default_place.microhabitat = parse_microhabitat(p->microhabitat.c_str(), &climate, 0);
    rules.default_place.shade_percent = p->shade_percent;
    rules.default_place.water_depth_fraction = p->water_depth_fraction;
    rules.default_place.posture = animal->default_posture;
    if (rules.default_place.microhabitat.kind == MicrohabitatKind_surface)
        check_shade(&climate, p->shade_percent);
    if (failed())
        return {};

    // in water, the depths the animal reaches, d_min to d_max (fractions of the pond depth)
    const std::vector<f64> &range = p->water_depth_range;
    if (range.size() != 2 || !(0.0 <= range[0] && range[0] <= range[1] && range[1] <= 1.0))
    {
        fail("water_depth_range must be two depth fractions, 0 <= shallowest <= deepest <= 1");
        return {};
    }
    rules.water_depth_min = range[0];
    rules.water_depth_max = range[1];
    if (p->water_depth_fraction < rules.water_depth_min || p->water_depth_fraction > rules.water_depth_max)
    {
        fail("water_depth_fraction must be within water_depth_range");
        return {};
    }
    const ModelOptions &o = animal->options;
    rules.active_at_surface = has(&o.active_places, ActivePlace_surface);
    rules.active_in_water = has(&o.active_places, ActivePlace_water);
    if (rules.active_in_water && !climate_has_water(&climate))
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
    if (rules.active_in_water && o.behaviour_active == BehaviourActive_thresholds)
    {
        fail("the threshold rules (behaviour_active = thresholds) are for the surface: active_places must be "
             "surface");
        return {};
    }

    const std::vector<u32> &refuges = animal->options.refuges;
    // the retreats: at the depths of retreat_depths_cm, or, when it is empty, at every soil
    // node of the microclimate below the surface (whatever NicheMapR's DEP)
    std::vector<f64> depths;
    if (has(&refuges, Refuge_soil))
    {
        depths = p->retreat_depths_cm.empty() ? soil_depths_below_surface(&climate) : p->retreat_depths_cm;
    }
    sort_increasing(depths.data(), depths.size());
    for (f64 depth : depths)
    {
        if (depth <= 0.0)
        {
            fail("retreat_depths_cm: retreats must be below the surface");
            return {};
        }
        const u64 node = soil_node_at(&climate, depth, "retreat_depths_cm");
        for (u32 ground : animal->options.retreat_ground)
        {
            if (ground == RetreatGround_shaded && !shaded_ground_available(&climate))
                return {};
            Microhabitat retreat = {};
            retreat.kind = MicrohabitatKind_retreat;
            retreat.shaded_ground = ground == RetreatGround_shaded;
            retreat.node = node;
            rules.retreats.push_back(retreat);
        }
    }

    // all refuges, in the order of the parameter refuges
    for (u32 refuge : refuges)
    {
        if (refuge == Refuge_soil)
        {
            rules.refuges.insert(rules.refuges.end(), rules.retreats.begin(), rules.retreats.end());
        }
        else
        {
            if (!climate_has_water(&climate))
            {
                fail("refuges: water needs the water temperature in the microclimate");
                return {};
            }
            Microhabitat water = {};
            water.kind = MicrohabitatKind_water;
            rules.refuges.push_back(water);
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
    // the target range of the body temperature, with p = temperature_precision:
    //   T_low  = T_pref - (1 - p) (T_pref - VT_min)
    //   T_high = T_pref + (1 - p) (VT_max - T_pref)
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
    // in a retreat, short of water: its first body state for dry (when=dry), if it has one
    if (refuge->kind == MicrohabitatKind_retreat && dry)
    {
        const std::vector<BodyState> &states = d->animal->options.body_states;
        for (u64 i = 0; i < states.size(); ++i)
        {
            if (states[i].when_dry)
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
    // body temperature at the end of the hour: the core balance (Eq. 7) linearised at the
    // current temperature T, dT/dt = (T_ss - T) / tau, with the time constant tau of the
    // model (core/animal.cpp; with a shell or limbs, at their present temperatures and with
    // the time constant of the whole body), has the steady state
    //   T_ss = T + tau dT/dt
    // and over the hour dt the solution and its mean
    //   T(t + dt) = T_ss + (T - T_ss) exp(-dt / tau)
    //   T_mean    = T_ss + (T - T_ss) (tau / dt) (1 - exp(-dt / tau))
    const Fluxes now = fluxes(d->animal, d->inputs, &c, contact, h->temperature_core_C, h->body_mass_kg,
                              &place->posture, true, nullptr, &h->nodes);
    const f64 tau = now.time_constant_s;
    f64 end_temperature = h->temperature_core_C, mean_temperature = h->temperature_core_C;
    f64 steady_temperature = h->temperature_core_C;
    // (with a shell or limbs the rate is that of the mean temperature of the body, the heat it
    // gains from the environment over its whole heat capacity: the core alone would show
    // only the heat that has reached it through the shell)
    if (tau > 0.0 && isfinite(tau))
    {
        const f64 target = h->temperature_core_C + tau * now.temperature_body_rate_K_s;
        steady_temperature = target;
        const f64 decay = exp(-dt / tau);
        end_temperature = target + (h->temperature_core_C - target) * decay;
        mean_temperature = target + (h->temperature_core_C - target) * (tau / dt) * (1.0 - decay);
    }
    // hydration at the end of the hour, from the net water gain m_st at the mean
    // temperature: theta(t + dt) = (m + m_st dt) / W
    const SkinGuess guess = guess_from(&now.skin);
    const Fluxes mean = fluxes(d->animal, d->inputs, &c, contact, mean_temperature, h->body_mass_kg, &place->posture,
                               false, &guess, &h->nodes);
    BehaviourOption option = {};
    option.place = *place;
    option.temperature_predicted_C = end_temperature;
    option.temperature_steady_C = steady_temperature;
    option.hydration_predicted = (h->body_mass_kg + mean.storage_kg_s * dt) / d->animal->standard_mass_kg;
    // shortfalls, zero when the regulation is off:
    //   d_T     = max(T_low - T(t + dt), 0, T(t + dt) - T_high)
    //   d_theta = max(theta_target - theta(t + dt), 0)
    option.temperature_shortfall_C =
        d->animal->parameters.thermoregulation
            ? maximum(maximum(d->rules->target_low_C - end_temperature, 0.0), end_temperature - d->rules->target_high_C)
            : 0.0;
    option.hydration_shortfall =
        d->animal->parameters.hydroregulation ? maximum(h->hydration_target - option.hydration_predicted, 0.0) : 0.0;
    if (explaining(d))
        d->memory->explanation->options.push_back({option, d->step});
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
        d->memory->explanation->options.push_back({option, d->step});
    return option;
}

static bool acceptable(const BehaviourOption *o)
{
    return o->temperature_shortfall_C <= thermal_tolerance_C && o->hydration_shortfall <= 0.0;
}

static std::string verdict(Decision *d, const BehaviourOption *o)
{
    std::string text = "predicted " + degrees(o->temperature_predicted_C) + " at the end of the hour (steady state " +
                       degrees(o->temperature_steady_C) + "), hydration " + number(o->hydration_predicted, 3);
    if (acceptable(o))
    {
        text += o->temperature_shortfall_C > 0.0 ? ": meets the targets (within the 0.05 C tolerance)"
                                                 : ": meets the targets";
        return text;
    }
    std::vector<std::string> misses;
    if (o->temperature_shortfall_C > 0.0)
    {
        misses.push_back((o->temperature_predicted_C > d->rules->target_high_C ? "too hot by " : "too cold by ") +
                         number(o->temperature_shortfall_C, 2) + " C");
    }
    if (o->hydration_shortfall > 0.0)
        misses.push_back("short of water by " + number(o->hydration_shortfall, 4));
    if (misses.empty()) // a prediction that is not a number
        return text + ": not a number";
    text += ": " + misses[0];
    if (misses.size() > 1)
        text += " and " + misses[1];
    return text;
}

static std::string period_of(Decision *d, u64 hour)
{
    const Microclimate &m = *d->places->climate;
    const char *period = m.solar_global_W_m2[hour] <= 0.0 ? "night" : m.zenith_deg[hour] >= 90.0 ? "twilight" : "day";
    return std::string(period) + " (global radiation " + number(m.solar_global_W_m2[hour], 0) + " W/m2, zenith angle " +
           number(m.zenith_deg[hour], 1) + " deg)";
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
    // no option meets the targets: the best one, or staying where it is if that is as good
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
            note(d, (std::string("no option meets the targets; staying where it is is as good as the best (") + first +
                     " first, regulation_priority; ties within 0.05 C and 1e-4 of hydration): it stays, " +
                     verdict(d, &search->current))
                        .c_str());
        }
        return h->current;
    }
    if (explaining(d))
    {
        note(d, (std::string("no option meets the targets: the best, with the smallest shortfall in ") + first +
                 " (regulation_priority), then in the other need: " + describe(d, &search->best.place) + ", " +
                 verdict(d, &search->best))
                    .c_str());
    }
    return search->best.place;
}

static bool can_shelter(Decision *d)
{
    return d->animal->options.behaviour_shelter == BehaviourShelter_thresholds ? !d->rules->retreats.empty()
                                                                               : !d->rules->refuges.empty();
}

// first_in_range: whether a refuge is available and meets the targets
static bool try_refuge(Decision *d, Search *search, const Hour *h, const Place *place)
{
    if (!available(d, h, place))
    {
        if (explaining(d))
            note(d, ("  " + describe(d, place) + ": not available (the pond is dry, or under ice)").c_str());
        return false;
    }
    BehaviourOption option = {};
    const bool meets = consider_place(d, search, h, place, &option);
    if (explaining(d))
        note(d, ("  " + describe(d, place) + ": " + verdict(d, &option) + (meets ? ": it takes it" : "")).c_str());
    return meets;
}

// wettest: a refuge, how far its predicted temperature is outside the critical limits and its
// soil water potential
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
        note(d, ("  " + describe(d, place) + ": predicted " + degrees(t) +
                 (outside > 0.0 ? ", outside the critical limits by " + number(outside, 2) + " C"
                                : ", within the critical limits") +
                 ", soil water potential " +
                 (isfinite(potential) ? number(potential, 1) + " J/kg" : std::string("not given")))
                    .c_str());
    }
    return RankedRefuge{*place, outside, potential};
}

// wettest: whether refuge a is strictly better than b
static bool wetter(const RankedRefuge *a, const RankedRefuge *b)
{
    if (fabs(a->outside_C - b->outside_C) > thermal_tie_C)
        return a->outside_C < b->outside_C;
    return a->potential_J_kg > b->potential_J_kg + wettest_tie_J_kg;
}

static bool choose_shelter(Decision *d, Search *search, const Hour *h, bool dry, bool usual_first, Place *chosen)
{
    if (explaining(d) && d->rules->refuges.empty())
        note(d, "it has no refuges (refuges is empty)");
    switch (d->animal->options.behaviour_shelter)
    {
        case BehaviourShelter_first_in_range:
        {
            // the first refuge whose predicted temperature and hydration are in their targets
            d->step = "refuge (first_in_range)";
            if (explaining(d) && !d->rules->refuges.empty())
            {
                note(d,
                     ("shelter (behaviour_shelter = first_in_range): the first refuge, in the order of refuges, that "
                      "meets "
                      "the targets" +
                      std::string(usual_first && d->rules->default_place.microhabitat.kind != MicrohabitatKind_surface
                                      ? ", its usual place first"
                                      : "") +
                      std::string(dry ? "; in its first body state for dry in the retreats, being short of water" : ""))
                         .c_str());
            }
            if (usual_first && d->rules->default_place.microhabitat.kind != MicrohabitatKind_surface &&
                try_refuge(d, search, h, &d->rules->default_place))
            {
                *chosen = d->rules->default_place;
                return true;
            }
            for (const Microhabitat &refuge : d->rules->refuges)
            {
                const Place place = refuge_place(d, &refuge, dry);
                if (try_refuge(d, search, h, &place))
                {
                    *chosen = place;
                    return true;
                }
            }
            if (explaining(d) && !d->rules->refuges.empty())
                note(d, "no refuge meets the targets");
            return false;
        }
        case BehaviourShelter_wettest:
        {
            // the refuge with the wettest soil, the highest soil water potential Psi_soil (the
            // water: 0; no soil water given: the driest), among those whose predicted temperature
            // is between CT_min and CT_max; outside them, the one closest to them first: refuges
            // are ranked by
            //   d_CT = max(CT_min - T(t + dt), 0, T(t + dt) - CT_max), then by -Psi_soil
            // (ties: staying where it is, then the order of the refuges). Psi_soil, not the
            // water gained in the hour: a hydrated animal loses water to any soil, fastest to the
            // wettest, which conducts best, but over days it comes to equilibrium with its soil.
            Place *places = push_array(&d->memory->scratch, Place, d->rules->refuges.size() + 1);
            u64 place_count = 0;
            if (usual_first && d->rules->default_place.microhabitat.kind != MicrohabitatKind_surface &&
                available(d, h, &d->rules->default_place))
            {
                places[place_count++] = d->rules->default_place;
            }
            for (const Microhabitat &refuge : d->rules->refuges)
            {
                const Place place = refuge_place(d, &refuge, dry);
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
                note(d, ("shelter (behaviour_shelter = wettest): the refuge with the wettest soil among those whose "
                         "predicted "
                         "temperature is between CT_min " +
                         degrees(lowest) + " and CT_max " + degrees(highest) +
                         " (outside them, the closest to them); ties within 0.05 C and 0.01 J/kg keep it where it is")
                            .c_str());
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
                note(d, (same_place(chosen, &h->current) && !same_place(&best.place, &h->current)
                             ? "staying where it is is as good as the wettest: it stays, " + describe(d, chosen)
                             : "the wettest: " + describe(d, chosen))
                            .c_str());
            }
            return true;
        }
        case BehaviourShelter_thresholds:
            if (d->rules->retreats.empty())
            {
                if (explaining(d))
                    note(d, "shelter (behaviour_shelter = thresholds): it has no retreats");
                return false;
            }
            *chosen = burrow_by_soil_temperature(d, h->index);
            return true;
        case BehaviourShelter_count: // the count, not a value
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
    // the hydration target, with hysteresis: theta_min (hydration_voluntary_min), or
    // theta_resume (hydration_resume) from when theta falls below theta_min until it is back
    // at theta_resume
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
        note(d, ("the state: body temperature " + degrees(temperature_core_C) + ", hydration " +
                 number(h.hydration, 3) + " (body mass " + number(body_mass_kg * 1000.0, 3) + " g of a standard " +
                 number(d->animal->parameters.standard_mass_g, 3) + " g), in " + describe(d, current) +
                 ", on its soil for " + number(time_since_contact_s / 60.0, 0) + " min")
                    .c_str());
        note(d, ("regulated: " + std::string(d->animal->parameters.thermoregulation ? "temperature" : "") +
                 (d->animal->parameters.thermoregulation && d->animal->parameters.hydroregulation ? " and " : "") +
                 (d->animal->parameters.hydroregulation ? "water" : "") +
                 (!d->animal->parameters.thermoregulation && !d->animal->parameters.hydroregulation
                      ? "nothing (the setting regulation is empty)"
                      : ""))
                    .c_str());
    }
    if (!d->animal->parameters.thermoregulation && !d->animal->parameters.hydroregulation)
    {
        if (explaining(d))
            note(d, ("without regulation the animal is at its usual place, " + describe(d, &d->rules->default_place))
                        .c_str());
        return d->rules->default_place;
    }
    if (explaining(d))
        note(d, ("the period of the hour: " + period_of(d, hour) +
                 "; active_periods: " + join(&d->animal->parameters.active_periods))
                    .c_str());
    if (d->animal->options.behaviour_active == BehaviourActive_thresholds)
    {
        h.conditions_time_s = time_s;
        return choose_by_thresholds(d, &h);
    }

    if (explaining(d))
    {
        if (d->animal->parameters.thermoregulation)
        {
            note(d, ("the target range of the body temperature: " + degrees(d->rules->target_low_C) + " to " +
                     degrees(d->rules->target_high_C) + " (T_pref " +
                     degrees(d->animal->parameters.temperature_preferred_C) + ", VT_min " +
                     degrees(d->animal->parameters.temperature_voluntary_min_C) + ", VT_max " +
                     degrees(d->animal->parameters.temperature_voluntary_max_C) + ", temperature_precision " +
                     number(d->animal->parameters.temperature_precision, 2) + "; met within 0.05 C)")
                        .c_str());
        }
        if (d->animal->parameters.hydroregulation)
        {
            note(d, ("the hydration target: " + number(h.hydration_target, 3) +
                     (d->memory->recovering
                          ? " (hydration_resume: it fell below hydration_voluntary_min " +
                                number(d->animal->parameters.hydration_voluntary_min, 3) + " and has not yet recovered)"
                          : " (hydration_voluntary_min)"))
                        .c_str());
        }
        note(d, "each option is predicted for the end of the hour, in the conditions of the middle of the hour; "
                "the first that meets the targets is taken (behaviour_active = target_range)");
    }

    Search search = {};

    // outside its active periods the animal shelters: it chooses among its refuges only
    // (behaviour_shelter), its usual place first if that is a refuge
    Place chosen = {};
    if (!in_active_period(d, hour))
    {
        if (explaining(d))
            note(d, "the hour is not in an active period: it shelters");
        if (choose_shelter(d, &search, &h, false, true, &chosen))
            return chosen;
        return best_or_current(d, &search, &h); // without refuges: it stays where it is
    }
    if (explaining(d))
        note(d, "the hour is in an active period");

    // 1. the place of the parameters, where the animal returns when it can (or stays, if
    // it is there)
    BehaviourOption default_option = {};
    const bool usual_available = available(d, &h, &d->rules->default_place);
    d->step = "1 usual place";
    if (usual_available)
    {
        const bool meets = consider_place(d, &search, &h, &d->rules->default_place, &default_option);
        if (explaining(d))
        {
            note(d, ("1. its usual place, " + describe(d, &d->rules->default_place) + ": " +
                     verdict(d, &default_option) + (meets ? ": it goes (or stays) there" : ""))
                        .c_str());
        }
        if (meets)
            return d->rules->default_place;
    }
    else if (explaining(d))
    {
        note(d, ("1. its usual place, " + describe(d, &d->rules->default_place) +
                 ": not available (the pond is dry, or under ice)")
                    .c_str());
    }

    // 2-4. the places where it can be active, in their order: at the surface, staying, a
    // posture and the shade; in the water, staying and the depth
    bool dry = false; // short of water at the places tried
    const BehaviourOption *usual = usual_available ? &default_option : nullptr;
    for (u32 kind : d->animal->options.active_places)
    {
        const bool found = kind == ActivePlace_surface ? surface_options(d, &search, &h, usual, &chosen, &dry)
                                                       : water_options(d, &search, &h, usual, &chosen, &dry);
        if (found)
            return chosen;
    }

    // 5. it shelters (behaviour_shelter)
    if (explaining(d))
        note(d, "5. no place where it can be active meets the targets: it shelters");
    if (choose_shelter(d, &search, &h, dry, false, &chosen))
        return chosen;
    return best_or_current(d, &search, &h);
}

// the place taken by the options of a step
static bool take_place(Place *chosen, const Place *place)
{
    *chosen = *place;
    return true;
}

// the predicted temperature at a trial shade (at the surface, in the posture given) or depth (in
// the water), less the edge of the target range it should reach; the option of the last trial
// is kept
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
    const Place &current = h->current;
    // 2. staying at the surface (from elsewhere: the surface at the shade of the parameters)
    const bool at_surface = current.microhabitat.kind == MicrohabitatKind_surface;
    const Place base =
        at_surface ? current : surface_place(d->animal->parameters.shade_percent, &d->animal->default_posture);
    BehaviourOption base_option = {};
    d->step = "2 surface: stay";
    if (usual && same_place(&base, &d->rules->default_place))
    {
        base_option = *usual;
        if (explaining(d))
            note(d, ("2. at the surface, staying: " + describe(d, &base) + " is its usual place, predicted in step 1")
                        .c_str());
    }
    else
    {
        const bool meets = consider_place(d, search, h, &base, &base_option);
        if (explaining(d))
        {
            note(d, (std::string("2. at the surface, ") + (at_surface ? "staying where it is, " : "from elsewhere, ") +
                     describe(d, &base) + ": " + verdict(d, &base_option) + (meets ? ": it takes it" : ""))
                        .c_str());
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

    // 3. a posture: the orientation of the need (parallel to the sun when too hot, normal to
    // it when too cold; it matters unless the silhouette is Eq. 11 at the zenith angle),
    // with each body state that answers an unmet need (when: hot, cold, dry), in the order
    // of body_states; without such a state, the orientation alone. The shade (step 4) is
    // then sought in the first of these postures.
    Orientation orientation = base.posture.orientation;
    const bool orientable = orientation_matters(&d->animal->options);
    if (orientable)
    {
        if (hot)
            orientation = Orientation_parallel_to_sun;
        if (cold)
            orientation = Orientation_normal_to_sun;
    }
    const std::vector<BodyState> &states = d->animal->options.body_states;
    Posture *postures = push_array(&d->memory->scratch, Posture, states.size() + 1);
    u64 posture_count = 0;
    for (u64 i = 0; i < states.size(); ++i)
    {
        const BodyState &state = states[i];
        if ((hot && state.when_hot) || (cold && state.when_cold) || (short_of_water && state.when_dry))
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
        const Posture &candidate = postures[k];
        if (same_posture(&candidate, &base.posture))
            continue;
        tried = true;
        Place place = base;
        place.posture = candidate;
        BehaviourOption option = {};
        const bool meets = consider_place(d, search, h, &place, &option);
        if (explaining(d))
            note(d,
                 ("3. a posture, " + describe(d, &place) + ": " + verdict(d, &option) + (meets ? ": it takes it" : ""))
                     .c_str());
        if (meets)
            return take_place(chosen, &place);
    }
    if (!tried && explaining(d))
    {
        note(d, (std::string("3. no other posture to try") +
                 ((hot || cold) && !orientable ? " (the orientation does not matter with silhouette = zenith)" : ""))
                    .c_str());
    }

    // 4. the shade that brings the temperature to the edge of the target range: the shade s
    // at which T(t + dt; s) = T_high (too hot) or T_low (too cold), found by Brent's method
    // between the minimum and the maximum shade of the hour
    const Microclimate &climate = *d->places->climate;
    const f64 shade_min = climate.shade_min_percent[h->index], shade_max = climate.shade_max_percent[h->index];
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
            note(d, ("4. the shade, between the minimum " + number(shade_min, 1) + "% and the maximum " +
                     number(shade_max, 1) + "% of the hour, at which the predicted temperature is at the " +
                     (hot ? "upper" : "lower") + " edge, " + degrees(edge) + ": at the minimum " +
                     degrees(minimum_option.temperature_predicted_C) + ", at the maximum " +
                     degrees(maximum_option.temperature_predicted_C))
                        .c_str());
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
                note(d, ("  found by Brent's method (to 0.5%): " + describe(d, &e.last.place) + ": " +
                         verdict(d, &e.last) + (meets ? ": it takes it" : ""))
                            .c_str());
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
            note(d, ("4. short of water only: the maximum shade, " + describe(d, &place) + ": " + verdict(d, &option) +
                     (meets ? ": it takes it" : ""))
                        .c_str());
        }
        if (meets)
            return take_place(chosen, &place);
    }
    else if (explaining(d))
    {
        note(d, (shade_max > shade_min
                     ? "4. the shade is not tried (neither too hot, too cold nor short of water)"
                     : "4. the shade cannot change this hour (minimum and maximum shade " + number(shade_min, 1) + "%)")
                    .c_str());
    }
    return false;
}

static bool water_options(Decision *d, Search *search, const Hour *h, const BehaviourOption *usual, Place *chosen,
                          bool *dry)
{
    if (!climate_water_present(d->places->climate, h->index))
    { // the pond is dry
        if (explaining(d))
            note(d, "2. in the water: the pond is dry");
        return false;
    }
    const Place water = water_place(d, d->rules->water_depth_min);
    if (blocked_by_ice(d->animal, d->places->climate, h->index, &h->current, &water))
    { // ice covers the pond, and the animal is not in it
        if (explaining(d))
            note(d, "2. in the water: ice covers the pond");
        return false;
    }
    // 2. staying in the water, at its depth within the range (from elsewhere: the usual depth)
    const Place &current = h->current;
    const bool in_water = current.microhabitat.kind == MicrohabitatKind_water;
    const f64 depth =
        in_water ? minimum(maximum(current.water_depth_fraction, d->rules->water_depth_min), d->rules->water_depth_max)
                 : d->animal->parameters.water_depth_fraction;
    const Place base = water_place(d, depth);
    BehaviourOption base_option = {};
    d->step = "2 water: stay";
    if (usual && same_place(&base, &d->rules->default_place))
    {
        base_option = *usual;
        if (explaining(d))
            note(d, ("2. in the water, staying: " + describe(d, &base) + " is its usual place, predicted in step 1")
                        .c_str());
    }
    else
    {
        const bool meets = consider_place(d, search, h, &base, &base_option);
        if (explaining(d))
        {
            note(d, (std::string("2. in the water, ") +
                     (in_water ? "staying where it is, " : "from elsewhere, at its usual depth, ") +
                     describe(d, &base) + ": " + verdict(d, &base_option) + (meets ? ": it takes it" : ""))
                        .c_str());
        }
        if (meets)
            return take_place(chosen, &base);
    }
    const bool hot = d->animal->parameters.thermoregulation &&
                     base_option.temperature_predicted_C > d->rules->target_high_C + thermal_tolerance_C;
    const bool cold = d->animal->parameters.thermoregulation &&
                      base_option.temperature_predicted_C < d->rules->target_low_C - thermal_tolerance_C;
    *dry = *dry || (d->animal->parameters.hydroregulation && base_option.hydration_shortfall > 0.0);

    // 3. the depth that brings the temperature to the edge of the target range: the depth
    // fraction d at which T(t + dt; d) = T_high (too hot) or T_low (too cold), found by
    // Brent's method between the shallowest and the deepest depth the animal reaches
    d->step = "3 water: depth";
    if (d->rules->water_depth_max > d->rules->water_depth_min && (hot || cold))
    {
        const f64 edge = hot ? d->rules->target_high_C : d->rules->target_low_C;
        EdgeSearch e = {d, search, h, nullptr, edge, {}};
        const f64 at_shallowest = depth_excess(&e, d->rules->water_depth_min);
        const BehaviourOption shallowest = e.last;
        const f64 at_deepest = depth_excess(&e, d->rules->water_depth_max);
        const BehaviourOption deepest = e.last;
        if (explaining(d))
        {
            note(d, ("3. the depth, between " + number(d->rules->water_depth_min, 3) + " and " +
                     number(d->rules->water_depth_max, 3) +
                     " (water_depth_range), at which the predicted temperature is at the " + (hot ? "upper" : "lower") +
                     " edge, " + degrees(edge) + ": shallowest " + degrees(shallowest.temperature_predicted_C) +
                     ", deepest " + degrees(deepest.temperature_predicted_C))
                        .c_str());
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
                note(d, ("  found by Brent's method (to 0.005): " + describe(d, &e.last.place) + ": " +
                         verdict(d, &e.last) + (meets ? ": it takes it" : ""))
                            .c_str());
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
        note(d, d->rules->water_depth_max > d->rules->water_depth_min
                    ? "3. the depth is not tried (neither too hot nor too cold)"
                    : "3. a single depth (water_depth_range): no thermoregulation in water");
    }
    return false;
}

// the period of an hour: night without global solar radiation, twilight with light but the
// sun below the horizon (zenith angle >= 90 degrees), otherwise day
static bool in_active_period(Decision *d, u64 hour)
{
    const Microclimate &m = *d->places->climate;
    const std::vector<u32> &periods = d->animal->options.active_periods;
    if (m.solar_global_W_m2[hour] <= 0.0)
        return has(&periods, ActivePeriod_night);
    if (m.zenith_deg[hour] >= 90.0)
        return has(&periods, ActivePeriod_twilight); // light, sun below the horizon
    return has(&periods, ActivePeriod_day);
}

static f64 soil_temperature_C(Decision *d, const Microhabitat *retreat, u64 hour)
{
    const Microclimate &m = *d->places->climate;
    const SoilProfile &soil = retreat->shaded_ground ? m.shaded_soil : m.open_soil;
    return node_value(&soil.temperature_C, retreat->node, hour);
}

static bool in_threshold_active_period(Decision *d, u64 hour)
{
    // an animal that is active only at twilight may be at the surface at every hour (the
    // activity periods are checked for a diurnal animal, a nocturnal one, and one with none,
    // and this case is none of them)
    const std::vector<u32> &periods = d->animal->options.active_periods;
    if (has(&periods, ActivePeriod_twilight) && !has(&periods, ActivePeriod_day) && !has(&periods, ActivePeriod_night))
    {
        return true;
    }
    return in_active_period(d, hour);
}

static Place burrow_by_soil_temperature(Decision *d, u64 hour)
{
    // the shallowest retreat whose soil is between CT_min and CT_max - (CT_max - VT_max) / 2,
    // or the deepest one (one ground per depth: open before shaded)
    const f64 lowest = d->animal->parameters.temperature_critical_min_C;
    const f64 highest =
        d->animal->parameters.temperature_critical_max_C -
        0.5 * (d->animal->parameters.temperature_critical_max_C - d->animal->parameters.temperature_voluntary_max_C);
    Place place = {};
    place.posture = d->animal->default_posture;
    place.microhabitat = d->rules->retreats.back();
    if (explaining(d))
    {
        note(d, ("shelter (behaviour_shelter = thresholds, NicheMapR's SELDEP.f): the shallowest retreat whose soil is "
                 "between "
                 "CT_min " +
                 degrees(lowest) + " and CT_max - (CT_max - VT_max) / 2 = " + degrees(highest) + ", or the deepest")
                    .c_str());
    }
    bool found = false;
    for (const Microhabitat &retreat : d->rules->retreats)
    {
        const f64 soil = soil_temperature_C(d, &retreat, hour);
        const bool within = soil > lowest && soil < highest;
        if (explaining(d))
        {
            Place at = place;
            at.microhabitat = retreat;
            note(d, ("  " + describe(d, &at) + ": soil " + degrees(soil) +
                     (within ? ", within: it takes it" : ", outside"))
                        .c_str());
        }
        if (within)
        {
            place.microhabitat = retreat;
            found = true;
            break;
        }
    }
    if (explaining(d) && !found)
        note(d, ("  none is within: the deepest, " + describe(d, &place)).c_str());
    return place;
}

// T_ss at a trial shade (at the surface, in the posture given) above the target; below: the
// target above T_ss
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

// the steady-state body temperature at a place
static f64 steady_temperature(Decision *d, const Hour *h, const Place *place)
{
    return predict_steady(d, h, place).temperature_steady_C;
}

// an hour of the threshold rules: what its steps share
struct ThresholdHour
{
    Decision *d;
    const Hour *h;
    bool can_burrow;
    f64 minimum, maximum; // the shade of the hour (%)
    Posture usual;        // of the parameters
    bool orientable;
    Place open;    // in the open in the posture of the parameters
    Place start;   // in the open, in the posture the hour starts in
    bool carried;  // the start is in the cold posture of the last hour
    f64 at_start;  // T_ss at the start
    f64 in_open_C; // T_ss in the open in the posture of the parameters; NaN until predicted
};

// where it goes when the rules send it underground; without retreats, the surface place
// reached so far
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
        note(d, ("it would go underground, but has no retreats: it stays at " + describe(d, at_surface)).c_str());
    return *at_surface;
}

// the least shade, in steps of shade_step_percent from the minimum, at which T_ss is at most
// the target (below: at least), given that the minimum misses it and the maximum does not
static Place least_shade(ThresholdHour *t, const Posture *posture, bool below, f64 target, f64 at_minimum,
                         f64 at_maximum)
{
    Decision *d = t->d;
    const f64 shade_min = t->minimum, shade_max = t->maximum;
    d->step = "shade (steps)";
    SteadyExcess e = {d, t->h, posture, target, below};
    f64 shade = brent_root(steady_excess, &e, shade_min, at_minimum, shade_max, at_maximum, 0.1);
    const f64 step = d->animal->parameters.shade_step_percent;
    // rounded up to the steps: s = s_min + step ceil((s - s_min) / step)
    if (step > 0.0)
    {
        shade = minimum(shade_max, shade_min + step * ceil((shade - shade_min) / step - 1e-9));
        if (shade < shade_max && steady_excess(&e, shade) > 0.0)
            shade = minimum(shade_max, shade + step);
    }
    const Place place = surface_place(shade, posture);
    if (explaining(d))
    {
        note(d, ("  the least shade, in steps of shade_step_percent " + number(step, 1) +
                 "% from the minimum (NicheMapR's SHADEADJUST.f; the crossing found by Brent's method and rounded up "
                 "to a step): " +
                 describe(d, &place) + ": it takes it")
                    .c_str());
    }
    return place;
}

// T_ss in the open in the posture of the parameters (the start, unless the start is in the
// cold posture), predicted once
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
            note(d, ("  in the open in the posture of the parameters, " + describe(d, &t->open) + ": T_ss " +
                     degrees(t->in_open_C))
                        .c_str());
    }
    return t->in_open_C;
}

// too cold (below T_B_min): normal to the sun, and pressed against the ground if it is
// warmer than the body; an animal already in that posture keeps it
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
        note(d,
             (std::string("  too cold: ") +
              (t->orientable ? "it turns normal to the sun" : "the orientation does not matter (silhouette = zenith)") +
              (pressed ? "; the ground, " + degrees(c.temperature_substrate_C) +
                             ", is warmer than T_ss: pressed against it (body state pressed, contact x " +
                             number(d->animal->options.body_states[d->animal->options.pressed_state].contact, 2) + ")"
                       : "; the ground, " + degrees(c.temperature_substrate_C) +
                             ", is not warmer than T_ss: not pressed against it"))
                 .c_str());
    }
    return posture;
}

// the temperature in the open in the cold posture
static f64 facing_temperature(ThresholdHour *t, const Place *facing)
{
    Decision *d = t->d;
    d->step = "cold posture";
    const f64 temperature =
        same_posture(&facing->posture, &t->start.posture) ? t->at_start : steady_temperature(d, t->h, facing);
    if (explaining(d))
        note(d, ("  " + describe(d, facing) + ": T_ss " + degrees(temperature)).c_str());
    return temperature;
}

static Place choose_by_thresholds(Decision *d, const Hour *h)
{
    const Parameters &p = d->animal->parameters;
    if (explaining(d))
    {
        note(d,
             ("the threshold rules (behaviour_active = thresholds, NicheMapR's ECTOTHERM.f and THERMO.f): each option "
              "is "
              "judged by its steady-state body temperature T_ss in the conditions of the start of the hour; T_pref " +
              degrees(p.temperature_preferred_C) + ", VT_min " + degrees(p.temperature_voluntary_min_C) + ", VT_max " +
              degrees(p.temperature_voluntary_max_C) + ", T_B_min " + degrees(p.temperature_basking_min_C) +
              ", T_RB_min " + degrees(p.temperature_emergence_min_C))
                 .c_str());
    }
    // 1. an animal in a burrow colder than T_RB_min stays underground
    if (h->current.microhabitat.kind == MicrohabitatKind_retreat)
    {
        const f64 soil = soil_temperature_C(d, &h->current.microhabitat, h->index);
        const bool stays = soil < p.temperature_emergence_min_C;
        if (explaining(d))
        {
            note(d, ("1. emergence: in " + describe(d, &h->current) + ", whose soil is " + degrees(soil) +
                     (stays ? ", below T_RB_min: it stays underground" : ", at least T_RB_min: it may come out"))
                        .c_str());
        }
        if (stays)
            return shelter(d, h);
    }
    else if (explaining(d))
    {
        note(d, "1. emergence: not in a retreat");
    }
    // 2. outside its active periods it goes underground (without retreats it stays at the
    // surface and thermoregulates there)
    const bool can_burrow = can_shelter(d);
    const bool active_period = in_threshold_active_period(d, h->index);
    if (explaining(d))
    {
        const bool twilight_only = active_period && !in_active_period(d, h->index);
        note(d, (std::string("2. activity period: ") +
                 (twilight_only   ? "active only at twilight, so at every hour (NicheMapR's checks)"
                  : active_period ? "an active period"
                                  : "not an active period") +
                 (!active_period ? (can_burrow ? ": it goes underground" : ": without retreats it stays at the surface")
                                 : ""))
                    .c_str());
    }
    if (can_burrow && !active_period)
        return shelter(d, h);
    // 2b. a satiated animal (DEB stomach) goes to the burrow of rule 1 unless its body
    // temperature has reached T_pref and T_RB_min; then it thermoregulates as usual, without
    // foraging (NicheMapR's satiation)
    if (can_burrow && d->memory->satiated &&
        (h->temperature_core_C < p.temperature_preferred_C || h->temperature_core_C < p.temperature_emergence_min_C))
    {
        if (explaining(d))
            note(d, "2b. satiated, and its body below T_pref or T_RB_min: it goes underground");
        return shelter(d, h);
    }
    if (explaining(d) && d->memory->satiated)
        note(d, "2b. satiated, but its body has reached T_pref and T_RB_min: it thermoregulates without foraging");

    // 3. at the surface, in the open
    const Microclimate &climate = *d->places->climate;
    const f64 shade_min = climate.shade_min_percent[h->index], shade_max = climate.shade_max_percent[h->index];
    const Posture usual = d->animal->default_posture;
    const bool orientable = orientation_matters(&d->animal->options);
    const Place open = surface_place(shade_min, &usual);
    const f64 basking = p.temperature_basking_min_C;
    // the posture is not reset at the start of an hour: an animal that turned normal to the
    // sun because it was cold keeps that posture (and its contact) until its body reaches
    // VT_min. The hour starts in the open in that posture, or in the posture of the
    // parameters.
    const bool carried = h->current.microhabitat.kind == MicrohabitatKind_surface &&
                         h->current.posture.orientation == Orientation_normal_to_sun &&
                         !same_posture(&h->current.posture, &usual) &&
                         h->temperature_core_C < p.temperature_voluntary_min_C;
    const Place start = carried ? surface_place(shade_min, &h->current.posture) : open;
    d->step = "start";
    const f64 at_start = steady_temperature(d, h, &start);
    if (explaining(d))
    {
        note(d, ("3. the start: " + describe(d, &start) +
                 (carried ? " (it keeps the cold posture of the last hour, its body being still below VT_min)" : "") +
                 ": T_ss " + degrees(at_start))
                    .c_str());
    }
    ThresholdHour hour = {d,          h,    can_burrow, shade_min, shade_max, usual,
                          orientable, open, start,      carried,   at_start,  NAN};

    if (climate.zenith_deg[h->index] >= 90.0)
    {
        // sun below the horizon: it stays between T_B_min and VT_max;
        // too hot, it goes underground; too cold, it turns normal to the sun, then takes the
        // least shade (less cold sky) that brings it to T_B_min, else goes underground
        if (explaining(d))
            note(d, "4. the sun is at or below the horizon: it stays between T_B_min and VT_max");
        if (at_start >= p.temperature_voluntary_max_C)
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
                note(d, ("  below T_B_min; shade reduces the radiation to the cold night sky: at the maximum shade " +
                         number(shade_max, 1) + "%, T_ss " + degrees(basking - at_maximum))
                            .c_str());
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

    // sun above the horizon: it stays between T_B_min (basking below
    // VT_min) and T_pref
    if (explaining(d))
        note(d, "4. the sun is above the horizon: it stays between T_B_min and T_pref (basking below VT_min)");
    if (at_start >= basking && at_start <= p.temperature_preferred_C)
    {
        if (explaining(d))
        {
            note(d, (std::string("  T_ss is between T_B_min and T_pref: it stays at the start, ") +
                     (at_start < p.temperature_voluntary_min_C ? "basking (below VT_min)" : "foraging"))
                        .c_str());
        }
        return start;
    }
    if (at_start > p.temperature_preferred_C)
    {
        // too hot, from the posture of the parameters: parallel to the sun first (only above
        // VT_max and not from the cold posture), then shade
        if (explaining(d))
            note(d, "  T_ss is above T_pref: too hot");
        const f64 hot = in_open(&hour);
        if (carried && hot <= p.temperature_preferred_C)
        { // back to the usual posture, one step of shade
            const Place place =
                surface_place(minimum(shade_max, shade_min + maximum(p.shade_step_percent, 0.0)), &usual);
            if (explaining(d))
            {
                note(d, ("  in the posture of the parameters it is at most T_pref: as NicheMapR, back to that posture "
                         "with one step "
                         "of shade, " +
                         describe(d, &place))
                            .c_str());
            }
            return place;
        }
        if (!carried && hot > p.temperature_voluntary_max_C && orientable)
        {
            Place parallel = open;
            parallel.posture.orientation = Orientation_parallel_to_sun;
            d->step = "parallel to the sun";
            const f64 t = steady_temperature(d, h, &parallel);
            if (explaining(d))
            {
                note(d, ("  above VT_max: it turns parallel to the sun, " + describe(d, &parallel) + ": T_ss " +
                         degrees(t) +
                         (t <= p.temperature_preferred_C ? ", at most T_pref: it takes it" : ", still above T_pref"))
                            .c_str());
            }
            if (t <= p.temperature_preferred_C)
                return parallel;
        }
        if (shade_max > shade_min)
        {
            const Place most_shade = surface_place(shade_max, &usual);
            d->step = "maximum shade";
            const f64 at_maximum = steady_temperature(d, h, &most_shade);
            if (explaining(d))
                note(d,
                     ("  at the maximum shade, " + describe(d, &most_shade) + ": T_ss " + degrees(at_maximum)).c_str());
            // the least shade at which T_ss is at most T_pref
            if (at_maximum <= p.temperature_preferred_C)
            {
                return least_shade(&hour, &usual, false, p.temperature_preferred_C, hot - p.temperature_preferred_C,
                                   at_maximum - p.temperature_preferred_C);
            }
            // at maximum shade it tolerates up to VT_max
            if (at_maximum <= p.temperature_voluntary_max_C)
            {
                if (explaining(d))
                    note(d, "  above T_pref but at most VT_max: it tolerates it at the maximum shade (NicheMapR raises "
                            "TPREF up to TMAXPR)");
                return most_shade;
            }
            if (explaining(d))
                note(d, "  above VT_max even at the maximum shade");
        }
        else if (hot <= p.temperature_voluntary_max_C)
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
        note(d, same_posture(&facing.posture, &start.posture)
                    ? "  it is already in that posture, and still below T_B_min"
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
    // room for the most a decision holds: a posture for each body state and a place for each
    // refuge and the usual place, each array aligned
    reserve_arena(&memory->scratch, sizeof(Posture) * (animal->options.body_states.size() + 1) +
                                        sizeof(Place) * (rules->refuges.size() + 1) + 2 * arena_alignment);
    TemporaryMemory temporary = begin_temporary_memory(&memory->scratch);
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
