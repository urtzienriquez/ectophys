#include "behaviour.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <stdexcept>

#include "../core/profiler.h"
#include "../numerics/root_finding.h"

namespace ectophys
{

namespace
{

// a predicted temperature this close to the target range counts as in it (the shade is
// solved to this precision)
const double thermal_tolerance_C = 0.05;
const double shade_tolerance_percent = 0.5;
const double depth_tolerance_fraction = 0.005; // the depth in water, as a fraction of the pond depth
// options whose shortfalls differ by less than these are equally good
const double thermal_tie_C = 0.05;
const double hydric_tie = 1e-4;
// soil water potentials that differ by less than this are equally wet (J/kg)
const double wettest_tie_J_kg = 0.01;

bool same_posture(const Posture *a, const Posture *b)
{
    return a->orientation == b->orientation && a->body_state == b->body_state;
}

// numbers in the words of an explanation
std::string number(double x, int decimals)
{
    char text[48];
    std::snprintf(text, sizeof text, "%.*f", decimals, x);
    return text;
}
std::string degrees(double x)
{
    return number(x, 2) + " C";
}
std::string join(const std::vector<std::string> *words)
{
    if (words->empty())
        return "none";
    std::string text = (*words)[0];
    for (size_t i = 1; i < words->size(); ++i)
        text += ", " + (*words)[i];
    return text;
}

} // namespace

std::string describe_place(const Place *place, const Microclimate *climate, const ModelOptions *options)
{
    std::string text;
    const Microhabitat &m = place->microhabitat;
    if (m.kind == MicrohabitatKind::surface)
    {
        text = "the surface at " + number(place->shade_percent, 1) + "% shade";
    }
    else if (m.kind == MicrohabitatKind::water)
    {
        text = "the water at depth fraction " + number(place->water_depth_fraction, 3);
    }
    else
    {
        char depth[32];
        std::snprintf(depth, sizeof depth, "%g", climate->depths_cm[m.node]);
        text =
            std::string("a retreat ") + depth + " cm deep under " + (m.shaded_ground ? "shaded" : "open") + " ground";
    }
    if (place->posture.orientation == Orientation::normal_to_sun)
        text += ", normal to the sun";
    if (place->posture.orientation == Orientation::parallel_to_sun)
        text += ", parallel to the sun";
    if (place->posture.body_state != 0)
        text += ", " + options->body_states.at(place->posture.body_state).name;
    return text;
}

bool same_soil(const Place *a, const Place *b)
{
    return a->microhabitat.kind == b->microhabitat.kind && a->microhabitat.node == b->microhabitat.node &&
           a->microhabitat.shaded_ground == b->microhabitat.shaded_ground;
}

bool same_place(const Place *a, const Place *b)
{
    return same_soil(a, b) && same_posture(&a->posture, &b->posture) &&
           (a->microhabitat.kind == MicrohabitatKind::retreat || position(a) == position(b));
}

namespace
{

// the time, state and current place of a decision
struct Hour
{
    size_t index;
    double time_s, duration_s;
    double temperature_core_C, body_mass_kg, hydration;
    double hydration_target;
    Place current;
    double time_since_contact_s;
    // when the conditions of an option are taken: the middle of the hour (the target_range
    // rules predict the coming hour) or its start (the threshold rules use the steady state
    // of the hour)
    double conditions_time_s;
    BodyNodes nodes; // the shell and limbs (NaN: none, or at the core temperature)
};

// Everything a decision works with: the rules and the memory of the behaviour, the animal
// and what it brings to an evaluation, the places, and the step of the rules whose options
// are being predicted (for the explanation).
struct Decision
{
    const BehaviourRules &rules;
    BehaviourMemory &memory;
    const Animal &animal;
    const BodyInputs &inputs;
    const PlaceConditions &places;
    PlaceRows &rows; // the rows of places kept by the run
    const char *step = "";
};

// the options predicted in a decision: the best so far and that of the current place
struct Search
{
    BehaviourOption best, current;
    bool have_best = false, have_current = false;
};

// the record of a decision, only when explaining
bool explaining(Decision *d)
{
    return d->memory.explanation != nullptr;
}
void note(Decision *d, const char *text_text)
{
    const std::string text = text_text;
    d->memory.explanation->steps.push_back(text);
}
std::string describe(Decision *d, const Place *place)
{
    return describe_place(place, &d->places.climate, &d->animal.options);
}

// the steps of a decision, each a function of the decision (defined below, in the order of
// the rules)
Place surface_place(double shade_percent, const Posture *posture);
Place refuge_place(Decision *d, const Microhabitat *refuge, bool dry);
Place water_place(Decision *d, double depth_fraction);        // in water at a depth, the posture of the parameters
bool available(Decision *d, const Place *place, size_t hour); // false for the water of a dry pond
BehaviourOption predict(Decision *d, const Hour *hour, const Place *place);
BehaviourOption predict_steady(Decision *d, const Hour *hour, const Place *place); // the full steady state
bool acceptable(const BehaviourOption *option);
std::string verdict(Decision *d,
                    const BehaviourOption *option); // the prediction of an option and how it meets the targets
std::string period_of(Decision *d, size_t hour);    // the period of an hour and why
bool better(Decision *d, const BehaviourOption *a, const BehaviourOption *b); // a strictly better than b
// predicts a place, keeps it in the search, and says whether it meets the targets
bool consider_place(Decision *d, Search *search, const Hour *hour, const Place *place,
                    BehaviourOption *result = nullptr);
// the best option of the search, or the current place if that is as good
Place best_or_current(Decision *d, const Search *search, const Hour *hour);
bool can_shelter(Decision *d); // whether the animal has a refuge for behaviour_shelter
// The refuge for the hour by behaviour_shelter (`dry`: the water-conserving posture in
// the retreats; `usual_first`: the usual place first if that is a refuge). False when
// there is no refuge, or none meets the targets (first_in_range).
bool choose_shelter(Decision *d, Search *search, const Hour *hour, bool dry, bool usual_first, Place *chosen);
Place shelter(Decision *d, const Hour *hour); // the refuge for the hour, or the best one
Place choose(Decision *d, size_t hour, double time_s, double next_time_s, double temperature_core_C,
             double body_mass_kg, const Place *current, double time_since_contact_s, const BodyNodes *nodes);
// the options at the surface (staying, a posture, the shade) and in the water (staying,
// the depth) of the target-range rules: true, with the place, when one meets the targets;
// `usual` is the option of the usual place (if it was predicted), `dry` is set when the
// animal is short of water there
bool surface_options(Decision *d, Search *search, const Hour *hour, const BehaviourOption *usual, Place *chosen,
                     bool *dry);
bool water_options(Decision *d, Search *search, const Hour *hour, const BehaviourOption *usual, Place *chosen,
                   bool *dry);
bool in_active_period(Decision *d, size_t hour);
double soil_temperature_C(Decision *d, const Microhabitat *retreat, size_t hour);
bool in_threshold_active_period(Decision *d, size_t hour); // with the crepuscular rule
Place burrow_by_soil_temperature(Decision *d, size_t hour);
Place choose_by_thresholds(Decision *d, const Hour *hour);

} // namespace

BehaviourRules make_behaviour_rules(const Parameters *p, const Animal *animal, const PlaceConditions *places)
{
    BehaviourRules rules = {};
    const Microclimate &climate = places->climate;
    rules.default_place.microhabitat = parse_microhabitat(p->microhabitat.c_str(), &climate);
    rules.default_place.shade_percent = p->shade_percent;
    rules.default_place.water_depth_fraction = p->water_depth_fraction;
    rules.default_place.posture = animal->default_posture;

    // in water, the depths the animal reaches, d_min to d_max (fractions of the pond depth)
    const std::vector<double> &range = p->water_depth_range;
    if (range.size() != 2 || !(0.0 <= range[0] && range[0] <= range[1] && range[1] <= 1.0))
    {
        throw std::invalid_argument("water_depth_range must be two depth fractions, 0 <= shallowest <= deepest <= 1");
    }
    rules.water_depth_min = range[0];
    rules.water_depth_max = range[1];
    if (p->water_depth_fraction < rules.water_depth_min || p->water_depth_fraction > rules.water_depth_max)
    {
        throw std::invalid_argument("water_depth_fraction must be within water_depth_range");
    }
    const ModelOptions &o = animal->options;
    rules.active_at_surface = has(&o.active_places, ActivePlace::surface);
    rules.active_in_water = has(&o.active_places, ActivePlace::water);
    if (rules.active_in_water && !climate.has_water())
    {
        throw std::invalid_argument("active_places: water needs the water temperature in the microclimate");
    }
    if (!rules.active_at_surface && rules.default_place.microhabitat.kind == MicrohabitatKind::surface &&
        (p->thermoregulation || p->hydroregulation))
    {
        throw std::invalid_argument(
            "an animal that is not active at the surface (active_places) needs another usual place (microhabitat)");
    }
    if (rules.active_in_water && o.behaviour_active == BehaviourActive::thresholds)
    {
        throw std::invalid_argument(
            "the threshold rules (behaviour_active = thresholds) are for the surface: active_places must be surface");
    }

    const std::vector<Refuge> &refuges = animal->options.refuges;
    // the retreats: at the depths of retreat_depths_cm, or, when it is empty, at every soil
    // node of the microclimate below the surface (whatever NicheMapR's DEP)
    std::vector<double> depths;
    if (has(&refuges, Refuge::soil))
    {
        depths = p->retreat_depths_cm.empty() ? soil_depths_below_surface(&climate) : p->retreat_depths_cm;
    }
    std::sort(depths.begin(), depths.end());
    for (double depth : depths)
    {
        if (depth <= 0.0)
            throw std::invalid_argument("retreat_depths_cm: retreats must be below the surface");
        const size_t node = soil_node_at(&climate, depth, "retreat_depths_cm");
        for (RetreatGround ground : animal->options.retreat_ground)
        {
            Microhabitat retreat = {};
            retreat.kind = MicrohabitatKind::retreat;
            retreat.shaded_ground = ground == RetreatGround::shaded;
            retreat.node = node;
            rules.retreats.push_back(retreat);
        }
    }

    // all refuges, in the order of the parameter refuges
    for (Refuge refuge : refuges)
    {
        if (refuge == Refuge::soil)
        {
            rules.refuges.insert(rules.refuges.end(), rules.retreats.begin(), rules.retreats.end());
        }
        else
        {
            if (!climate.has_water())
            {
                throw std::invalid_argument("refuges: water needs the water temperature in the microclimate");
            }
            Microhabitat water = {};
            water.kind = MicrohabitatKind::water;
            rules.refuges.push_back(water);
        }
    }

    const double precision = p->temperature_precision;
    if (!(precision >= 0.0 && precision <= 1.0))
    {
        throw std::invalid_argument("temperature_precision must be between 0 and 1");
    }
    const double t_pref = p->temperature_preferred_C;
    if (!(p->temperature_voluntary_min_C <= t_pref && t_pref <= p->temperature_voluntary_max_C))
    {
        throw std::invalid_argument("temperature_preferred_C must be between the voluntary minimum and maximum");
    }
    if (!(p->hydration_voluntary_min <= p->hydration_resume))
    {
        throw std::invalid_argument("hydration_resume must be at least hydration_voluntary_min");
    }
    // the target range of the body temperature, with p = temperature_precision:
    //   T_low  = T_pref - (1 - p) (T_pref - VT_min)
    //   T_high = T_pref + (1 - p) (VT_max - T_pref)
    rules.target_low_C = t_pref - (1.0 - precision) * (t_pref - p->temperature_voluntary_min_C);
    rules.target_high_C = t_pref + (1.0 - precision) * (p->temperature_voluntary_max_C - t_pref);
    return rules;
}

namespace
{

Place surface_place(double shade_percent, const Posture *posture)
{
    Place place = {};
    place.microhabitat.kind = MicrohabitatKind::surface;
    place.microhabitat.node = 0;
    place.shade_percent = shade_percent;
    place.posture = *posture;
    return place;
}

Place refuge_place(Decision *d, const Microhabitat *refuge, bool dry)
{
    Place place = {};
    place.microhabitat = *refuge;
    place.posture = d->animal.default_posture;
    // in a retreat, short of water: its first body state for dry (when=dry), if it has one
    if (refuge->kind == MicrohabitatKind::retreat && dry)
    {
        const std::vector<BodyState> &states = d->animal.options.body_states;
        for (size_t i = 0; i < states.size(); ++i)
        {
            if (states[i].when_dry)
            {
                place.posture.body_state = i;
                break;
            }
        }
    }
    if (refuge->kind == MicrohabitatKind::water)
        place.water_depth_fraction = d->animal.parameters.water_depth_fraction;
    return place;
}

Place water_place(Decision *d, double depth_fraction)
{
    Place place = {};
    place.microhabitat.kind = MicrohabitatKind::water;
    place.water_depth_fraction = depth_fraction;
    place.posture = d->animal.default_posture;
    return place;
}

bool available(Decision *d, const Place *place, size_t hour)
{
    return place->microhabitat.kind != MicrohabitatKind::water || d->places.climate.water_present(hour);
}

BehaviourOption predict(Decision *d, const Hour *h, const Place *place)
{
    TimeBlock("behaviour prediction");
    ++d->memory.predictions;
    const double dt = h->duration_s;
    const Conditions c =
        conditions_at(&d->places, &d->rows, &place->microhabitat, position(place), h->conditions_time_s);
    const double elapsed = h->conditions_time_s - h->time_s;
    const double contact = same_soil(place, &h->current) ? h->time_since_contact_s + elapsed : elapsed;
    // body temperature at the end of the hour: the core balance (Eq. 7) linearised at the
    // current temperature T, dT/dt = (T_ss - T) / tau, with the time constant tau of the
    // model (core/animal.cpp; with a shell or limbs, at their present temperatures and with
    // the time constant of the whole body), has the steady state
    //   T_ss = T + tau dT/dt
    // and over the hour dt the solution and its mean
    //   T(t + dt) = T_ss + (T - T_ss) exp(-dt / tau)
    //   T_mean    = T_ss + (T - T_ss) (tau / dt) (1 - exp(-dt / tau))
    const Fluxes now = fluxes(&d->animal, &d->inputs, &c, contact, h->temperature_core_C, h->body_mass_kg,
                              &place->posture, true, nullptr, &h->nodes);
    const double tau = now.time_constant_s;
    double end_temperature = h->temperature_core_C, mean_temperature = h->temperature_core_C;
    double steady_temperature = h->temperature_core_C;
    // (with a shell or limbs the rate is that of the mean temperature of the body, the heat it
    // gains from the environment over its whole heat capacity: the core alone would show
    // only the heat that has reached it through the shell)
    if (tau > 0.0 && std::isfinite(tau))
    {
        const double target = h->temperature_core_C + tau * now.temperature_body_rate_K_s;
        steady_temperature = target;
        const double decay = std::exp(-dt / tau);
        end_temperature = target + (h->temperature_core_C - target) * decay;
        mean_temperature = target + (h->temperature_core_C - target) * (tau / dt) * (1.0 - decay);
    }
    // hydration at the end of the hour, from the net water gain m_st at the mean
    // temperature: theta(t + dt) = (m + m_st dt) / W
    const SkinGuess guess = guess_from(&now.skin);
    const Fluxes mean = fluxes(&d->animal, &d->inputs, &c, contact, mean_temperature, h->body_mass_kg, &place->posture,
                               false, &guess, &h->nodes);
    BehaviourOption option = {};
    option.place = *place;
    option.temperature_predicted_C = end_temperature;
    option.temperature_steady_C = steady_temperature;
    option.hydration_predicted = (h->body_mass_kg + mean.storage_kg_s * dt) / d->animal.standard_mass_kg;
    // shortfalls, zero when the regulation is off:
    //   d_T     = max(T_low - T(t + dt), 0, T(t + dt) - T_high)
    //   d_theta = max(theta_target - theta(t + dt), 0)
    option.temperature_shortfall_C =
        d->animal.parameters.thermoregulation
            ? std::max({d->rules.target_low_C - end_temperature, 0.0, end_temperature - d->rules.target_high_C})
            : 0.0;
    option.hydration_shortfall =
        d->animal.parameters.hydroregulation ? std::max(h->hydration_target - option.hydration_predicted, 0.0) : 0.0;
    if (explaining(d))
        d->memory.explanation->options.push_back({option, d->step});
    return option;
}

BehaviourOption predict_steady(Decision *d, const Hour *h, const Place *place)
{
    TimeBlock("behaviour prediction");
    ++d->memory.predictions;
    const Conditions c =
        conditions_at(&d->places, &d->rows, &place->microhabitat, position(place), h->conditions_time_s);
    const double contact = same_soil(place, &h->current) ? h->time_since_contact_s : 0.0;
    const Fluxes steady =
        steady_state(&d->animal, &d->inputs, &c, h->hydration, contact, &place->posture, h->temperature_core_C);
    BehaviourOption option = {};
    option.place = *place;
    option.temperature_predicted_C = steady.temperature_core_C;
    option.temperature_steady_C = steady.temperature_core_C;
    option.hydration_predicted = h->hydration;
    option.temperature_shortfall_C = 0.0;
    option.hydration_shortfall = 0.0;
    if (explaining(d))
        d->memory.explanation->options.push_back({option, d->step});
    return option;
}

bool acceptable(const BehaviourOption *o)
{
    return o->temperature_shortfall_C <= thermal_tolerance_C && o->hydration_shortfall <= 0.0;
}

std::string verdict(Decision *d, const BehaviourOption *o)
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
        misses.push_back((o->temperature_predicted_C > d->rules.target_high_C ? "too hot by " : "too cold by ") +
                         number(o->temperature_shortfall_C, 2) + " C");
    }
    if (o->hydration_shortfall > 0.0)
        misses.push_back("short of water by " + number(o->hydration_shortfall, 4));
    text += ": " + misses[0];
    if (misses.size() > 1)
        text += " and " + misses[1];
    return text;
}

std::string period_of(Decision *d, size_t hour)
{
    const Microclimate &m = d->places.climate;
    const char *period = m.solar_global_W_m2[hour] <= 0.0 ? "night" : m.zenith_deg[hour] >= 90.0 ? "twilight" : "day";
    return std::string(period) + " (global radiation " + number(m.solar_global_W_m2[hour], 0) + " W/m2, zenith angle " +
           number(m.zenith_deg[hour], 1) + " deg)";
}

bool better(Decision *d, const BehaviourOption *a, const BehaviourOption *b)
{
    const bool hydration_first = d->animal.options.regulation_priority == RegulationPriority::hydration;
    const double tie1 = hydration_first ? hydric_tie : thermal_tie_C;
    const double tie2 = hydration_first ? thermal_tie_C : hydric_tie;
    const double a1 = hydration_first ? a->hydration_shortfall : a->temperature_shortfall_C;
    const double b1 = hydration_first ? b->hydration_shortfall : b->temperature_shortfall_C;
    if (std::fabs(a1 - b1) > tie1)
        return a1 < b1;
    const double a2 = hydration_first ? a->temperature_shortfall_C : a->hydration_shortfall;
    const double b2 = hydration_first ? b->temperature_shortfall_C : b->hydration_shortfall;
    return a2 < b2 - tie2;
}

bool consider_place(Decision *d, Search *search, const Hour *h, const Place *place, BehaviourOption *result)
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

Place best_or_current(Decision *d, const Search *search, const Hour *h)
{
    // no option meets the targets: the best one, or staying where it is if that is as good
    if (!search->have_best)
    {
        if (explaining(d))
            note(d, "no option was predicted: it stays where it is");
        return h->current;
    }
    const char *first =
        d->animal.options.regulation_priority == RegulationPriority::hydration ? "hydration" : "temperature";
    if (search->have_current && !better(d, &search->best, &search->current))
    {
        if (explaining(d))
        {
            note(d, (std::string("no option meets the targets; staying where it is is as good as the best (") + first +
                        " first, regulation_priority; ties within 0.05 C and 1e-4 of hydration): it stays, " +
                        verdict(d, &search->current)).c_str());
        }
        return h->current;
    }
    if (explaining(d))
    {
        note(d, (std::string("no option meets the targets: the best, with the smallest shortfall in ") + first +
                    " (regulation_priority), then in the other need: " + describe(d, &search->best.place) + ", " +
                    verdict(d, &search->best)).c_str());
    }
    return search->best.place;
}

bool can_shelter(Decision *d)
{
    return d->animal.options.behaviour_shelter == BehaviourShelter::thresholds ? !d->rules.retreats.empty()
                                                                              : !d->rules.refuges.empty();
}

bool choose_shelter(Decision *d, Search *search, const Hour *h, bool dry, bool usual_first, Place *chosen)
{
    if (explaining(d) && d->rules.refuges.empty())
        note(d, "it has no refuges (refuges is empty)");
    switch (d->animal.options.behaviour_shelter)
    {
    case BehaviourShelter::first_in_range:
    {
        // the first refuge whose predicted temperature and hydration are in their targets
        d->step = "refuge (first_in_range)";
        if (explaining(d) && !d->rules.refuges.empty())
        {
            note(d,
                 ("shelter (behaviour_shelter = first_in_range): the first refuge, in the order of refuges, that meets "
                  "the targets" +
                  std::string(usual_first && d->rules.default_place.microhabitat.kind != MicrohabitatKind::surface
                                  ? ", its usual place first"
                                  : "") +
                  std::string(dry ? "; in its first body state for dry in the retreats, being short of water" : ""))
                     .c_str());
        }
        auto try_refuge = [&](const Place *place)
        {
            if (!available(d, place, h->index))
            {
                if (explaining(d))
                    note(d, ("  " + describe(d, place) + ": not available (the pond is dry)").c_str());
                return false;
            }
            BehaviourOption option = {};
            const bool meets = consider_place(d, search, h, place, &option);
            if (explaining(d))
                note(d,
                     ("  " + describe(d, place) + ": " + verdict(d, &option) + (meets ? ": it takes it" : "")).c_str());
            return meets;
        };
        if (usual_first && d->rules.default_place.microhabitat.kind != MicrohabitatKind::surface &&
            try_refuge(&d->rules.default_place))
        {
            *chosen = d->rules.default_place;
            return true;
        }
        for (const Microhabitat &refuge : d->rules.refuges)
        {
            const Place place = refuge_place(d, &refuge, dry);
            if (try_refuge(&place))
            {
                *chosen = place;
                return true;
            }
        }
        if (explaining(d) && !d->rules.refuges.empty())
            note(d, "no refuge meets the targets");
        return false;
    }
    case BehaviourShelter::wettest:
    {
        // the refuge with the wettest soil, the highest soil water potential Psi_soil (the
        // water: 0; no soil water given: the driest), among those whose predicted temperature
        // is between CT_min and CT_max; outside them, the one closest to them first: refuges
        // are ranked by
        //   d_CT = max(CT_min - T(t + dt), 0, T(t + dt) - CT_max), then by -Psi_soil
        // (ties: staying where it is, then the order of the refuges). Psi_soil, not the
        // water gained in the hour: a hydrated animal loses water to any soil, fastest to the
        // wettest, which conducts best, but over days it comes to equilibrium with its soil.
        std::vector<Place> places;
        if (usual_first && d->rules.default_place.microhabitat.kind != MicrohabitatKind::surface &&
            available(d, &d->rules.default_place, h->index))
        {
            places.push_back(d->rules.default_place);
        }
        for (const Microhabitat &refuge : d->rules.refuges)
        {
            const Place place = refuge_place(d, &refuge, dry);
            if (available(d, &place, h->index))
                places.push_back(place);
        }
        if (places.empty())
            return false;
        const double lowest = d->animal.parameters.temperature_critical_min_C,
                     highest = d->animal.parameters.temperature_critical_max_C;
        d->step = "refuge (wettest)";
        if (explaining(d))
        {
            note(d,
                 ("shelter (behaviour_shelter = wettest): the refuge with the wettest soil among those whose predicted "
                  "temperature is between CT_min " +
                  degrees(lowest) + " and CT_max " + degrees(highest) +
                  " (outside them, the closest to them); ties within 0.05 C and 0.01 J/kg keep it where it is")
                     .c_str());
        }
        struct Ranked
        {
            Place place = {};
            double outside_C, potential_J_kg;
        };
        auto rank = [&](const Place *place)
        {
            BehaviourOption option = {};
            consider_place(d, search, h, place, &option);
            const double t = option.temperature_predicted_C;
            double potential =
                conditions_at(&d->places, &d->rows, &place->microhabitat, position(place), h->conditions_time_s)
                    .soil_water_potential_J_kg;
            if (std::isnan(potential))
                potential = -std::numeric_limits<double>::infinity();
            const double outside = std::max({lowest - t, 0.0, t - highest});
            if (explaining(d))
            {
                note(d, ("  " + describe(d, place) + ": predicted " + degrees(t) +
                         (outside > 0.0 ? ", outside the critical limits by " + number(outside, 2) + " C"
                                        : ", within the critical limits") +
                         ", soil water potential " +
                         (std::isfinite(potential) ? number(potential, 1) + " J/kg" : std::string("not given")))
                            .c_str());
            }
            return Ranked{*place, outside, potential};
        };
        auto wetter = [&](const Ranked* a, const Ranked* b) {  // a strictly better than b
        if (std::fabs(a->outside_C - b->outside_C) > thermal_tie_C) return a->outside_C < b->outside_C;
        return a->potential_J_kg > b->potential_J_kg + wettest_tie_J_kg;
      };
        Ranked best = rank(&places[0]), current = best;
        bool have_current = same_place(&places[0], &h->current);
        for (size_t i = 1; i < places.size(); ++i)
        {
            const Ranked ranked = rank(&places[i]);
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
                        : "the wettest: " + describe(d, chosen)).c_str());
        }
        return true;
    }
    case BehaviourShelter::thresholds:
        if (d->rules.retreats.empty())
        {
            if (explaining(d))
                note(d, "shelter (behaviour_shelter = thresholds): it has no retreats");
            return false;
        }
        *chosen = burrow_by_soil_temperature(d, h->index);
        return true;
    }
    return false;
}

Place shelter(Decision *d, const Hour *h)
{
    Search search = {};
    Place chosen = {};
    if (choose_shelter(d, &search, h, false, false, &chosen))
        return chosen;
    return best_or_current(d, &search, h);
}

Place choose(Decision *d, size_t hour, double time_s, double next_time_s, double temperature_core_C,
             double body_mass_kg, const Place *current, double time_since_contact_s, const BodyNodes *nodes)
{
    Hour h = {};
    h.nodes = *nodes;
    h.index = hour;
    h.time_s = time_s;
    h.duration_s = next_time_s - time_s;
    h.temperature_core_C = temperature_core_C;
    h.body_mass_kg = body_mass_kg;
    h.hydration = body_mass_kg / d->animal.standard_mass_kg;
    // the hydration target, with hysteresis: theta_min (hydration_voluntary_min), or
    // theta_resume (hydration_resume) from when theta falls below theta_min until it is back
    // at theta_resume
    if (h.hydration < d->animal.parameters.hydration_voluntary_min)
        d->memory.recovering = true;
    if (h.hydration >= d->animal.parameters.hydration_resume)
        d->memory.recovering = false;
    h.hydration_target =
        d->memory.recovering ? d->animal.parameters.hydration_resume : d->animal.parameters.hydration_voluntary_min;
    h.current = *current;
    h.time_since_contact_s = time_since_contact_s;
    h.conditions_time_s = time_s + 0.5 * h.duration_s;
    if (explaining(d))
    {
        note(d, ("the state: body temperature " + degrees(temperature_core_C) + ", hydration " +
                 number(h.hydration, 3) + " (body mass " + number(body_mass_kg * 1000.0, 3) + " g of a standard " +
                 number(d->animal.parameters.standard_mass_g, 3) + " g), in " + describe(d, current) +
                 ", on its soil for " + number(time_since_contact_s / 60.0, 0) + " min")
                    .c_str());
        note(d, ("regulated: " + std::string(d->animal.parameters.thermoregulation ? "temperature" : "") +
                    (d->animal.parameters.thermoregulation && d->animal.parameters.hydroregulation ? " and " : "") +
                    (d->animal.parameters.hydroregulation ? "water" : "") +
                    (!d->animal.parameters.thermoregulation && !d->animal.parameters.hydroregulation
                         ? "nothing (the setting regulation is empty)"
                         : "")).c_str());
    }
    if (!d->animal.parameters.thermoregulation && !d->animal.parameters.hydroregulation)
    {
        if (explaining(d))
            note(d, ("without regulation the animal is at its usual place, " + describe(d, &d->rules.default_place))
                        .c_str());
        return d->rules.default_place;
    }
    if (explaining(d))
        note(d, ("the period of the hour: " + period_of(d, hour) +
                    "; active_periods: " + join(&d->animal.parameters.active_periods)).c_str());
    if (d->animal.options.behaviour_active == BehaviourActive::thresholds)
    {
        h.conditions_time_s = time_s;
        return choose_by_thresholds(d, &h);
    }

    if (explaining(d))
    {
        if (d->animal.parameters.thermoregulation)
        {
            note(d, ("the target range of the body temperature: " + degrees(d->rules.target_low_C) + " to " +
                        degrees(d->rules.target_high_C) + " (T_pref " +
                        degrees(d->animal.parameters.temperature_preferred_C) + ", VT_min " +
                        degrees(d->animal.parameters.temperature_voluntary_min_C) + ", VT_max " +
                        degrees(d->animal.parameters.temperature_voluntary_max_C) + ", temperature_precision " +
                        number(d->animal.parameters.temperature_precision, 2) + "; met within 0.05 C)").c_str());
        }
        if (d->animal.parameters.hydroregulation)
        {
            note(d, ("the hydration target: " + number(h.hydration_target, 3) +
                        (d->memory.recovering ? " (hydration_resume: it fell below hydration_voluntary_min " +
                                                   number(d->animal.parameters.hydration_voluntary_min, 3) +
                                                   " and has not yet recovered)"
                                             : " (hydration_voluntary_min)")).c_str());
        }
        note(d, "each option is predicted for the end of the hour, in the conditions of the middle of the hour; "
                "the first that meets the targets is taken (behaviour_active = target_range)");
    }

    Search search = {};
    // predicts a place, keeps the best so far, and says whether it meets the targets
    auto consider = [&](const Place *place, BehaviourOption *result = nullptr)
    { return consider_place(d, &search, &h, place, result); };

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
    const bool usual_available = available(d, &d->rules.default_place, hour);
    d->step = "1 usual place";
    if (usual_available)
    {
        const bool meets = consider(&d->rules.default_place, &default_option);
        if (explaining(d))
        {
            note(d, ("1. its usual place, " + describe(d, &d->rules.default_place) + ": " +
                     verdict(d, &default_option) + (meets ? ": it goes (or stays) there" : ""))
                        .c_str());
        }
        if (meets)
            return d->rules.default_place;
    }
    else if (explaining(d))
    {
        note(d, ("1. its usual place, " + describe(d, &d->rules.default_place) + ": not available (the pond is dry)")
                    .c_str());
    }

    // 2-4. the places where it can be active, in their order: at the surface, staying, a
    // posture and the shade; in the water, staying and the depth
    bool dry = false; // short of water at the places tried
    const BehaviourOption *usual = usual_available ? &default_option : nullptr;
    for (ActivePlace kind : d->animal.options.active_places)
    {
        const bool found = kind == ActivePlace::surface ? surface_options(d, &search, &h, usual, &chosen, &dry)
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

bool surface_options(Decision *d, Search *search, const Hour *h, const BehaviourOption *usual, Place *chosen, bool *dry)
{
    auto consider = [&](const Place *place, BehaviourOption *result = nullptr)
    { return consider_place(d, search, h, place, result); };
    auto take = [&](const Place *place)
    {
        *chosen = *place;
        return true;
    };
    const Place &current = h->current;
    // 2. staying at the surface (from elsewhere: the surface at the shade of the parameters)
    const bool at_surface = current.microhabitat.kind == MicrohabitatKind::surface;
    const Place base =
        at_surface ? current : surface_place(d->animal.parameters.shade_percent, &d->animal.default_posture);
    BehaviourOption base_option = {};
    d->step = "2 surface: stay";
    if (usual && same_place(&base, &d->rules.default_place))
    {
        base_option = *usual;
        if (explaining(d))
            note(d, ("2. at the surface, staying: " + describe(d, &base) + " is its usual place, predicted in step 1")
                        .c_str());
    }
    else
    {
        const bool meets = consider(&base, &base_option);
        if (explaining(d))
        {
            note(d, (std::string("2. at the surface, ") + (at_surface ? "staying where it is, " : "from elsewhere, ") +
                        describe(d, &base) + ": " + verdict(d, &base_option) + (meets ? ": it takes it" : "")).c_str());
        }
        if (meets)
            return take(&base);
    }
    const bool hot = d->animal.parameters.thermoregulation &&
                     base_option.temperature_predicted_C > d->rules.target_high_C + thermal_tolerance_C;
    const bool cold = d->animal.parameters.thermoregulation &&
                      base_option.temperature_predicted_C < d->rules.target_low_C - thermal_tolerance_C;
    const bool short_of_water = d->animal.parameters.hydroregulation && base_option.hydration_shortfall > 0.0;
    *dry = *dry || short_of_water;

    // 3. a posture: the orientation of the need (parallel to the sun when too hot, normal to
    // it when too cold; it matters unless the silhouette is Eq. 11 at the zenith angle),
    // with each body state that answers an unmet need (when: hot, cold, dry), in the order
    // of body_states; without such a state, the orientation alone. The shade (step 4) is
    // then sought in the first of these postures.
    Orientation orientation = base.posture.orientation;
    const bool orientable = orientation_matters(&d->animal.options);
    if (orientable)
    {
        if (hot)
            orientation = Orientation::parallel_to_sun;
        if (cold)
            orientation = Orientation::normal_to_sun;
    }
    const std::vector<BodyState> &states = d->animal.options.body_states;
    std::vector<Posture> postures;
    for (size_t i = 0; i < states.size(); ++i)
    {
        const BodyState &state = states[i];
        if ((hot && state.when_hot) || (cold && state.when_cold) || (short_of_water && state.when_dry))
        {
            Posture candidate = {};
            candidate.orientation = orientation;
            candidate.body_state = i;
            postures.push_back(candidate);
        }
    }
    if (postures.empty())
    {
        Posture candidate = base.posture;
        candidate.orientation = orientation;
        postures.push_back(candidate);
    }
    const Posture posture = postures[0];
    d->step = "3 surface: posture";
    bool tried = false;
    for (const Posture &candidate : postures)
    {
        if (same_posture(&candidate, &base.posture))
            continue;
        tried = true;
        Place place = base;
        place.posture = candidate;
        BehaviourOption option = {};
        const bool meets = consider(&place, &option);
        if (explaining(d))
            note(d,
                 ("3. a posture, " + describe(d, &place) + ": " + verdict(d, &option) + (meets ? ": it takes it" : ""))
                     .c_str());
        if (meets)
            return take(&place);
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
    const Microclimate &climate = d->places.climate;
    const double minimum = climate.shade_min_percent[h->index], maximum = climate.shade_max_percent[h->index];
    d->step = "4 surface: shade";
    if (maximum > minimum && (hot || cold))
    {
        const double edge = hot ? d->rules.target_high_C : d->rules.target_low_C;
        BehaviourOption last = {};
        auto excess = [&](double shade)
        {
            const Place shaded = surface_place(shade, &posture);
            consider(&shaded, &last);
            return last.temperature_predicted_C - edge;
        };
        const double at_minimum = excess(minimum);
        const BehaviourOption minimum_option = last;
        const double at_maximum = excess(maximum);
        const BehaviourOption maximum_option = last;
        if (explaining(d))
        {
            note(d, ("4. the shade, between the minimum " + number(minimum, 1) + "% and the maximum " +
                        number(maximum, 1) + "% of the hour, at which the predicted temperature is at the " +
                        (hot ? "upper" : "lower") + " edge, " + degrees(edge) + ": at the minimum " +
                        degrees(minimum_option.temperature_predicted_C) + ", at the maximum " +
                        degrees(maximum_option.temperature_predicted_C)).c_str());
        }
        if (at_minimum * at_maximum < 0.0)
        {
            const double shade = brent_root(excess, minimum, at_minimum, maximum, at_maximum, shade_tolerance_percent);
            if (last.place.shade_percent != shade)
                excess(shade);
            const bool meets = acceptable(&last);
            if (explaining(d))
            {
                note(d, ("  found by Brent's method (to 0.5%): " + describe(d, &last.place) + ": " + verdict(d, &last) +
                            (meets ? ": it takes it" : "")).c_str());
            }
            if (meets)
                return take(&last.place);
        }
        else if (explaining(d))
        {
            note(d, "  not bracketed: no shade in the range brings it to the edge");
        }
        if (acceptable(&minimum_option))
        {
            if (explaining(d))
                note(d, "  the minimum shade meets the targets: it takes it");
            return take(&minimum_option.place);
        }
        if (acceptable(&maximum_option))
        {
            if (explaining(d))
                note(d, "  the maximum shade meets the targets: it takes it");
            return take(&maximum_option.place);
        }
    }
    else if (maximum > minimum && short_of_water)
    {
        const Place place = surface_place(maximum, &posture);
        BehaviourOption option = {};
        const bool meets = consider(&place, &option);
        if (explaining(d))
        {
            note(d, ("4. short of water only: the maximum shade, " + describe(d, &place) + ": " + verdict(d, &option) +
                        (meets ? ": it takes it" : "")).c_str());
        }
        if (meets)
            return take(&place);
    }
    else if (explaining(d))
    {
        note(d, (maximum > minimum
                     ? "4. the shade is not tried (neither too hot, too cold nor short of water)"
                     : "4. the shade cannot change this hour (minimum and maximum shade " + number(minimum, 1) + "%)")
                    .c_str());
    }
    return false;
}

bool water_options(Decision *d, Search *search, const Hour *h, const BehaviourOption *usual, Place *chosen, bool *dry)
{
    if (!d->places.climate.water_present(h->index))
    { // the pond is dry
        if (explaining(d))
            note(d, "2. in the water: the pond is dry");
        return false;
    }
    auto consider = [&](const Place *place, BehaviourOption *result = nullptr)
    { return consider_place(d, search, h, place, result); };
    auto take = [&](const Place *place)
    {
        *chosen = *place;
        return true;
    };
    // 2. staying in the water, at its depth within the range (from elsewhere: the usual depth)
    const Place &current = h->current;
    const bool in_water = current.microhabitat.kind == MicrohabitatKind::water;
    const double depth =
        in_water ? std::min(std::max(current.water_depth_fraction, d->rules.water_depth_min), d->rules.water_depth_max)
                 : d->animal.parameters.water_depth_fraction;
    const Place base = water_place(d, depth);
    BehaviourOption base_option = {};
    d->step = "2 water: stay";
    if (usual && same_place(&base, &d->rules.default_place))
    {
        base_option = *usual;
        if (explaining(d))
            note(d, ("2. in the water, staying: " + describe(d, &base) + " is its usual place, predicted in step 1")
                        .c_str());
    }
    else
    {
        const bool meets = consider(&base, &base_option);
        if (explaining(d))
        {
            note(d, (std::string("2. in the water, ") +
                        (in_water ? "staying where it is, " : "from elsewhere, at its usual depth, ") +
                        describe(d, &base) + ": " + verdict(d, &base_option) + (meets ? ": it takes it" : "")).c_str());
        }
        if (meets)
            return take(&base);
    }
    const bool hot = d->animal.parameters.thermoregulation &&
                     base_option.temperature_predicted_C > d->rules.target_high_C + thermal_tolerance_C;
    const bool cold = d->animal.parameters.thermoregulation &&
                      base_option.temperature_predicted_C < d->rules.target_low_C - thermal_tolerance_C;
    *dry = *dry || (d->animal.parameters.hydroregulation && base_option.hydration_shortfall > 0.0);

    // 3. the depth that brings the temperature to the edge of the target range: the depth
    // fraction d at which T(t + dt; d) = T_high (too hot) or T_low (too cold), found by
    // Brent's method between the shallowest and the deepest depth the animal reaches
    d->step = "3 water: depth";
    if (d->rules.water_depth_max > d->rules.water_depth_min && (hot || cold))
    {
        const double edge = hot ? d->rules.target_high_C : d->rules.target_low_C;
        BehaviourOption last = {};
        auto excess = [&](double depth)
        {
            const Place at_depth = water_place(d, depth);
            consider(&at_depth, &last);
            return last.temperature_predicted_C - edge;
        };
        const double at_shallowest = excess(d->rules.water_depth_min);
        const BehaviourOption shallowest = last;
        const double at_deepest = excess(d->rules.water_depth_max);
        const BehaviourOption deepest = last;
        if (explaining(d))
        {
            note(d, ("3. the depth, between " + number(d->rules.water_depth_min, 3) + " and " +
                        number(d->rules.water_depth_max, 3) +
                        " (water_depth_range), at which the predicted temperature is at the " +
                        (hot ? "upper" : "lower") + " edge, " + degrees(edge) + ": shallowest " +
                        degrees(shallowest.temperature_predicted_C) + ", deepest " +
                        degrees(deepest.temperature_predicted_C)).c_str());
        }
        if (at_shallowest * at_deepest < 0.0)
        {
            const double depth = brent_root(excess, d->rules.water_depth_min, at_shallowest, d->rules.water_depth_max,
                                            at_deepest, depth_tolerance_fraction);
            if (last.place.water_depth_fraction != depth)
                excess(depth);
            const bool meets = acceptable(&last);
            if (explaining(d))
            {
                note(d, ("  found by Brent's method (to 0.005): " + describe(d, &last.place) + ": " +
                         verdict(d, &last) + (meets ? ": it takes it" : ""))
                            .c_str());
            }
            if (meets)
                return take(&last.place);
        }
        else if (explaining(d))
        {
            note(d, "  not bracketed: no depth in the range brings it to the edge");
        }
        if (acceptable(&shallowest))
        {
            if (explaining(d))
                note(d, "  the shallowest depth meets the targets: it takes it");
            return take(&shallowest.place);
        }
        if (acceptable(&deepest))
        {
            if (explaining(d))
                note(d, "  the deepest depth meets the targets: it takes it");
            return take(&deepest.place);
        }
    }
    else if (explaining(d))
    {
        note(d, d->rules.water_depth_max > d->rules.water_depth_min
                    ? "3. the depth is not tried (neither too hot nor too cold)"
                    : "3. a single depth (water_depth_range): no thermoregulation in water");
    }
    return false;
}

// the period of an hour: night without global solar radiation, twilight with light but the
// sun below the horizon (zenith angle >= 90 degrees), otherwise day
bool in_active_period(Decision *d, size_t hour)
{
    const Microclimate &m = d->places.climate;
    const std::vector<ActivePeriod> &periods = d->animal.options.active_periods;
    if (m.solar_global_W_m2[hour] <= 0.0)
        return has(&periods, ActivePeriod::night);
    if (m.zenith_deg[hour] >= 90.0)
        return has(&periods, ActivePeriod::twilight); // light, sun below the horizon
    return has(&periods, ActivePeriod::day);
}

double soil_temperature_C(Decision *d, const Microhabitat *retreat, size_t hour)
{
    const Microclimate &m = d->places.climate;
    const SoilProfile &soil = retreat->shaded_ground ? m.shaded_soil : m.open_soil;
    return soil.temperature_C[retreat->node][hour];
}

bool in_threshold_active_period(Decision *d, size_t hour)
{
    // an animal that is active only at twilight may be at the surface at every hour (the
    // activity periods are checked for a diurnal animal, a nocturnal one, and one with none,
    // and this case is none of them)
    const std::vector<ActivePeriod> &periods = d->animal.options.active_periods;
    if (has(&periods, ActivePeriod::twilight) && !has(&periods, ActivePeriod::day) &&
        !has(&periods, ActivePeriod::night))
    {
        return true;
    }
    return in_active_period(d, hour);
}

Place burrow_by_soil_temperature(Decision *d, size_t hour)
{
    // the shallowest retreat whose soil is between CT_min and CT_max - (CT_max - VT_max) / 2,
    // or the deepest one (one ground per depth: open before shaded)
    const double lowest = d->animal.parameters.temperature_critical_min_C;
    const double highest =
        d->animal.parameters.temperature_critical_max_C -
        0.5 * (d->animal.parameters.temperature_critical_max_C - d->animal.parameters.temperature_voluntary_max_C);
    Place place = {};
    place.posture = d->animal.default_posture;
    place.microhabitat = d->rules.retreats.back();
    if (explaining(d))
    {
        note(d, ("shelter (behaviour_shelter = thresholds, NicheMapR's SELDEP.f): the shallowest retreat whose soil is "
                 "between "
                 "CT_min " +
                 degrees(lowest) + " and CT_max - (CT_max - VT_max) / 2 = " + degrees(highest) + ", or the deepest")
                    .c_str());
    }
    bool found = false;
    for (const Microhabitat &retreat : d->rules.retreats)
    {
        const double soil = soil_temperature_C(d, &retreat, hour);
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

Place choose_by_thresholds(Decision *d, const Hour *h)
{
    const Parameters &p = d->animal.parameters;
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
    if (h->current.microhabitat.kind == MicrohabitatKind::retreat)
    {
        const double soil = soil_temperature_C(d, &h->current.microhabitat, h->index);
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
        note(d,
             (std::string("2. activity period: ") +
                 (twilight_only   ? "active only at twilight, so at every hour (NicheMapR's checks)"
                  : active_period ? "an active period"
                                  : "not an active period") +
                 (!active_period ? (can_burrow ? ": it goes underground" : ": without retreats it stays at the surface")
                                 : "")).c_str());
    }
    if (can_burrow && !active_period)
        return shelter(d, h);
    // 2b. a satiated animal (DEB stomach) goes to the burrow of rule 1 unless its body
    // temperature has reached T_pref and T_RB_min; then it thermoregulates as usual, without
    // foraging (NicheMapR's satiation)
    if (can_burrow && d->memory.satiated &&
        (h->temperature_core_C < p.temperature_preferred_C || h->temperature_core_C < p.temperature_emergence_min_C))
    {
        if (explaining(d))
            note(d, "2b. satiated, and its body below T_pref or T_RB_min: it goes underground");
        return shelter(d, h);
    }
    if (explaining(d) && d->memory.satiated)
        note(d, "2b. satiated, but its body has reached T_pref and T_RB_min: it thermoregulates without foraging");
    // where it goes when the rules send it underground; without retreats, the surface place
    // reached so far
    auto underground_or = [&](const Place *at_surface)
    {
        if (can_burrow)
        {
            if (explaining(d))
                note(d, "it goes underground");
            return shelter(d, h);
        }
        if (explaining(d))
            note(d, ("it would go underground, but has no retreats: it stays at " + describe(d, at_surface)).c_str());
        return *at_surface;
    };

    // 3. at the surface, in the open
    const Microclimate &climate = d->places.climate;
    const double minimum = climate.shade_min_percent[h->index], maximum = climate.shade_max_percent[h->index];
    const Posture usual = d->animal.default_posture;
    const bool orientable = orientation_matters(&d->animal.options);
    auto steady = [&](const Place *place) { return predict_steady(d, h, place).temperature_steady_C; };
    // the least shade, in steps of shade_step_percent from the minimum, at which
    // excess(shade) <= 0, given excess(minimum) > 0 >= excess(maximum)
    auto least_shade = [&](const Posture *posture, auto excess_at, double at_minimum, double at_maximum)
    {
        d->step = "shade (steps)";
        auto excess = [&](double shade)
        {
            const Place shaded = surface_place(shade, posture);
            return excess_at(&shaded);
        };
        double shade = brent_root(excess, minimum, at_minimum, maximum, at_maximum, 0.1);
        const double step = p.shade_step_percent;
        // rounded up to the steps: s = s_min + step ceil((s - s_min) / step)
        if (step > 0.0)
        {
            shade = std::min(maximum, minimum + step * std::ceil((shade - minimum) / step - 1e-9));
            if (shade < maximum && excess(shade) > 0.0)
                shade = std::min(maximum, shade + step);
        }
        const Place place = surface_place(shade, posture);
        if (explaining(d))
        {
            note(d, ("  the least shade, in steps of shade_step_percent " + number(step, 1) +
                        "% from the minimum (NicheMapR's "
                        "SHADEADJUST.f; the crossing found by Brent's method and rounded up to a step): " +
                        describe(d, &place) + ": it takes it").c_str());
        }
        return place;
    };
    const Place open = surface_place(minimum, &usual);
    const double basking = p.temperature_basking_min_C;
    // the posture is not reset at the start of an hour: an animal that turned normal to the
    // sun because it was cold keeps that posture (and its contact) until its body reaches
    // VT_min. The hour starts in the open in that posture, or in the posture of the
    // parameters.
    const bool carried = h->current.microhabitat.kind == MicrohabitatKind::surface &&
                         h->current.posture.orientation == Orientation::normal_to_sun &&
                         !same_posture(&h->current.posture, &usual) &&
                         h->temperature_core_C < p.temperature_voluntary_min_C;
    const Place start = carried ? surface_place(minimum, &h->current.posture) : open;
    d->step = "start";
    const double at_start = steady(&start);
    if (explaining(d))
    {
        note(d,
             ("3. the start: " + describe(d, &start) +
                 (carried ? " (it keeps the cold posture of the last hour, its body being still below VT_min)" : "") +
                 ": T_ss " + degrees(at_start)).c_str());
    }
    double in_open_cache = std::numeric_limits<double>::quiet_NaN();
    auto in_open = [&]() {  // in the open in the posture of the parameters
    if (!carried) return at_start;
    if (std::isnan(in_open_cache)) {
      d->step = "open, usual posture";
      in_open_cache = steady(&open);
      if (explaining(d))
          note(d, ("  in the open in the posture of the parameters, " + describe(d, &open) + ": T_ss " +
                   degrees(in_open_cache))
                      .c_str());
    }
    return in_open_cache;
  };
    // too cold (below T_B_min): normal to the sun, and pressed against the ground if it is
    // warmer than the body; an animal already in that posture keeps it
    auto cold_posture = [&]()
    {
        if (carried)
            return start.posture;
        Posture posture = usual;
        if (orientable)
            posture.orientation = Orientation::normal_to_sun;
        const Conditions c =
            conditions_at(&d->places, &d->rows, &open.microhabitat, position(&open), h->conditions_time_s);
        const bool pressed = c.temperature_substrate_C > at_start;
        if (pressed)
            posture.body_state = d->animal.options.pressed_state;
        if (explaining(d))
        {
            note(
                d,
                (std::string("  too cold: ") +
                 (orientable ? "it turns normal to the sun" : "the orientation does not matter (silhouette = zenith)") +
                 (pressed ? "; the ground, " + degrees(c.temperature_substrate_C) +
                                ", is warmer than T_ss: pressed against it (body state pressed, contact x " +
                                number(d->animal.options.body_states[d->animal.options.pressed_state].contact, 2) + ")"
                          : "; the ground, " + degrees(c.temperature_substrate_C) +
                                ", is not warmer than T_ss: not pressed against it"))
                    .c_str());
        }
        return posture;
    };
    // the temperature in the open in the cold posture
    auto facing_temperature = [&](const Place *facing)
    {
        d->step = "cold posture";
        const double t = same_posture(&facing->posture, &start.posture) ? at_start : steady(facing);
        if (explaining(d))
            note(d, ("  " + describe(d, facing) + ": T_ss " + degrees(t)).c_str());
        return t;
    };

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
            return underground_or(&start);
        }
        if (at_start >= basking)
        {
            if (explaining(d))
                note(d, "  T_ss is between T_B_min and VT_max: it stays at the start");
            return start;
        }
        const Posture facing = cold_posture();
        const Place facing_open = surface_place(minimum, &facing);
        const double facing_open_temperature = facing_temperature(&facing_open);
        if (facing_open_temperature >= basking)
        {
            if (explaining(d))
                note(d, "  at least T_B_min: it takes it");
            return facing_open;
        }
        if (maximum > minimum)
        {
            d->step = "maximum shade";
            auto shortfall = [&](const Place *place) { return basking - steady(place); };
            const Place most_shaded = surface_place(maximum, &facing);
            const double at_maximum = shortfall(&most_shaded);
            if (explaining(d))
            {
                note(d, ("  below T_B_min; shade reduces the radiation to the cold night sky: at the maximum shade " +
                            number(maximum, 1) + "%, T_ss " + degrees(basking - at_maximum)).c_str());
            }
            if (at_maximum <= 0.0)
                return least_shade(&facing, shortfall, basking - facing_open_temperature, at_maximum);
            if (explaining(d))
                note(d, "  even the maximum shade leaves it below T_B_min");
            return underground_or(&most_shaded);
        }
        if (explaining(d))
            note(d, "  below T_B_min, and the shade cannot change this hour");
        return underground_or(&facing_open);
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
                        (at_start < p.temperature_voluntary_min_C ? "basking (below VT_min)" : "foraging")).c_str());
        }
        return start;
    }
    if (at_start > p.temperature_preferred_C)
    {
        // too hot, from the posture of the parameters: parallel to the sun first (only above
        // VT_max and not from the cold posture), then shade
        if (explaining(d))
            note(d, "  T_ss is above T_pref: too hot");
        const double hot = in_open();
        if (carried && hot <= p.temperature_preferred_C)
        { // back to the usual posture, one step of shade
            const Place place = surface_place(std::min(maximum, minimum + std::max(p.shade_step_percent, 0.0)), &usual);
            if (explaining(d))
            {
                note(d, ("  in the posture of the parameters it is at most T_pref: as NicheMapR, back to that posture "
                        "with one step "
                        "of shade, " +
                            describe(d, &place)).c_str());
            }
            return place;
        }
        if (!carried && hot > p.temperature_voluntary_max_C && orientable)
        {
            Place parallel = open;
            parallel.posture.orientation = Orientation::parallel_to_sun;
            d->step = "parallel to the sun";
            const double t = steady(&parallel);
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
        if (maximum > minimum)
        {
            const Place most_shade = surface_place(maximum, &usual);
            d->step = "maximum shade";
            const double at_maximum = steady(&most_shade);
            if (explaining(d))
                note(d,
                     ("  at the maximum shade, " + describe(d, &most_shade) + ": T_ss " + degrees(at_maximum)).c_str());
            // the least shade at which T_ss is at most T_pref
            auto excess = [&](const Place *place) { return steady(place) - p.temperature_preferred_C; };
            if (at_maximum <= p.temperature_preferred_C)
            {
                return least_shade(&usual, excess, hot - p.temperature_preferred_C,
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
        const Place best = maximum > minimum ? surface_place(maximum, &usual) : open;
        return underground_or(&best);
    }
    // too cold: normal to the sun (and pressed against warmer ground), else underground
    if (explaining(d))
        note(d, "  T_ss is below T_B_min: too cold");
    const Posture cold_facing = cold_posture();
    const Place facing = surface_place(minimum, &cold_facing);
    if (!same_posture(&facing.posture, &start.posture) && facing_temperature(&facing) >= basking)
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
    return underground_or(&facing);
}

} // namespace

bool is_active(const BehaviourRules *rules, const Animal *animal, const Place *place, double temperature_core_C,
               double body_mass_kg)
{
    const MicrohabitatKind kind = place->microhabitat.kind;
    return ((kind == MicrohabitatKind::surface && rules->active_at_surface) ||
            (kind == MicrohabitatKind::water && rules->active_in_water)) &&
           temperature_core_C >= animal->parameters.temperature_voluntary_min_C &&
           temperature_core_C <= animal->parameters.temperature_voluntary_max_C &&
           body_mass_kg / animal->standard_mass_kg >= animal->parameters.hydration_voluntary_min;
}

Place choose_place(const BehaviourRules *rules, BehaviourMemory *memory, const Animal *animal, const BodyInputs *inputs,
                   const PlaceConditions *places, PlaceRows *rows, size_t hour, double time_s, double next_time_s,
                   double temperature_core_C, double body_mass_kg, const Place *current, double time_since_contact_s,
                   const BodyNodes *nodes)
{
    TimeBlock("behaviour decision");
    const BodyNodes no_nodes{}; // nodes not given: at the core temperature
    if (!nodes)
        nodes = &no_nodes;
    Decision d{*rules, *memory, *animal, *inputs, *places, *rows};
    return choose(&d, hour, time_s, next_time_s, temperature_core_C, body_mass_kg, current, time_since_contact_s,
                  nodes);
}

Place dry_bed(const Animal *animal)
{
    Place place = {};
    place.microhabitat.kind = MicrohabitatKind::surface;
    place.microhabitat.node = 0;
    place.shade_percent = animal->parameters.shade_percent;
    place.posture = animal->default_posture;
    return place;
}

} // namespace ectophys
