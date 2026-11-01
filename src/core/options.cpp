#include "options.h"

#include <cmath>
#include <initializer_list>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace ectophys
{

namespace
{

// value of `text` in `names` (a pointer and a count, passed by value), or an error listing the
// allowed values
template <class Enum>
Enum choose(const char *text_text, std::initializer_list<std::pair<const char *, Enum>> names, const char *message_text)
{
    const std::string text = text_text;
    const std::string message = message_text;
    for (const auto &name : names)
    {
        if (text == name.first)
            return name.second;
    }
    throw std::invalid_argument(message);
}

// the values of a list of names, in their order, or an error naming the parameter and its
// allowed values (an unknown name, or one given twice)
template <class Enum>
std::vector<Enum> choose_list(const char *parameter_text, const std::vector<std::string> *texts,
                              std::initializer_list<std::pair<const char *, Enum>> names, const char *allowed_text)
{
    const std::string parameter = parameter_text;
    const std::string allowed = allowed_text;
    std::vector<Enum> list;
    for (const std::string &text : *texts)
    {
        const Enum value =
            choose<Enum>(text.c_str(), names, (parameter + ": " + text + " is not one of " + allowed).c_str());
        if (has(&list, value))
            throw std::invalid_argument(parameter + ": " + text + " given more than once");
        list.push_back(value);
    }
    return list;
}

// a number of a body state field, or an error naming it
double body_state_number(const char *state_text, const char *field_text, const char *value_text)
{
    const std::string state = state_text;
    const std::string field = field_text;
    const std::string value = value_text;
    size_t used = 0;
    double number = 0.0;
    try
    {
        number = std::stod(value, &used);
    }
    catch (const std::exception &)
    {
        used = 0;
    }
    if (used == 0 || used != value.size() || !std::isfinite(number))
    {
        throw std::invalid_argument("body_states: " + state + ": " + field + " must be a number, not " + value);
    }
    return number;
}

} // namespace

bool BodyState::unchanged() const
{
    return std::isnan(exposed) && contact == 1.0 && std::isnan(silhouette) && std::isnan(solar_absorptivity) &&
           std::isnan(skin_resistance_s_m) && std::isnan(skin_wet_fraction);
}

BodyState parse_body_state(const char *text_text)
{
    const std::string text = text_text;
    std::istringstream words(text);
    BodyState state = {};
    if (!(words >> state.name))
        throw std::invalid_argument("body_states: a body state without a name");
    if (state.name.find('=') != std::string::npos)
    {
        throw std::invalid_argument("body_states: " + text + " must start with the name of the state");
    }
    std::string word;
    while (words >> word)
    {
        const size_t equals = word.find('=');
        if (equals == std::string::npos || equals == 0 || equals + 1 == word.size())
        {
            throw std::invalid_argument("body_states: " + state.name + ": " + word + " is not field=value");
        }
        const std::string field = word.substr(0, equals), value = word.substr(equals + 1);
        if (field == "exposed")
        {
            state.exposed = body_state_number(state.name.c_str(), field.c_str(), value.c_str());
            if (!(state.exposed > 0.0))
                throw std::invalid_argument("body_states: " + state.name + ": exposed must be positive");
        }
        else if (field == "contact")
        {
            state.contact = body_state_number(state.name.c_str(), field.c_str(), value.c_str());
            if (!(state.contact >= 0.0))
                throw std::invalid_argument("body_states: " + state.name + ": contact must be at least 0");
        }
        else if (field == "silhouette")
        {
            state.silhouette = body_state_number(state.name.c_str(), field.c_str(), value.c_str());
            if (!(state.silhouette > 0.0))
                throw std::invalid_argument("body_states: " + state.name + ": silhouette must be positive");
        }
        else if (field == "solar_absorptivity")
        {
            state.solar_absorptivity = body_state_number(state.name.c_str(), field.c_str(), value.c_str());
            if (!(state.solar_absorptivity >= 0.0 && state.solar_absorptivity <= 1.0))
            {
                throw std::invalid_argument("body_states: " + state.name +
                                            ": solar_absorptivity must be between 0 and 1");
            }
        }
        else if (field == "skin_resistance_s_m")
        {
            state.skin_resistance_s_m = body_state_number(state.name.c_str(), field.c_str(), value.c_str());
            if (!(state.skin_resistance_s_m >= 0.0))
            {
                throw std::invalid_argument("body_states: " + state.name + ": skin_resistance_s_m must be at least 0");
            }
        }
        else if (field == "skin_wet_fraction")
        {
            state.skin_wet_fraction = body_state_number(state.name.c_str(), field.c_str(), value.c_str());
            if (!(state.skin_wet_fraction >= 0.0 && state.skin_wet_fraction <= 1.0))
            {
                throw std::invalid_argument("body_states: " + state.name +
                                            ": skin_wet_fraction must be between 0 and 1");
            }
        }
        else if (field == "when")
        {
            std::stringstream needs(value);
            std::string need;
            while (std::getline(needs, need, '+'))
            {
                if (need == "hot")
                {
                    state.when_hot = true;
                }
                else if (need == "cold")
                {
                    state.when_cold = true;
                }
                else if (need == "dry")
                {
                    state.when_dry = true;
                }
                else
                {
                    throw std::invalid_argument("body_states: " + state.name +
                                                ": when must be hot, cold and/or dry joined by +, not " + value);
                }
            }
        }
        else
        {
            throw std::invalid_argument("body_states: " + state.name + ": " + field +
                                        " is not one of exposed, contact, silhouette, solar_absorptivity, "
                                        "skin_resistance_s_m, skin_wet_fraction and when");
        }
    }
    return state;
}

ModelOptions resolve_options(const Parameters *p)
{
    ModelOptions o = {};
    o.shape = choose<Shape>(
        p->shape.c_str(),
        {{"allometric", Shape::allometric}, {"cylinder", Shape::cylinder}, {"ellipsoid", Shape::ellipsoid}},
        "shape must be allometric, cylinder or ellipsoid");
    o.shape_solid =
        choose<ShapeSolid>(p->shape_solid.c_str(), {{"sphere", ShapeSolid::sphere}, {"cylinder", ShapeSolid::cylinder}},
                           "shape_solid must be sphere or cylinder");
    o.conduction = choose<Conduction>(p->conduction.c_str(),
                                      {{"tracy_hemisphere", Conduction::tracy_hemisphere},
                                       {"uniform_heat_generation", Conduction::uniform_heat_generation}},
                                      "conduction must be tracy_hemisphere or uniform_heat_generation");
    o.convection = choose<Convection>(p->convection.c_str(),
                                      {{"tracy_frog", Convection::tracy_frog}, {"mixed", Convection::mixed}},
                                      "convection must be tracy_frog or mixed");
    o.thermal_layers = choose<ThermalLayers>(p->thermal_layers.c_str(),
                                             {{"core", ThermalLayers::core}, {"core_shell", ThermalLayers::core_shell}},
                                             "thermal_layers must be core or core_shell");
    o.appendages = choose<Appendages>(p->appendages.c_str(), {{"none", Appendages::none}, {"limbs", Appendages::limbs}},
                                      "appendages must be none or limbs");
    o.skin_regions =
        choose<SkinRegions>(p->skin_regions.c_str(), {{"one", SkinRegions::one}, {"by_medium", SkinRegions::by_medium}},
                            "skin_regions must be one or by_medium");
    o.turbulence = choose<Turbulence>(
        p->turbulence.c_str(), {{"none", Turbulence::none}, {"kowalski_mitchell", Turbulence::kowalski_mitchell}},
        "turbulence must be none or kowalski_mitchell");
    o.sky_radiation = choose<SkyRadiation>(p->sky_radiation.c_str(),
                                           {{"brunt", SkyRadiation::brunt}, {"brutsaert", SkyRadiation::brutsaert}},
                                           "sky_radiation must be brunt or brutsaert");
    if (o.thermal_layers == ThermalLayers::core_shell &&
        !(p->shell_mass_fraction > 0.0 && p->shell_position > 0.0 && p->shell_position < 1.0))
    {
        throw std::invalid_argument(
            "thermal_layers = core_shell needs shell_mass_fraction > 0 and 0 < shell_position < 1");
    }
    if (o.appendages == Appendages::limbs && !(p->appendage_area_fraction > 0.0 && p->appendage_area_fraction < 1.0 &&
                                               p->appendage_mass_fraction > 0.0 && p->appendage_diameter_m > 0.0))
    {
        throw std::invalid_argument(
            "appendages = limbs needs 0 < appendage_area_fraction < 1, appendage_mass_fraction > 0 and "
            "appendage_diameter_m > 0");
    }
    const double inner_fraction = (o.thermal_layers == ThermalLayers::core_shell ? p->shell_mass_fraction : 0.0) +
                                  (o.appendages == Appendages::limbs ? p->appendage_mass_fraction : 0.0);
    if (!(inner_fraction < 1.0))
    {
        throw std::invalid_argument(
            "shell_mass_fraction and appendage_mass_fraction must leave mass to the core (sum < 1)");
    }
    if (p->blood_flow_heating_g_kg_s < 0.0 || p->blood_flow_cooling_g_kg_s < 0.0 ||
        p->blood_flow_appendage_heating_g_kg_s < 0.0 || p->blood_flow_appendage_cooling_g_kg_s < 0.0 ||
        p->appendage_tissue_conductance_W_K < 0.0)
    {
        throw std::invalid_argument("blood flows and appendage_tissue_conductance_W_K must not be negative");
    }
    if (o.turbulence == Turbulence::kowalski_mitchell && !(p->height_above_ground_m > 0.0))
    {
        throw std::invalid_argument("turbulence = kowalski_mitchell needs height_above_ground_m > 0");
    }
    if (!(p->exhaled_temperature_fraction >= 0.0 && p->exhaled_temperature_fraction <= 1.0))
    {
        throw std::invalid_argument("exhaled_temperature_fraction must be between 0 and 1");
    }
    o.orientation = choose<Orientation>(p->orientation.c_str(),
                                        {{"normal_to_sun", Orientation::normal_to_sun},
                                         {"parallel_to_sun", Orientation::parallel_to_sun},
                                         {"average", Orientation::average}},
                                        "orientation must be normal_to_sun, parallel_to_sun or average");
    o.silhouette = choose<Silhouette>(p->silhouette.c_str(),
                                      {{"zenith", Silhouette::zenith},
                                       {"normal_parallel", Silhouette::normal_parallel},
                                       {"allometric", Silhouette::allometric}},
                                      "silhouette must be zenith, normal_parallel or allometric");
    o.skin_humidity = choose<SkinHumidity>(
        p->skin_humidity.c_str(),
        {{"saturated", SkinHumidity::saturated}, {"water_potential", SkinHumidity::water_potential}},
        "skin_humidity must be saturated or water_potential");
    o.skin_below_zero = choose<SkinBelowZero>(
        p->skin_below_zero.c_str(),
        {{"skin_temperature", SkinBelowZero::skin_temperature}, {"at_zero_C", SkinBelowZero::at_zero_C}},
        "skin_below_zero must be skin_temperature or at_zero_C");
    o.water_potential = choose<WaterPotential>(
        p->water_potential.c_str(),
        {{"polynomial", WaterPotential::polynomial}, {"specific_hydration", WaterPotential::specific_hydration}},
        "water_potential must be polynomial or specific_hydration");
    o.soil_hydraulics = choose<SoilHydraulicsModel>(
        p->soil_hydraulics.c_str(),
        {{"campbell", SoilHydraulicsModel::campbell}, {"skin_limited", SoilHydraulicsModel::skin_limited}},
        "soil_hydraulics must be campbell or skin_limited");
    o.uptake_radius = choose<UptakeRadius>(p->uptake_radius.c_str(),
                                           {{"disk", UptakeRadius::disk}, {"printed", UptakeRadius::printed}},
                                           "uptake_radius must be disk or printed");
    o.regulation_priority = choose<RegulationPriority>(
        p->regulation_priority.c_str(),
        {{"hydration", RegulationPriority::hydration}, {"temperature", RegulationPriority::temperature}},
        "regulation_priority must be hydration or temperature");
    o.retreat_ground = choose_list<RetreatGround>("retreat_ground", &p->retreat_ground,
                                                  {{"open", RetreatGround::open}, {"shaded", RetreatGround::shaded}},
                                                  "open and/or shaded");
    if (o.retreat_ground.empty())
        throw std::invalid_argument("retreat_ground must name a ground: open and/or shaded");
    // "auto": the metabolic heat of the energy budget when it runs, else the allometry
    o.metabolism =
        p->metabolism == "auto"
            ? (p->deb ? Metabolism::deb : Metabolism::allometric)
            : choose<Metabolism>(
                  p->metabolism.c_str(),
                  {{"allometric", Metabolism::allometric}, {"deb", Metabolism::deb}, {"none", Metabolism::none}},
                  "metabolism must be auto, allometric, deb or none");
    if (o.metabolism == Metabolism::deb && !p->deb)
    {
        throw std::invalid_argument("metabolism = deb needs the energy budget (deb = std or romoli)");
    }
    if (o.metabolism == Metabolism::allometric && p->deb)
    {
        throw std::invalid_argument(
            "with the energy budget the metabolic heat is that of the budget: metabolism = auto, deb or none");
    }
    o.behaviour_active = choose<BehaviourActive>(
        p->behaviour_active.c_str(),
        {{"target_range", BehaviourActive::target_range}, {"thresholds", BehaviourActive::thresholds}},
        "behaviour_active must be target_range or thresholds");
    o.behaviour_shelter = choose<BehaviourShelter>(p->behaviour_shelter.c_str(),
                                                   {{"first_in_range", BehaviourShelter::first_in_range},
                                                    {"wettest", BehaviourShelter::wettest},
                                                    {"thresholds", BehaviourShelter::thresholds}},
                                                   "behaviour_shelter must be first_in_range, wettest or thresholds");
    o.refuges = choose_list<Refuge>("refuges", &p->refuges, {{"soil", Refuge::soil}, {"water", Refuge::water}},
                                    "soil and/or water");
    o.active_periods = choose_list<ActivePeriod>(
        "active_periods", &p->active_periods,
        {{"day", ActivePeriod::day}, {"twilight", ActivePeriod::twilight}, {"night", ActivePeriod::night}},
        "day, twilight and/or night");
    o.foraging_places = choose_list<PlaceKind>(
        "foraging_places", &p->foraging_places,
        {{"surface", PlaceKind::surface}, {"retreat", PlaceKind::retreat}, {"water", PlaceKind::water}},
        "surface, retreat and/or water");
    o.spawning_places = choose_list<PlaceKind>(
        "spawning_places", &p->spawning_places,
        {{"surface", PlaceKind::surface}, {"retreat", PlaceKind::retreat}, {"water", PlaceKind::water}},
        "surface, retreat and/or water");
    o.active_places = choose_list<ActivePlace>("active_places", &p->active_places,
                                               {{"surface", ActivePlace::surface}, {"water", ActivePlace::water}},
                                               "surface and/or water");
    o.water_profile = choose<WaterProfile>(p->water_profile.c_str(),
                                           {{"linear", WaterProfile::linear}, {"mixed", WaterProfile::mixed}},
                                           "water_profile must be linear or mixed");
    o.water_light =
        choose<WaterLight>(p->water_light.c_str(), {{"none", WaterLight::none}, {"attenuated", WaterLight::attenuated}},
                           "water_light must be none or attenuated");
    if (o.water_light == WaterLight::attenuated &&
        !(p->water_light_attenuation_per_m >= 0.0 && std::isfinite(p->water_light_attenuation_per_m)))
    {
        throw std::invalid_argument(
            "water_light = attenuated needs water_light_attenuation_per_m (K_d, 1/m, at least 0)");
    }
    o.water_properties = choose<WaterProperties>(
        p->water_properties.c_str(),
        {{"polynomials", WaterProperties::polynomials}, {"reference", WaterProperties::reference}},
        "water_properties must be polynomials or reference");
    o.solver = choose<IntegrationMethod>(p->solver.c_str(),
                                         {{"automatic", IntegrationMethod::automatic},
                                          {"dormand_prince", IntegrationMethod::dormand_prince},
                                          {"rosenbrock", IntegrationMethod::rosenbrock}},
                                         "solver must be automatic, dormand_prince or rosenbrock");
    o.on_dry_pond =
        choose<OnDryPond>(p->on_dry_pond.c_str(), {{"stop", OnDryPond::stop}, {"surface", OnDryPond::surface}},
                          "on_dry_pond must be stop or surface");
    o.drinking = choose<Drinking>(p->drinking.c_str(),
                                  {{"none", Drinking::none}, {"rate", Drinking::rate}, {"refill", Drinking::refill}},
                                  "drinking must be none, rate or refill");
    o.wet_ground = choose<WetGround>(p->wet_ground.c_str(),
                                     {{"none", WetGround::none}, {"water_available", WetGround::water_available}},
                                     "wet_ground must be none or water_available");
    o.drinking_water = choose_list<DrinkingWater>("drinking_water", &p->drinking_water,
                                                  {{"always", DrinkingWater::always},
                                                   {"rain", DrinkingWater::rain},
                                                   {"dew", DrinkingWater::dew},
                                                   {"hours", DrinkingWater::hours},
                                                   {"given", DrinkingWater::given}},
                                                  "always, rain, dew, hours and/or given");
    if (o.drinking != Drinking::none && !(p->drinking_rate > 0.0))
        throw std::invalid_argument("drinking_rate must be positive");

    // the body states: usual, those of the parameter, and pressed (the contact x 1.2 of
    // NicheMapR's thermoregulation) unless the parameter defines it
    BodyState usual = {};
    usual.name = "usual";
    o.body_states.push_back(usual);
    for (const std::string &text : p->body_states)
    {
        const BodyState state = parse_body_state(text.c_str());
        if (state.name == "usual")
            throw std::invalid_argument("body_states: usual is the body without changes, and cannot be defined");
        for (const BodyState &other : o.body_states)
        {
            if (other.name == state.name)
                throw std::invalid_argument("body_states: " + state.name + " is defined twice");
        }
        o.body_states.push_back(state);
    }
    o.pressed_state = o.body_states.size();
    for (size_t i = 0; i < o.body_states.size(); ++i)
    {
        if (o.body_states[i].name == "pressed")
            o.pressed_state = i;
    }
    if (o.pressed_state == o.body_states.size())
    {
        BodyState pressed = {};
        pressed.name = "pressed";
        pressed.contact = 1.2;
        o.body_states.push_back(pressed);
    }
    o.body_state = o.body_states.size();
    std::string names;
    for (size_t i = 0; i < o.body_states.size(); ++i)
    {
        if (o.body_states[i].name == p->body_state)
            o.body_state = i;
        names += (i ? ", " : "") + o.body_states[i].name;
    }
    if (o.body_state == o.body_states.size())
    {
        throw std::invalid_argument("body_state: " + p->body_state + " is not one of the body states (" + names + ")");
    }
    return o;
}

} // namespace ectophys
