#include "options.h"
#include "types.h"
#include "errors.h"

#include <math.h>
#include <stdio.h>
#include <string>
#include <string.h>
#include <vector>

#include "numbers.h"
#include "text.h"

// the names of an option family as its error message lists them: "a, b or c" (last: "or"),
// "a, b and/or c" (last: "and/or")
static std::string names_text(const char *const *names, u64 count, const char *last)
{
    std::string text;
    for (u64 i = 0; i < count; ++i)
        text += std::string(i == 0 ? "" : i + 1 == count ? std::string(" ") + last + " " : ", ") + names[i];
    return text;
}

// the value of `text` among the names of an option family (in the order of its enum), or an
// error naming the parameter and the allowed values (`also`: names the caller accepts before
// these, as "auto, ")
static u32 choose(const char *parameter, const char *text, const char *const *names, u64 count, const char *also)
{
    for (u64 i = 0; i < count; ++i)
    {
        if (strcmp(text, names[i]) == 0)
            return (u32)i;
    }
    fail("%s must be %s%s", parameter, also, names_text(names, count, "or").c_str());
    return {};
}

// the values of a list of names, in their order, or an error naming the parameter and its
// allowed values (an unknown name, or one given twice)
static std::vector<u32> choose_list(const char *parameter_text, const std::vector<std::string> *texts,
                                    const char *const *names, u64 count)
{
    const std::string parameter = parameter_text;
    std::vector<u32> list;
    for (const std::string &text : *texts)
    {
        u32 value = (u32)count;
        for (u64 i = 0; i < count; ++i)
        {
            if (text == names[i])
                value = (u32)i;
        }
        if (value == count)
        {
            fail("%s: %s is not one of %s", parameter.c_str(), text.c_str(),
                 names_text(names, count, "and/or").c_str());
            return {};
        }
        if (has(&list, value))
        {
            fail("%s: %s given more than once", parameter.c_str(), text.c_str());
            return {};
        }
        list.push_back(value);
    }
    return list;
}

// a number of a body state field, or an error naming it
static f64 body_state_number(const char *state_text, const char *field_text, const char *value_text)
{
    const std::string state = state_text;
    const std::string field = field_text;
    const std::string value = value_text;
    u64 used = 0;
    f64 number = 0.0;
    if (!read_number(value.c_str(), &number, &used))
        used = 0;
    if (used == 0 || used != value.size() || !isfinite(number))
    {
        fail("body_states: %s: %s must be a number, not %s", state.c_str(), field.c_str(), value.c_str());
        return {};
    }
    return number;
}

static bool body_state_unchanged(const BodyState *state)
{
    return isnan(state->exposed) && state->contact == 1.0 && isnan(state->silhouette) &&
           isnan(state->solar_absorptivity) && isnan(state->skin_resistance_s_m) && isnan(state->skin_wet_fraction);
}

static BodyState parse_body_state(const char *text_text)
{
    const std::string text = text_text;
    const std::vector<std::string> words = split_words(text_text);
    BodyState state = default_body_state();
    if (words.empty())
    {
        fail("body_states: a body state without a name");
        return {};
    }
    state.name = words[0];
    if (state.name.find('=') != std::string::npos)
    {
        fail("body_states: %s must start with the name of the state", text.c_str());
        return {};
    }
    for (u64 w = 1; w < words.size(); ++w)
    {
        const std::string &word = words[w];
        const u64 equals = word.find('=');
        if (equals == std::string::npos || equals == 0 || equals + 1 == word.size())
        {
            fail("body_states: %s: %s is not field=value", state.name.c_str(), word.c_str());
            return {};
        }
        const std::string field = word.substr(0, equals), value = word.substr(equals + 1);
        if (field == "exposed")
        {
            state.exposed = body_state_number(state.name.c_str(), field.c_str(), value.c_str());
            if (!(state.exposed > 0.0))
            {
                fail("body_states: %s: exposed must be positive", state.name.c_str());
                return {};
            }
        }
        else if (field == "contact")
        {
            state.contact = body_state_number(state.name.c_str(), field.c_str(), value.c_str());
            if (!(state.contact >= 0.0))
            {
                fail("body_states: %s: contact must be at least 0", state.name.c_str());
                return {};
            }
        }
        else if (field == "silhouette")
        {
            state.silhouette = body_state_number(state.name.c_str(), field.c_str(), value.c_str());
            if (!(state.silhouette > 0.0))
            {
                fail("body_states: %s: silhouette must be positive", state.name.c_str());
                return {};
            }
        }
        else if (field == "solar_absorptivity")
        {
            state.solar_absorptivity = body_state_number(state.name.c_str(), field.c_str(), value.c_str());
            if (!(state.solar_absorptivity >= 0.0 && state.solar_absorptivity <= 1.0))
            {
                fail("body_states: %s: solar_absorptivity must be between 0 and 1", state.name.c_str());
                return {};
            }
        }
        else if (field == "skin_resistance_s_m")
        {
            state.skin_resistance_s_m = body_state_number(state.name.c_str(), field.c_str(), value.c_str());
            if (!(state.skin_resistance_s_m >= 0.0))
            {
                fail("body_states: %s: skin_resistance_s_m must be at least 0", state.name.c_str());
                return {};
            }
        }
        else if (field == "skin_wet_fraction")
        {
            state.skin_wet_fraction = body_state_number(state.name.c_str(), field.c_str(), value.c_str());
            if (!(state.skin_wet_fraction >= 0.0 && state.skin_wet_fraction <= 1.0))
            {
                fail("body_states: %s: skin_wet_fraction must be between 0 and 1", state.name.c_str());
                return {};
            }
        }
        else if (field == "when")
        {
            for (const std::string &need : split_text(value.c_str(), '+'))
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
                    fail("body_states: %s: when must be hot, cold and/or dry joined by +, not %s", state.name.c_str(),
                         value.c_str());
                    return {};
                }
            }
        }
        else
        {
            fail("body_states: %s: %s is not one of exposed, contact, silhouette, solar_absorptivity, "
                 "skin_resistance_s_m, skin_wet_fraction and when",
                 state.name.c_str(), field.c_str());
            return {};
        }
    }
    return state;
}

static ModelOptions resolve_options(const Parameters *p)
{
    ModelOptions o = {};
    o.shape = (Shape)choose("shape", p->shape.c_str(), shape_names, Shape_count, "");
    o.shape_solid = (ShapeSolid)choose("shape_solid", p->shape_solid.c_str(), shape_solid_names, ShapeSolid_count, "");
    o.conduction = (Conduction)choose("conduction", p->conduction.c_str(), conduction_names, Conduction_count, "");
    o.convection = (Convection)choose("convection", p->convection.c_str(), convection_names, Convection_count, "");
    o.thermal_layers = (ThermalLayers)choose("thermal_layers", p->thermal_layers.c_str(), thermal_layers_names,
                                             ThermalLayers_count, "");
    o.appendages = (Appendages)choose("appendages", p->appendages.c_str(), appendages_names, Appendages_count, "");
    o.skin_regions =
        (SkinRegions)choose("skin_regions", p->skin_regions.c_str(), skin_regions_names, SkinRegions_count, "");
    o.turbulence = (Turbulence)choose("turbulence", p->turbulence.c_str(), turbulence_names, Turbulence_count, "");
    o.sky_radiation =
        (SkyRadiation)choose("sky_radiation", p->sky_radiation.c_str(), sky_radiation_names, SkyRadiation_count, "");
    if (o.thermal_layers == ThermalLayers_core_shell &&
        !(p->shell_mass_fraction > 0.0 && p->shell_position > 0.0 && p->shell_position < 1.0))
    {
        fail("thermal_layers = core_shell needs shell_mass_fraction > 0 and 0 < shell_position < 1");
        return {};
    }
    if (o.appendages == Appendages_limbs && !(p->appendage_area_fraction > 0.0 && p->appendage_area_fraction < 1.0 &&
                                              p->appendage_mass_fraction > 0.0 && p->appendage_diameter_m > 0.0))
    {
        fail("appendages = limbs needs 0 < appendage_area_fraction < 1, appendage_mass_fraction > 0 and "
             "appendage_diameter_m > 0");
        return {};
    }
    const f64 inner_fraction = (o.thermal_layers == ThermalLayers_core_shell ? p->shell_mass_fraction : 0.0) +
                               (o.appendages == Appendages_limbs ? p->appendage_mass_fraction : 0.0);
    if (!(inner_fraction < 1.0))
    {
        fail("shell_mass_fraction and appendage_mass_fraction must leave mass to the core (sum < 1)");
        return {};
    }
    if (p->blood_flow_heating_g_kg_s < 0.0 || p->blood_flow_cooling_g_kg_s < 0.0 ||
        p->blood_flow_appendage_heating_g_kg_s < 0.0 || p->blood_flow_appendage_cooling_g_kg_s < 0.0 ||
        p->appendage_tissue_conductance_W_K < 0.0)
    {
        fail("blood flows and appendage_tissue_conductance_W_K must not be negative");
        return {};
    }
    if (o.turbulence == Turbulence_kowalski_mitchell && !(p->height_above_ground_m > 0.0))
    {
        fail("turbulence = kowalski_mitchell needs height_above_ground_m > 0");
        return {};
    }
    if (!(p->exhaled_temperature_fraction >= 0.0 && p->exhaled_temperature_fraction <= 1.0))
    {
        fail("exhaled_temperature_fraction must be between 0 and 1");
        return {};
    }
    o.orientation =
        (Orientation)choose("orientation", p->orientation.c_str(), orientation_names, Orientation_count, "");
    o.silhouette = (Silhouette)choose("silhouette", p->silhouette.c_str(), silhouette_names, Silhouette_count, "");
    o.skin_humidity =
        (SkinHumidity)choose("skin_humidity", p->skin_humidity.c_str(), skin_humidity_names, SkinHumidity_count, "");
    o.skin_below_zero = (SkinBelowZero)choose("skin_below_zero", p->skin_below_zero.c_str(), skin_below_zero_names,
                                              SkinBelowZero_count, "");
    o.water_potential = (WaterPotential)choose("water_potential", p->water_potential.c_str(), water_potential_names,
                                               WaterPotential_count, "");
    o.soil_hydraulics = (SoilHydraulicsModel)choose("soil_hydraulics", p->soil_hydraulics.c_str(),
                                                    soil_hydraulics_model_names, SoilHydraulicsModel_count, "");
    o.uptake_radius =
        (UptakeRadius)choose("uptake_radius", p->uptake_radius.c_str(), uptake_radius_names, UptakeRadius_count, "");
    o.regulation_priority = (RegulationPriority)choose("regulation_priority", p->regulation_priority.c_str(),
                                                       regulation_priority_names, RegulationPriority_count, "");
    o.retreat_ground = choose_list("retreat_ground", &p->retreat_ground, retreat_ground_names, RetreatGround_count);
    if (o.retreat_ground.empty())
    {
        fail("retreat_ground must name a ground: open and/or shaded");
        return {};
    }
    // "auto": the metabolic heat of the energy budget when it runs, else the allometry
    o.metabolism = p->metabolism == "auto" ? (p->deb ? Metabolism_deb : Metabolism_allometric)
                                           : (Metabolism)choose("metabolism", p->metabolism.c_str(), metabolism_names,
                                                                Metabolism_count, "auto, ");
    if (o.metabolism == Metabolism_deb && !p->deb)
    {
        fail("metabolism = deb needs the energy budget (deb = std or romoli)");
        return {};
    }
    if (o.metabolism == Metabolism_allometric && p->deb)
    {
        fail("with the energy budget the metabolic heat is that of the budget: metabolism = auto, deb or none");
        return {};
    }
    o.behaviour_active = (BehaviourActive)choose("behaviour_active", p->behaviour_active.c_str(),
                                                 behaviour_active_names, BehaviourActive_count, "");
    o.behaviour_shelter = (BehaviourShelter)choose("behaviour_shelter", p->behaviour_shelter.c_str(),
                                                   behaviour_shelter_names, BehaviourShelter_count, "");
    o.refuges = choose_list("refuges", &p->refuges, refuge_names, Refuge_count);
    o.active_periods = choose_list("active_periods", &p->active_periods, active_period_names, ActivePeriod_count);
    o.foraging_places = choose_list("foraging_places", &p->foraging_places, place_kind_names, PlaceKind_count);
    o.spawning_places = choose_list("spawning_places", &p->spawning_places, place_kind_names, PlaceKind_count);
    o.active_places = choose_list("active_places", &p->active_places, active_place_names, ActivePlace_count);
    o.water_light = (WaterLight)choose("water_light", p->water_light.c_str(), water_light_names, WaterLight_count, "");
    if (o.water_light == WaterLight_attenuated &&
        !(p->water_light_attenuation_per_m >= 0.0 && isfinite(p->water_light_attenuation_per_m)))
    {
        fail("water_light = attenuated needs water_light_attenuation_per_m (K_d, 1/m, at least 0)");
        return {};
    }
    o.water_properties = (WaterProperties)choose("water_properties", p->water_properties.c_str(),
                                                 water_properties_names, WaterProperties_count, "");
    o.solver =
        (IntegrationMethod)choose("solver", p->solver.c_str(), integration_method_names, IntegrationMethod_count, "");
    o.on_dry_pond = (OnDryPond)choose("on_dry_pond", p->on_dry_pond.c_str(), on_dry_pond_names, OnDryPond_count, "");
    o.drinking = (Drinking)choose("drinking", p->drinking.c_str(), drinking_names, Drinking_count, "");
    o.wet_ground = (WetGround)choose("wet_ground", p->wet_ground.c_str(), wet_ground_names, WetGround_count, "");
    o.drinking_water = choose_list("drinking_water", &p->drinking_water, drinking_water_names, DrinkingWater_count);
    if (o.drinking != Drinking_none && !(p->drinking_rate > 0.0))
    {
        fail("drinking_rate must be positive");
        return {};
    }

    // the body states: usual, those of the parameter, and pressed (the contact x 1.2 of
    // NicheMapR's thermoregulation) unless the parameter defines it
    BodyState usual = default_body_state();
    usual.name = "usual";
    o.body_states.push_back(usual);
    for (const std::string &text : p->body_states)
    {
        const BodyState state = parse_body_state(text.c_str());
        if (state.name == "usual")
        {
            fail("body_states: usual is the body without changes, and cannot be defined");
            return {};
        }
        for (const BodyState &other : o.body_states)
        {
            if (other.name == state.name)
            {
                fail("body_states: %s is defined twice", state.name.c_str());
                return {};
            }
        }
        o.body_states.push_back(state);
    }
    o.pressed_state = o.body_states.size();
    for (u64 i = 0; i < o.body_states.size(); ++i)
    {
        if (o.body_states[i].name == "pressed")
            o.pressed_state = i;
    }
    if (o.pressed_state == o.body_states.size())
    {
        BodyState pressed = default_body_state();
        pressed.name = "pressed";
        pressed.contact = 1.2;
        o.body_states.push_back(pressed);
    }
    o.body_state = o.body_states.size();
    std::string names;
    for (u64 i = 0; i < o.body_states.size(); ++i)
    {
        if (o.body_states[i].name == p->body_state)
            o.body_state = i;
        names += (i ? ", " : "") + o.body_states[i].name;
    }
    if (o.body_state == o.body_states.size())
    {
        fail("body_state: %s is not one of the body states (%s)", p->body_state.c_str(), names.c_str());
        return {};
    }
    // a choice that failed above left a zero value and its message: the options as a whole
    // are then the zero stub
    if (failed())
        return {};
    return o;
}
