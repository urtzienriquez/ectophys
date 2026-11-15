#include "options.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <assert.h>
#include <stdio.h>
#include <string.h>

#include "../base/arena.h"
#include "../base/numbers.h"
#include "../base/text.h"
#include "../deb/energy_budget.h"
#include "../deb/reproduction.h"

static u32 choose_option(const char *parameter, const char *text, const char *const *names, u64 count, const char *also)
{
    for (u64 i = 0; i < count; ++i)
    {
        if (same_text(text, names[i]))
        {
            return (u32)i;
        }
    }
    fail("%s must be %s%s", parameter, also, names_text(names, count, "or").chars);
    return {};
}

// fails on an unknown name or one given twice
static OptionList choose_list(const char *parameter, const TextList *given, const char *const *names, u64 count)
{
    assert(count <= max_option_values);
    OptionList list = {};
    for (u64 text_index = 0; text_index < given->count; ++text_index)
    {
        const char *text = given->texts[text_index];
        u32 value = (u32)count;
        for (u64 i = 0; i < count; ++i)
        {
            if (same_text(text, names[i]))
            {
                value = (u32)i;
            }
        }
        if (value == count)
        {
            fail("%s: %s is not one of %s", parameter, text, names_text(names, count, "and/or").chars);
            return {};
        }
        if (has_option(&list, value))
        {
            fail("%s: %s given more than once", parameter, text);
            return {};
        }
        list.values[list.count++] = value; // each value once: room for all
    }
    return list;
}

static f64 body_state_number(const char *state, const char *field, const char *value)
{
    f64 number = 0.0;
    if (!read_decimal(value, false, &number))
    {
        fail("body_states: %s: %s must be a number, not %s", state, field, value);
        return {};
    }
    return number;
}

static bool body_state_unchanged(const BodyState *state)
{
    return isnan(state->exposed) && state->contact == 1.0 && isnan(state->silhouette) &&
           isnan(state->solar_absorptivity) && isnan(state->skin_resistance_s_m) && isnan(state->skin_wet_fraction);
}

static BodyState parse_body_state(const char *text)
{
    // the words, in place (a name and at most a field=value of each field of BodyState)
    char words[8][128];
    u64 word_count = 0;
    for (const char *at = text; *at;)
    {
        while (is_space(*at))
        {
            ++at;
        }
        if (!*at)
        {
            break;
        }
        const char *start = at;
        while (*at && !is_space(*at))
        {
            ++at;
        }
        const u64 length = (u64)(at - start);
        if (word_count == array_count(words) || length >= sizeof(words[0]))
        {
            fail("body_states: too many or too long words in %s", text);
            return {};
        }
        memcpy(words[word_count], start, length);
        words[word_count++][length] = 0;
    }
    BodyState state = default_body_state();
    if (word_count == 0)
    {
        fail("body_states: a body state without a name");
        return {};
    }
    if (!copy_name(state.name, max_name_size, words[0]))
    {
        fail("body_states: the name of %s is longer than %d characters", text, (s32)max_name_size - 1);
        return {};
    }
    if (strchr(state.name, '='))
    {
        fail("body_states: %s must start with the name of the state", text);
        return {};
    }
    for (u64 word_index = 1; word_index < word_count; ++word_index)
    {
        char *word = words[word_index];
        const char *equals = strchr(word, '=');
        if (!equals || equals == word || equals[1] == 0)
        {
            fail("body_states: %s: %s is not field=value", state.name, word);
            return {};
        }
        const char *field = word, *value = equals + 1;
        word[equals - word] = 0; // the field ends at the =
        if (same_text(field, "exposed"))
        {
            state.exposed = body_state_number(state.name, field, value);
            if (!(state.exposed > 0.0))
            {
                fail("body_states: %s: exposed must be positive", state.name);
                return {};
            }
        }
        else if (same_text(field, "contact"))
        {
            state.contact = body_state_number(state.name, field, value);
            if (!(state.contact >= 0.0))
            {
                fail("body_states: %s: contact must be at least 0", state.name);
                return {};
            }
        }
        else if (same_text(field, "silhouette"))
        {
            state.silhouette = body_state_number(state.name, field, value);
            if (!(state.silhouette > 0.0))
            {
                fail("body_states: %s: silhouette must be positive", state.name);
                return {};
            }
        }
        else if (same_text(field, "solar_absorptivity"))
        {
            state.solar_absorptivity = body_state_number(state.name, field, value);
            if (!(state.solar_absorptivity >= 0.0 && state.solar_absorptivity <= 1.0))
            {
                fail("body_states: %s: solar_absorptivity must be between 0 and 1", state.name);
                return {};
            }
        }
        else if (same_text(field, "skin_resistance_s_m"))
        {
            state.skin_resistance_s_m = body_state_number(state.name, field, value);
            if (!(state.skin_resistance_s_m >= 0.0))
            {
                fail("body_states: %s: skin_resistance_s_m must be at least 0", state.name);
                return {};
            }
        }
        else if (same_text(field, "skin_wet_fraction"))
        {
            state.skin_wet_fraction = body_state_number(state.name, field, value);
            if (!(state.skin_wet_fraction >= 0.0 && state.skin_wet_fraction <= 1.0))
            {
                fail("body_states: %s: skin_wet_fraction must be between 0 and 1", state.name);
                return {};
            }
        }
        else if (same_text(field, "when"))
        {
            // the needs joined by +, split in place in the word
            for (char *need = word + (value - word); need;)
            {
                char *plus = strchr(need, '+');
                if (plus)
                {
                    *plus = 0;
                }
                if (same_text(need, "hot"))
                {
                    state.when_hot = true;
                }
                else if (same_text(need, "cold"))
                {
                    state.when_cold = true;
                }
                else if (same_text(need, "dry"))
                {
                    state.when_dry = true;
                }
                else
                {
                    fail("body_states: %s: when must be hot, cold and/or dry joined by +, not %s", state.name, need);
                    return {};
                }
                need = plus ? plus + 1 : 0;
            }
        }
        else
        {
            fail("body_states: %s: %s is not one of exposed, contact, silhouette, solar_absorptivity, "
                 "skin_resistance_s_m, skin_wet_fraction and when",
                 state.name, field);
            return {};
        }
    }
    return state;
}

static ModelOptions resolve_options(const Parameters *pars)
{
    ModelOptions opts = {};
    opts.shape = (Shape)choose_option("shape", pars->shape, shape_names, Shape_count, "");
    opts.shape_solid =
        (ShapeSolid)choose_option("shape_solid", pars->shape_solid, shape_solid_names, ShapeSolid_count, "");
    opts.conduction = (Conduction)choose_option("conduction", pars->conduction, conduction_names, Conduction_count, "");
    opts.convection = (Convection)choose_option("convection", pars->convection, convection_names, Convection_count, "");
    opts.thermal_layers = (ThermalLayers)choose_option("thermal_layers", pars->thermal_layers, thermal_layers_names,
                                                       ThermalLayers_count, "");
    opts.appendages = (Appendages)choose_option("appendages", pars->appendages, appendages_names, Appendages_count, "");
    opts.skin_regions =
        (SkinRegions)choose_option("skin_regions", pars->skin_regions, skin_regions_names, SkinRegions_count, "");
    opts.turbulence = (Turbulence)choose_option("turbulence", pars->turbulence, turbulence_names, Turbulence_count, "");
    opts.sky_radiation =
        (SkyRadiation)choose_option("sky_radiation", pars->sky_radiation, sky_radiation_names, SkyRadiation_count, "");
    if (opts.thermal_layers == ThermalLayers_core_shell &&
        !(pars->shell_mass_fraction > 0.0 && pars->shell_position > 0.0 && pars->shell_position < 1.0))
    {
        fail("thermal_layers = core_shell needs shell_mass_fraction > 0 and 0 < shell_position < 1");
        return {};
    }
    if (opts.appendages == Appendages_limbs &&
        !(pars->appendage_area_fraction > 0.0 && pars->appendage_area_fraction < 1.0 &&
          pars->appendage_mass_fraction > 0.0 && pars->appendage_diameter_m > 0.0))
    {
        fail("appendages = limbs needs 0 < appendage_area_fraction < 1, appendage_mass_fraction > 0 and "
             "appendage_diameter_m > 0");
        return {};
    }
    const f64 non_core_fraction = (opts.thermal_layers == ThermalLayers_core_shell ? pars->shell_mass_fraction : 0.0) +
                                  (opts.appendages == Appendages_limbs ? pars->appendage_mass_fraction : 0.0);
    if (!(non_core_fraction < 1.0))
    {
        fail("shell_mass_fraction and appendage_mass_fraction must leave mass to the core (sum < 1)");
        return {};
    }
    if (pars->blood_flow_heating_g_kg_s < 0.0 || pars->blood_flow_cooling_g_kg_s < 0.0 ||
        pars->blood_flow_appendage_heating_g_kg_s < 0.0 || pars->blood_flow_appendage_cooling_g_kg_s < 0.0 ||
        pars->appendage_tissue_conductance_W_K < 0.0)
    {
        fail("blood flows and appendage_tissue_conductance_W_K must not be negative");
        return {};
    }
    if (opts.turbulence == Turbulence_kowalski_mitchell && !(pars->height_above_ground_m > 0.0))
    {
        fail("turbulence = kowalski_mitchell needs height_above_ground_m > 0");
        return {};
    }
    if (!(pars->exhaled_temperature_fraction >= 0.0 && pars->exhaled_temperature_fraction <= 1.0))
    {
        fail("exhaled_temperature_fraction must be between 0 and 1");
        return {};
    }
    opts.orientation =
        (Orientation)choose_option("orientation", pars->orientation, orientation_names, Orientation_count, "");
    opts.silhouette = (Silhouette)choose_option("silhouette", pars->silhouette, silhouette_names, Silhouette_count, "");
    opts.skin_humidity =
        (SkinHumidity)choose_option("skin_humidity", pars->skin_humidity, skin_humidity_names, SkinHumidity_count, "");
    opts.skin_below_zero = (SkinBelowZero)choose_option("skin_below_zero", pars->skin_below_zero, skin_below_zero_names,
                                                        SkinBelowZero_count, "");
    opts.water_potential = (WaterPotential)choose_option("water_potential", pars->water_potential,
                                                         water_potential_names, WaterPotential_count, "");
    opts.soil_hydraulics = (SoilHydraulics)choose_option("soil_hydraulics", pars->soil_hydraulics,
                                                         soil_hydraulics_names, SoilHydraulics_count, "");
    opts.uptake_radius =
        (UptakeRadius)choose_option("uptake_radius", pars->uptake_radius, uptake_radius_names, UptakeRadius_count, "");
    opts.regulation_priority = (RegulationPriority)choose_option(
        "regulation_priority", pars->regulation_priority, regulation_priority_names, RegulationPriority_count, "");
    opts.retreat_ground =
        choose_list("retreat_ground", &pars->retreat_ground, retreat_ground_names, RetreatGround_count);
    if (opts.retreat_ground.count == 0)
    {
        fail("retreat_ground must name a ground: open and/or shaded");
        return {};
    }
    // "auto": deb with the energy budget, else allometric
    opts.metabolism =
        same_text(pars->metabolism, "auto")
            ? (pars->deb ? Metabolism_deb : Metabolism_allometric)
            : (Metabolism)choose_option("metabolism", pars->metabolism, metabolism_names, Metabolism_count, "auto, ");
    if (opts.metabolism == Metabolism_deb && !pars->deb)
    {
        fail("metabolism = deb needs the energy budget (deb = std or romoli)");
        return {};
    }
    if (opts.metabolism == Metabolism_allometric && pars->deb)
    {
        fail("with the energy budget the metabolic heat is that of the budget: metabolism = auto, deb or none");
        return {};
    }
    if (!pars->deb) // the budget's choices are checked without it too: a misspelling is not ignored
    {
        choose_option("deb_start", pars->deb_start, deb_start_names, DebStart_count, "");
        choose_option("deb_ageing_death", pars->deb_ageing_death, ageing_death_names, AgeingDeath_count, "");
        choose_option("deb_c_T", pars->deb_c_T, temperature_correction_names, TemperatureCorrection_count, "");
        choose_option("deb_batch", pars->deb_batch, batch_rule_names, BatchRule_count, "");
        choose_option("deb_batch_size", pars->deb_batch_size, batch_size_names, BatchSize_count, "");
        choose_option("deb_lambda_change", pars->deb_lambda_change, lambda_change_names, LambdaChange_count, "");
        choose_option("deb_reproduction_mode", pars->deb_reproduction_mode, reproduction_mode_names,
                      ReproductionMode_count, "");
        choose_option("deb_reproduction", pars->deb_reproduction, deb_reproduction_names, DebReproduction_count, "");
        find_cue_kind("deb_breeding_start", pars->deb_breeding_start, true);
        find_cue_kind("deb_breeding_end", pars->deb_breeding_end, false);
        if (failed())
        {
            return {};
        }
    }
    opts.behaviour_active = (BehaviourActive)choose_option("behaviour_active", pars->behaviour_active,
                                                           behaviour_active_names, BehaviourActive_count, "");
    opts.behaviour_shelter = (BehaviourShelter)choose_option("behaviour_shelter", pars->behaviour_shelter,
                                                             behaviour_shelter_names, BehaviourShelter_count, "");
    opts.refuges = choose_list("refuges", &pars->refuges, refuge_names, Refuge_count);
    opts.active_periods = choose_list("active_periods", &pars->active_periods, active_period_names, ActivePeriod_count);
    opts.foraging_places =
        choose_list("foraging_places", &pars->foraging_places, microhabitat_kind_names, MicrohabitatKind_count);
    opts.spawning_places =
        choose_list("spawning_places", &pars->spawning_places, microhabitat_kind_names, MicrohabitatKind_count);
    opts.active_places = choose_list("active_places", &pars->active_places, active_place_names, ActivePlace_count);
    opts.water_light =
        (WaterLight)choose_option("water_light", pars->water_light, water_light_names, WaterLight_count, "");
    if (opts.water_light == WaterLight_attenuated &&
        !(pars->water_light_attenuation_per_m >= 0.0 && isfinite(pars->water_light_attenuation_per_m)))
    {
        fail("water_light = attenuated needs water_light_attenuation_per_m (K_d, 1/m, at least 0)");
        return {};
    }
    opts.water_properties = (WaterProperties)choose_option("water_properties", pars->water_properties,
                                                           water_properties_names, WaterProperties_count, "");
    opts.solver =
        (IntegrationMethod)choose_option("solver", pars->solver, integration_method_names, IntegrationMethod_count, "");
    opts.on_dry_pond =
        (OnDryPond)choose_option("on_dry_pond", pars->on_dry_pond, on_dry_pond_names, OnDryPond_count, "");
    opts.drinking = (Drinking)choose_option("drinking", pars->drinking, drinking_names, Drinking_count, "");
    opts.wet_ground = (WetGround)choose_option("wet_ground", pars->wet_ground, wet_ground_names, WetGround_count, "");
    opts.drinking_water =
        choose_list("drinking_water", &pars->drinking_water, drinking_water_names, DrinkingWater_count);
    // the parameters that must be positive, each written once: its value and its name come from
    // the one list, so they cannot get out of step
#define POSITIVE_PARAMETERS(X)                                                                                         \
    X(standard_mass_g)                                                                                                 \
    X(specific_heat_J_kg_K)                                                                                            \
    X(substrate_depth_m) X(oxygen_extraction_percent) X(tissue_conductivity_W_m_K) X(body_density_kg_m3)
#define POSITIVE_VALUE(name) pars->name,
#define POSITIVE_NAME(name) #name,
    const f64 positive_values[] = {POSITIVE_PARAMETERS(POSITIVE_VALUE)};
    const char *const positive_names[] = {POSITIVE_PARAMETERS(POSITIVE_NAME)};
#undef POSITIVE_PARAMETERS
#undef POSITIVE_VALUE
#undef POSITIVE_NAME
    for (u64 i = 0; i < array_count(positive_values); ++i)
    {
        if (!(positive_values[i] > 0.0))
        {
            fail("%s must be positive: %g", positive_names[i], positive_values[i]);
            return {};
        }
    }
    // and those that are fractions, 0 to 1
    // clang-format would wrap the list
    // clang-format off
#define FRACTION_PARAMETERS(X)                                                                                         \
    X(solar_absorptivity) X(longwave_absorptivity) X(longwave_emissivity) X(ground_emissivity) X(view_factor)          \
    X(skin_wet_fraction) X(eyes_area_fraction) X(submerged_fraction) X(water_depth_fraction)
    // clang-format on
#define FRACTION_VALUE(name) pars->name,
#define FRACTION_NAME(name) #name,
    const f64 fraction_values[] = {FRACTION_PARAMETERS(FRACTION_VALUE)};
    const char *const fraction_names[] = {FRACTION_PARAMETERS(FRACTION_NAME)};
#undef FRACTION_PARAMETERS
#undef FRACTION_VALUE
#undef FRACTION_NAME
    for (u64 i = 0; i < array_count(fraction_values); ++i)
    {
        if (!(fraction_values[i] >= 0.0 && fraction_values[i] <= 1.0))
        {
            fail("%s must be between 0 and 1: %g", fraction_names[i], fraction_values[i]);
            return {};
        }
    }
    if (!(pars->hydration_initial > 0.0 && pars->hydration_initial <= 1.0))
    {
        fail("hydration_initial must be above 0 and at most 1: %g", pars->hydration_initial);
        return {};
    }
    if (!(pars->shade_percent >= 0.0 && pars->shade_percent <= 100.0))
    {
        fail("shade_percent must be between 0 and 100: %g", pars->shade_percent);
        return {};
    }
    // the values of a microclimate (R moves them there from a micro output): given elsewhere,
    // they would be ignored
    static const Parameters defaults = default_parameters();
    const char *microclimate_value = pars->solar_diffuse_fraction != defaults.solar_diffuse_fraction
                                         ? "solar_diffuse_fraction"
                                     : pars->temperature_water_profile_C.count > 0 ? "temperature_water_profile_C"
                                     : pars->water_depth_cm.count > 0              ? "water_depth_cm"
                                     : pars->water_ice_m.count > 0                 ? "water_ice_m"
                                                                                   : 0;
    if (microclimate_value)
    {
        fail("%s is a value of the microclimate: give it with the microclimate (R: a micro output and its pond; "
             "Julia: the microclimate's Dict; the command line: the folder's files)",
             microclimate_value);
        return {};
    }
    // the food density of each kind of place: -1 (that of deb_X) or a density
    for (u64 kind = 0; kind < MicrohabitatKind_count; ++kind)
    {
        const f64 food = pars->*deb_X_of_kind[kind];
        if (!(food == -1.0 || food >= 0.0))
        {
            fail("%s must be at least 0 (inf = unlimited), or -1 for deb_X: %g", deb_X_names[kind], food);
            return {};
        }
    }
    if (!(pars->hydration_lethal >= 0.0 && pars->hydration_lethal < 1.0))
    {
        fail("hydration_lethal must be at least 0 and below 1");
        return {};
    }
    if (opts.drinking != Drinking_none && !(pars->drinking_rate_per_h > 0.0))
    {
        fail("drinking_rate_per_h must be positive");
        return {};
    }

    // usual, those of body_states, and pressed (contact x 1.2, NicheMapR) unless defined
    BodyState usual = default_body_state();
    copy_name(usual.name, max_name_size, "usual");
    opts.body_states[opts.body_state_count++] = usual;
    for (u64 text_index = 0; text_index < pars->body_states.count; ++text_index)
    {
        const char *text = pars->body_states.texts[text_index];
        const BodyState state = parse_body_state(text);
        if (same_text(state.name, "usual"))
        {
            fail("body_states: usual is the body without changes, and cannot be defined");
            return {};
        }
        for (u64 other_index = 0; other_index < opts.body_state_count; ++other_index)
        {
            const BodyState *other = &opts.body_states[other_index];
            if (same_text(other->name, state.name))
            {
                fail("body_states: %s is defined twice", state.name);
                return {};
            }
        }
        // room for usual, the states given and pressed
        if (opts.body_state_count + 1 >= array_count(opts.body_states))
        {
            fail("body_states: at most %d states", (s32)array_count(opts.body_states) - 2);
            return {};
        }
        opts.body_states[opts.body_state_count++] = state;
    }
    opts.pressed_body_state = opts.body_state_count;
    for (u64 i = 0; i < opts.body_state_count; ++i)
    {
        if (same_text(opts.body_states[i].name, "pressed"))
        {
            opts.pressed_body_state = i;
        }
    }
    if (opts.pressed_body_state == opts.body_state_count)
    {
        BodyState pressed = default_body_state();
        copy_name(pressed.name, max_name_size, "pressed");
        pressed.contact = 1.2;
        opts.body_states[opts.body_state_count++] = pressed;
    }
    opts.body_state = opts.body_state_count;
    LongText names = {};
    u64 used = 0;
    for (u64 i = 0; i < opts.body_state_count; ++i)
    {
        if (same_text(opts.body_states[i].name, pars->body_state))
        {
            opts.body_state = i;
        }
        if (used < sizeof(names.chars))
        {
            used += (u64)maximum(snprintf(names.chars + used, sizeof(names.chars) - used, "%s%s", i ? ", " : "",
                                          opts.body_states[i].name),
                                 0);
        }
    }
    if (opts.body_state == opts.body_state_count)
    {
        fail("body_state: %s is not one of the body states (%s)", pars->body_state, names.chars);
        return {};
    }
    // a failed choice above left a zero value: return the zero stub
    if (failed())
    {
        return {};
    }
    return opts;
}
