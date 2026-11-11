#include "options.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

#include "../base/numbers.h"
#include "../base/text.h"
#include "../deb/energy_budget.h"

static u32 choose(const char *parameter, const char *text, const char *const *names, u64 count, const char *also)
{
    for (u64 i = 0; i < count; ++i)
    {
        if (strcmp(text, names[i]) == 0)
            return (u32)i;
    }
    fail("%s must be %s%s", parameter, also, names_text(names, count, "or").chars);
    return {};
}

// fails on an unknown name or one given twice
static OptionList choose_list(const char *parameter, const TextList *texts, const char *const *names, u64 count)
{
    assert(count <= option_list_most);
    OptionList list = {};
    for (u64 text_index = 0; text_index < texts->count; ++text_index)
    {
        const char *text = texts->texts[text_index];
        u32 value = (u32)count;
        for (u64 i = 0; i < count; ++i)
        {
            if (same_text(text, names[i]))
                value = (u32)i;
        }
        if (value == count)
        {
            fail("%s: %s is not one of %s", parameter, text, names_text(names, count, "and/or").chars);
            return {};
        }
        if (has(&list, value))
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
    u64 used = 0;
    f64 number = 0.0;
    if (!read_number(value, &number, &used))
        used = 0;
    if (used == 0 || used != strlen(value) || !isfinite(number))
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

static BodyState parse_body_state_in(const char *text, Arena *arena)
{
    const TextList words = split_words(arena, text);
    BodyState state = default_body_state();
    if (words.count == 0)
    {
        fail("body_states: a body state without a name");
        return {};
    }
    if (!copy_name(state.name, name_size, words.texts[0]))
    {
        fail("body_states: the name of %s is longer than %d characters", text, (s32)name_size - 1);
        return {};
    }
    if (strchr(state.name, '='))
    {
        fail("body_states: %s must start with the name of the state", text);
        return {};
    }
    for (u64 w = 1; w < words.count; ++w)
    {
        const char *word = words.texts[w];
        const char *equals = strchr(word, '=');
        if (!equals || equals == word || equals[1] == 0)
        {
            fail("body_states: %s: %s is not field=value", state.name, word);
            return {};
        }
        const char *field = copy_part(arena, word, (u64)(equals - word)), *value = equals + 1;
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
            const TextList needs = split_text(arena, value, '+');
            for (u64 need_index = 0; need_index < needs.count; ++need_index)
            {
                const char *need = needs.texts[need_index];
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
                    fail("body_states: %s: when must be hot, cold and/or dry joined by +, not %s", state.name, value);
                    return {};
                }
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
static BodyState parse_body_state(const char *text)
{
    Arena arena = {}; // the words, while the text is read
    const BodyState state = parse_body_state_in(text, &arena);
    free_arena(&arena);
    return state;
}

// a breeding cue among those allowed (its name only)
static void cue_name(const char *parameter, const char *name, const CueKind *allowed, u64 count)
{
    const char *names[CueKind_count];
    for (u64 i = 0; i < count; ++i)
    {
        if (same_text(name, cue_kind_names[allowed[i]]))
            return;
        names[i] = cue_kind_names[allowed[i]];
    }
    fail("%s must be %s", parameter, names_text(names, count, "or").chars);
}

static ModelOptions resolve_options(const Parameters *p)
{
    ModelOptions o = {};
    o.shape = (Shape)choose("shape", p->shape, shape_names, Shape_count, "");
    o.shape_solid = (ShapeSolid)choose("shape_solid", p->shape_solid, shape_solid_names, ShapeSolid_count, "");
    o.conduction = (Conduction)choose("conduction", p->conduction, conduction_names, Conduction_count, "");
    o.convection = (Convection)choose("convection", p->convection, convection_names, Convection_count, "");
    o.thermal_layers =
        (ThermalLayers)choose("thermal_layers", p->thermal_layers, thermal_layers_names, ThermalLayers_count, "");
    o.appendages = (Appendages)choose("appendages", p->appendages, appendages_names, Appendages_count, "");
    o.skin_regions = (SkinRegions)choose("skin_regions", p->skin_regions, skin_regions_names, SkinRegions_count, "");
    o.turbulence = (Turbulence)choose("turbulence", p->turbulence, turbulence_names, Turbulence_count, "");
    o.sky_radiation =
        (SkyRadiation)choose("sky_radiation", p->sky_radiation, sky_radiation_names, SkyRadiation_count, "");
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
    o.orientation = (Orientation)choose("orientation", p->orientation, orientation_names, Orientation_count, "");
    o.silhouette = (Silhouette)choose("silhouette", p->silhouette, silhouette_names, Silhouette_count, "");
    o.skin_humidity =
        (SkinHumidity)choose("skin_humidity", p->skin_humidity, skin_humidity_names, SkinHumidity_count, "");
    o.skin_below_zero =
        (SkinBelowZero)choose("skin_below_zero", p->skin_below_zero, skin_below_zero_names, SkinBelowZero_count, "");
    o.water_potential =
        (WaterPotential)choose("water_potential", p->water_potential, water_potential_names, WaterPotential_count, "");
    o.soil_hydraulics =
        (SoilHydraulics)choose("soil_hydraulics", p->soil_hydraulics, soil_hydraulics_names, SoilHydraulics_count, "");
    o.uptake_radius =
        (UptakeRadius)choose("uptake_radius", p->uptake_radius, uptake_radius_names, UptakeRadius_count, "");
    o.regulation_priority = (RegulationPriority)choose("regulation_priority", p->regulation_priority,
                                                       regulation_priority_names, RegulationPriority_count, "");
    o.retreat_ground = choose_list("retreat_ground", &p->retreat_ground, retreat_ground_names, RetreatGround_count);
    if (o.retreat_ground.count == 0)
    {
        fail("retreat_ground must name a ground: open and/or shaded");
        return {};
    }
    // "auto": deb with the energy budget, else allometric
    o.metabolism = same_text(p->metabolism, "auto")
                       ? (p->deb ? Metabolism_deb : Metabolism_allometric)
                       : (Metabolism)choose("metabolism", p->metabolism, metabolism_names, Metabolism_count, "auto, ");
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
    if (!p->deb) // the budget's choices are checked without it too: a misspelling is not ignored
    {
        choose("deb_start", p->deb_start, deb_start_names, DebStart_count, "");
        choose("deb_ageing_death", p->deb_ageing_death, ageing_death_names, AgeingDeath_count, "");
        choose("deb_c_T", p->deb_c_T, temperature_correction_names, TemperatureCorrection_count, "");
        choose("deb_batch", p->deb_batch, batch_rule_names, BatchRule_count, "");
        choose("deb_batch_size", p->deb_batch_size, batch_size_names, BatchSize_count, "");
        choose("deb_lambda_change", p->deb_lambda_change, lambda_change_names, LambdaChange_count, "");
        choose("deb_reproduction_mode", p->deb_reproduction_mode, reproduction_mode_names, ReproductionMode_count, "");
        choose("deb_reproduction", p->deb_reproduction, deb_release_names, DebRelease_count, "");
        cue_name("deb_breeding_start", p->deb_breeding_start, start_cues, array_count(start_cues));
        cue_name("deb_breeding_end", p->deb_breeding_end, end_cues, array_count(end_cues));
        if (failed())
            return {};
    }
    o.behaviour_active = (BehaviourActive)choose("behaviour_active", p->behaviour_active, behaviour_active_names,
                                                 BehaviourActive_count, "");
    o.behaviour_shelter = (BehaviourShelter)choose("behaviour_shelter", p->behaviour_shelter, behaviour_shelter_names,
                                                   BehaviourShelter_count, "");
    o.refuges = choose_list("refuges", &p->refuges, refuge_names, Refuge_count);
    o.active_periods = choose_list("active_periods", &p->active_periods, active_period_names, ActivePeriod_count);
    o.foraging_places = choose_list("foraging_places", &p->foraging_places, place_kind_names, PlaceKind_count);
    o.spawning_places = choose_list("spawning_places", &p->spawning_places, place_kind_names, PlaceKind_count);
    o.active_places = choose_list("active_places", &p->active_places, active_place_names, ActivePlace_count);
    o.water_light = (WaterLight)choose("water_light", p->water_light, water_light_names, WaterLight_count, "");
    if (o.water_light == WaterLight_attenuated &&
        !(p->water_light_attenuation_per_m >= 0.0 && isfinite(p->water_light_attenuation_per_m)))
    {
        fail("water_light = attenuated needs water_light_attenuation_per_m (K_d, 1/m, at least 0)");
        return {};
    }
    o.water_properties = (WaterProperties)choose("water_properties", p->water_properties, water_properties_names,
                                                 WaterProperties_count, "");
    o.solver = (IntegrationMethod)choose("solver", p->solver, integration_method_names, IntegrationMethod_count, "");
    o.on_dry_pond = (OnDryPond)choose("on_dry_pond", p->on_dry_pond, on_dry_pond_names, OnDryPond_count, "");
    o.drinking = (Drinking)choose("drinking", p->drinking, drinking_names, Drinking_count, "");
    o.wet_ground = (WetGround)choose("wet_ground", p->wet_ground, wet_ground_names, WetGround_count, "");
    o.drinking_water = choose_list("drinking_water", &p->drinking_water, drinking_water_names, DrinkingWater_count);
    // the parameters that must be positive, each written once: its value and its name come from
    // the one list, so they cannot get out of step
#define POSITIVE_PARAMETERS(X)                                                                                         \
    X(standard_mass_g) X(specific_heat_J_kg_K) X(substrate_depth_m) X(oxygen_extraction_percent)
#define POSITIVE_VALUE(name) p->name,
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
    if (!(p->hydration_lethal >= 0.0 && p->hydration_lethal < 1.0))
    {
        fail("hydration_lethal must be at least 0 and below 1");
        return {};
    }
    if (o.drinking != Drinking_none && !(p->drinking_rate > 0.0))
    {
        fail("drinking_rate must be positive");
        return {};
    }

    // usual, those of body_states, and pressed (contact x 1.2, NicheMapR) unless defined
    BodyState usual = default_body_state();
    copy_name(usual.name, name_size, "usual");
    o.body_states[o.body_state_count++] = usual;
    for (u64 text_index = 0; text_index < p->body_states.count; ++text_index)
    {
        const char *text = p->body_states.texts[text_index];
        const BodyState state = parse_body_state(text);
        if (same_text(state.name, "usual"))
        {
            fail("body_states: usual is the body without changes, and cannot be defined");
            return {};
        }
        for (u64 other_index = 0; other_index < o.body_state_count; ++other_index)
        {
            const BodyState *other = &o.body_states[other_index];
            if (same_text(other->name, state.name))
            {
                fail("body_states: %s is defined twice", state.name);
                return {};
            }
        }
        // room for usual, the states given and pressed
        if (o.body_state_count + 1 >= array_count(o.body_states))
        {
            fail("body_states: at most %d states", (s32)array_count(o.body_states) - 2);
            return {};
        }
        o.body_states[o.body_state_count++] = state;
    }
    o.pressed_state = o.body_state_count;
    for (u64 i = 0; i < o.body_state_count; ++i)
    {
        if (same_text(o.body_states[i].name, "pressed"))
            o.pressed_state = i;
    }
    if (o.pressed_state == o.body_state_count)
    {
        BodyState pressed = default_body_state();
        copy_name(pressed.name, name_size, "pressed");
        pressed.contact = 1.2;
        o.body_states[o.body_state_count++] = pressed;
    }
    o.body_state = o.body_state_count;
    LongText names = {};
    u64 used = 0;
    for (u64 i = 0; i < o.body_state_count; ++i)
    {
        if (same_text(o.body_states[i].name, p->body_state))
            o.body_state = i;
        if (used < sizeof(names.chars))
            used += (u64)maximum(
                snprintf(names.chars + used, sizeof(names.chars) - used, "%s%s", i ? ", " : "", o.body_states[i].name),
                0);
    }
    if (o.body_state == o.body_state_count)
    {
        fail("body_state: %s is not one of the body states (%s)", p->body_state, names.chars);
        return {};
    }
    // a failed choice above left a zero value: return the zero stub
    if (failed())
        return {};
    return o;
}
