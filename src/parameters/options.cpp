#include "options.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <assert.h>

#include "../animal/body_states.h"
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
    if (opts.turbulence == Turbulence_kowalski_mitchell && !(pars->height_above_ground_m > 0.0))
    {
        fail("turbulence = kowalski_mitchell needs height_above_ground_m > 0");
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
    check_parameter_values(pars);
    if (failed())
    {
        return {};
    }
    if (opts.drinking != Drinking_none && !(pars->drinking_rate_per_h > 0.0))
    {
        fail("drinking_rate_per_h must be positive");
        return {};
    }

    // the body states are the animal's (animal/animal.h), read when it is made; read here too, so
    // that a misspelling is not ignored where no animal is made
    BodyState body_states[max_body_states];
    u64 usual_index = 0, pressed_index = 0;
    read_body_states(pars, body_states, &usual_index, &pressed_index);
    // a failed choice above left a zero value: return the zero stub
    if (failed())
    {
        return {};
    }
    return opts;
}
