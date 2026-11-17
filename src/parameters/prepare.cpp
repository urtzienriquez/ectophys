#include "prepare.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <math.h>

#include "../base/text.h"
#include "../deb/energy_budget.h"
#include "../deb/reproduction.h"

// The energy budget's parameters that must go together (with deb): what each choice needs. Its
// constants and the egg are made with the budget (make_energy_budget), and checked there.
static void check_energy_budget_choices(const Parameters *pars, const ModelOptions *opts)
{
    if (!(pars->deb_E_Hp > pars->deb_E_Hb))
    {
        fail("deb_E_Hp must exceed deb_E_Hb");
        return;
    }
    if (pars->deb_E_Hj > 0.0 && !(pars->deb_E_Hb < pars->deb_E_Hj && pars->deb_E_Hj < pars->deb_E_Hp))
    {
        fail("deb_E_Hj must be between deb_E_Hb and deb_E_Hp");
        return;
    }
    if (opts->deb == DebModel_romoli &&
        !(pars->deb_E_Hb < pars->deb_E_Hc && pars->deb_E_Hc < pars->deb_E_Hj && pars->deb_E_Hj < pars->deb_E_Hp))
    {
        fail("deb = romoli needs deb_E_Hb < deb_E_Hc < deb_E_Hj < deb_E_Hp");
        return;
    }
    if (!(pars->deb_del_s0 <= pars->deb_del_s1))
    {
        fail("deb_del_s0 (hungry again below it) must be at most deb_del_s1 (satiated above it)");
        return;
    }
    // the compositions: the indices of C, H, O and N
    const Numbers *const compositions[] = {&pars->deb_n_X, &pars->deb_n_V, &pars->deb_n_E, &pars->deb_n_P,
                                           &pars->deb_n_N};
    const char *const composition_names[] = {"deb_n_X", "deb_n_V", "deb_n_E", "deb_n_P", "deb_n_N"};
    for (u64 i = 0; i < array_count(compositions); ++i)
    {
        if (compositions[i]->count != 4)
        {
            fail("%s needs 4 values: the indices of C, H, O and N", composition_names[i]);
            return;
        }
    }
    // the cues: a day of the year, or a temperature
    const CueKind cues[] = {opts->breeding_start, opts->breeding_end};
    const char *const cue_names[] = {"deb_breeding_start", "deb_breeding_end"};
    const f64 days[] = {pars->deb_breeding_start_day, pars->deb_breeding_end_day};
    const f64 temperatures[] = {pars->deb_breeding_start_C, pars->deb_breeding_end_C};
    for (u64 i = 0; i < array_count(cues); ++i)
    {
        if (cues[i] == CueKind_day && !(days[i] >= 1.0 && days[i] <= 366.0))
        {
            fail("%s = day needs its day of the year (1-366)", cue_names[i]);
            return;
        }
        if ((cues[i] == CueKind_warm || cues[i] == CueKind_cool) && !isfinite(temperatures[i]))
        {
            fail("%s = %s needs its temperature", cue_names[i], cue_kind_names[cues[i]]);
            return;
        }
    }
    if (!(pars->deb_clutch_size >= 1.0))
    {
        fail("deb_clutch_size must be at least 1 egg");
        return;
    }
    if (opts->batch_size == BatchSize_structure && !(pars->deb_batch_J_cm3 > 0.0))
    {
        fail("deb_batch_size = structure needs deb_batch_J_cm3, the energy of a batch per structural volume");
        return;
    }
    if (opts->breeding_end == CueKind_buffer_empty && opts->batch != BatchRule_pecquerie)
    {
        fail("deb_breeding_end = buffer_empty needs deb_batch = pecquerie");
        return;
    }
    const Cue start = cue_of(opts->breeding_start, pars->deb_breeding_start_day, pars->deb_breeding_start_C);
    const Cue end = cue_of(opts->breeding_end, pars->deb_breeding_end_day, pars->deb_breeding_end_C);
    // a solstice or an equinox needs the latitude (the hemisphere)
    if (((is_calendar(&start) && start.kind != CueKind_day) || (is_calendar(&end) && end.kind != CueKind_day)) &&
        isnan(pars->latitude_deg))
    {
        fail("a breeding season on a solstice or an equinox needs latitude_deg");
        return;
    }
    const bool south = pars->latitude_deg < 0.0;
    // a calendar season that opens and closes on the same day is no season
    if (is_calendar(&start) && is_calendar(&end) && calendar_day(&start, south) == calendar_day(&end, south))
    {
        fail("deb_breeding_start and deb_breeding_end fall on the same day of the year");
        return;
    }
    // lambda: given, or that of a calendar season or of one always open
    if (!(pars->deb_lambda > 0.0) && start.kind != CueKind_always && !(is_calendar(&start) && is_calendar(&end)) &&
        opts->batch == BatchRule_pecquerie)
    {
        fail("deb_lambda must be given when the breeding season is not set by two days of the year");
        return;
    }
    const bool continuous = opts->deb_reproduction == DebReproduction_continuous;
    if (opts->reproduction_mode == ReproductionMode_viviparous && continuous)
    {
        fail("deb_reproduction_mode viviparous needs deb_reproduction clutches");
        return;
    }
    // a batch buffer is emptied in clutches: a continuous release (a male) would never empty it
    if (opts->batch == BatchRule_pecquerie && continuous)
    {
        fail("deb_reproduction continuous needs deb_batch none (a batch is released in clutches)");
        return;
    }
}

static ModelOptions prepare_parameters(const Parameters *pars)
{
    // the ranges first: the checks below assume them
    check_parameter_values(pars);
    if (failed())
    {
        return {};
    }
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
    // A_normal = a W^b, A_parallel = c W^d
    if (opts.silhouette == Silhouette_allometric &&
        !(pars->silhouette_normal_coefficient_cm2 > 0.0 && pars->silhouette_parallel_coefficient_cm2 > 0.0))
    {
        fail("silhouette = allometric needs silhouette_normal_coefficient_cm2 and "
             "silhouette_parallel_coefficient_cm2 (> 0)");
    }
    opts.skin_humidity =
        (SkinHumidity)choose_option("skin_humidity", pars->skin_humidity, skin_humidity_names, SkinHumidity_count, "");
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
    opts.deb = (DebModel)choose_option("deb", pars->deb, deb_model_names, DebModel_count, "");
    opts.feeding = (Feeding)choose_option("feeding", pars->feeding, feeding_names, Feeding_count, "");
    const bool deb = opts.deb != DebModel_none;
    // "auto": deb with the energy budget, else allometric
    opts.metabolism =
        same_text(pars->metabolism, "auto")
            ? (deb ? Metabolism_deb : Metabolism_allometric)
            : (Metabolism)choose_option("metabolism", pars->metabolism, metabolism_names, Metabolism_count, "auto, ");
    if (opts.metabolism == Metabolism_deb && !deb)
    {
        fail("metabolism = deb needs the energy budget (deb = std or romoli)");
        return {};
    }
    if (opts.metabolism == Metabolism_allometric && deb)
    {
        fail("with the energy budget the metabolic heat is that of the budget: metabolism = auto, deb or none");
        return {};
    }
    // the energy budget's choices, made with it or without it (a misspelling is not ignored)
    opts.deb_start = (DebStart)choose_option("deb_start", pars->deb_start, deb_start_names, DebStart_count, "");
    opts.ageing_death = (AgeingDeath)choose_option("deb_ageing_death", pars->deb_ageing_death, ageing_death_names,
                                                   AgeingDeath_count, "");
    opts.temperature_correction = (TemperatureCorrection)choose_option(
        "deb_c_T", pars->deb_c_T, temperature_correction_names, TemperatureCorrection_count, "");
    opts.batch = (BatchRule)choose_option("deb_batch", pars->deb_batch, batch_rule_names, BatchRule_count, "");
    opts.batch_size =
        (BatchSize)choose_option("deb_batch_size", pars->deb_batch_size, batch_size_names, BatchSize_count, "");
    opts.lambda_change = (LambdaChange)choose_option("deb_lambda_change", pars->deb_lambda_change, lambda_change_names,
                                                     LambdaChange_count, "");
    opts.reproduction_mode = (ReproductionMode)choose_option("deb_reproduction_mode", pars->deb_reproduction_mode,
                                                             reproduction_mode_names, ReproductionMode_count, "");
    opts.deb_reproduction = (DebReproduction)choose_option("deb_reproduction", pars->deb_reproduction,
                                                           deb_reproduction_names, DebReproduction_count, "");
    opts.breeding_start = find_cue_kind("deb_breeding_start", pars->deb_breeding_start, true);
    opts.breeding_end = find_cue_kind("deb_breeding_end", pars->deb_breeding_end, false);
    if (failed())
    {
        return {};
    }
    if (deb)
    {
        check_energy_budget_choices(pars, &opts);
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
    if (opts.drinking == Drinking_rate && !(pars->drinking_rate_per_h > 0.0))
    {
        fail("drinking = rate needs drinking_rate_per_h above 0");
    }
    opts.wet_ground = (WetGround)choose_option("wet_ground", pars->wet_ground, wet_ground_names, WetGround_count, "");
    opts.drinking_water =
        choose_list("drinking_water", &pars->drinking_water, drinking_water_names, DrinkingWater_count);
    for (u64 i = 0; i < pars->drinking_hours.count; ++i)
    {
        const f64 drinking_hour = pars->drinking_hours.values[i];
        if (!(drinking_hour >= 0.0 && drinking_hour <= 23.0 && drinking_hour == floor(drinking_hour)))
        {
            fail("drinking_hours must be whole hours of the day, 0-23: %g", drinking_hour);
            return {};
        }
    }
    // the run's
    opts.mode = (RunMode)choose_option("mode", pars->mode, run_mode_names, RunMode_count, "");
    opts.on_lethal_dehydration =
        (OnLethalDehydration)choose_option("on_lethal_dehydration", pars->on_lethal_dehydration,
                                           on_lethal_dehydration_names, OnLethalDehydration_count, "");
    // a failed choice above left a zero value: return the zero stub
    if (failed())
    {
        return {};
    }
    return opts;
}
