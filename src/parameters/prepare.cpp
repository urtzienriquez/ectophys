#include "prepare.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <math.h>

#include "../base/text.h"
#include "../deb/energy_budget.h"
#include "../deb/mass_balance.h"
#include "../deb/reproduction.h"
#include "../environment/microhabitats.h"
#include "../physics/constants.h"

// The range of a numeric parameter: from lowest to highest, each end in the range or not.
struct ParameterRange
{
    f64 Parameters::*parameters_member;
    const char *name;
    f64 lowest, highest;
    bool lowest_in, highest_in;
};
#define POSITIVE(name) {&Parameters::name, #name, 0.0, INFINITY, false, true},
#define AT_LEAST_ZERO(name) {&Parameters::name, #name, 0.0, INFINITY, true, true},
#define FRACTION(name) {&Parameters::name, #name, 0.0, 1.0, true, true},
const ParameterRange parameter_ranges[] = {
    // clang-format off
    POSITIVE(standard_mass_g) POSITIVE(specific_heat_J_kg_K) POSITIVE(substrate_depth_m)
    POSITIVE(tissue_conductivity_W_m_K) POSITIVE(body_density_kg_m3)
    FRACTION(solar_absorptivity) FRACTION(longwave_absorptivity) FRACTION(longwave_emissivity)
    FRACTION(drinking_water_available) FRACTION(ground_emissivity) FRACTION(view_factor) FRACTION(skin_wet_fraction) FRACTION(eyes_area_fraction)
    FRACTION(submerged_fraction) FRACTION(water_depth_fraction) FRACTION(exhaled_temperature_fraction)
    AT_LEAST_ZERO(water_speed_m_s) AT_LEAST_ZERO(blood_flow_heating_g_kg_s) AT_LEAST_ZERO(blood_flow_cooling_g_kg_s)
    AT_LEAST_ZERO(blood_flow_appendage_heating_g_kg_s) AT_LEAST_ZERO(blood_flow_appendage_cooling_g_kg_s)
    AT_LEAST_ZERO(appendage_tissue_conductance_W_K) AT_LEAST_ZERO(skin_resistance_s_m)
    AT_LEAST_ZERO(drinking_rate_per_h) AT_LEAST_ZERO(drinking_rain_mm) AT_LEAST_ZERO(drinking_rain_h)
    AT_LEAST_ZERO(drinking_dew_h)
    FRACTION(temperature_precision) AT_LEAST_ZERO(output_interval_s)
    POSITIVE(solver_step_max_s) POSITIVE(solver_tolerance) POSITIVE(solver_tolerance_C) POSITIVE(solver_tolerance_water)
    POSITIVE(deb_p_Am) POSITIVE(deb_v) POSITIVE(deb_p_M) POSITIVE(deb_E_G) POSITIVE(deb_E_Hb) POSITIVE(deb_del_M)
    POSITIVE(deb_K) POSITIVE(deb_zoom) AT_LEAST_ZERO(deb_f) AT_LEAST_ZERO(deb_X)
    AT_LEAST_ZERO(deb_young_birth_maturity_J) POSITIVE(deb_breeding_temperature_d) FRACTION(deb_lambda)
    POSITIVE(deb_E_sm) AT_LEAST_ZERO(deb_p_Xm) AT_LEAST_ZERO(deb_stomach_initial_J)
    POSITIVE(deb_structure_initial_cm3) AT_LEAST_ZERO(deb_reserve_scaled_initial) AT_LEAST_ZERO(deb_maturity_initial_J)
    AT_LEAST_ZERO(deb_reproduction_initial_J) AT_LEAST_ZERO(deb_k_J) AT_LEAST_ZERO(deb_p_T)
    // clang-format on
    {&Parameters::deb_kap, "deb_kap", 0.0, 1.0, false, false},
    {&Parameters::deb_kap_X, "deb_kap_X", 0.0, 1.0, false, false},
    {&Parameters::deb_kap_R, "deb_kap_R", 0.0, 1.0, false, true},
    {&Parameters::deb_kap_V, "deb_kap_V", 0.0, 1.0, false, true},
    // satiation: at 0 a satiated animal would never be hungry again, or be satiated empty
    {&Parameters::deb_del_s0, "deb_del_s0", 0.0, 1.0, false, true},
    {&Parameters::deb_del_s1, "deb_del_s1", 0.0, 1.0, false, true},
    {&Parameters::deb_clutch_size, "deb_clutch_size", 1.0, INFINITY, true, true},
    {&Parameters::oxygen_extraction_percent, "oxygen_extraction_percent", 0.0, 100.0, false, true},
    {&Parameters::shade_percent, "shade_percent", 0.0, 100.0, true, true},
    {&Parameters::hydration_initial, "hydration_initial", 0.0, 1.0, false, true},
    {&Parameters::hydration_lethal, "hydration_lethal", 0.0, 1.0, true, false},
    // fractions of water, and the dry mass of a cm3 of food whose rest is water (1 / d_X - 1 its water)
    {&Parameters::deb_faeces_water, "deb_faeces_water", 0.0, 1.0, true, false},
    {&Parameters::deb_urine_water, "deb_urine_water", 0.0, 1.0, true, false},
    {&Parameters::deb_d_X, "deb_d_X", 0.0, 1.0, false, true},
    // given or not (NaN): a value of an old file's -999 is no longer "not given"
    {&Parameters::latitude_deg, "latitude_deg", -90.0, 90.0, true, true},
    {&Parameters::temperature_initial_C, "temperature_initial_C", -kelvin_offset, INFINITY, false, false},
};
#undef POSITIVE
#undef AT_LEAST_ZERO
#undef FRACTION

static void check_parameter_values(const Parameters *pars)
{
    for (u64 i = 0; i < array_count(parameter_ranges); ++i)
    {
        const ParameterRange *range = &parameter_ranges[i];
        const f64 value = pars->*(range->parameters_member);
        if (isnan(value))
        {
            continue; // not given (a NaN is read only where the default is NaN)
        }
        const bool above = range->lowest_in ? value >= range->lowest : value > range->lowest;
        const bool below = range->highest_in ? value <= range->highest : value < range->highest;
        if (!(above && below))
        {
            fail("%s must be in %c%g, %g%c, not %g", range->name, range->lowest_in ? '[' : '(', range->lowest,
                 range->highest, range->highest_in ? ']' : ')', value);
            return;
        }
    }
    // the values of a microclimate (R moves them there from a micro output): given elsewhere,
    // they would be ignored
    const char *microclimate_value = pars->solar_diffuse_fraction != default_parameters().solar_diffuse_fraction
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
        return;
    }
    // the food density of each kind of place: not given (that of deb_X) or a density
    for (u64 kind = 0; kind < MicrohabitatKind_count; ++kind)
    {
        const f64 food = pars->*deb_X_of_kind[kind];
        if (!(isnan(food) || food >= 0.0))
        {
            fail("%s must be at least 0 (inf = unlimited), or NA for deb_X: %g", deb_X_names[kind], food);
            return;
        }
    }
    // the compositions: the indices of C, H, O and N
    const F64Array *const compositions[] = {&pars->deb_n_X, &pars->deb_n_V, &pars->deb_n_E, &pars->deb_n_P,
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
    // whole numbers, and lists of their own shape
    if (!(pars->substrate_soil_node >= 1.0 && pars->substrate_soil_node == floor(pars->substrate_soil_node)))
    {
        fail("substrate_soil_node must be a whole number from 1 (the soil surface)");
        return;
    }
    for (u64 i = 0; i < pars->drinking_hours.count; ++i)
    {
        const f64 drinking_hour = pars->drinking_hours.values[i];
        if (!(drinking_hour >= 0.0 && drinking_hour <= 23.0 && drinking_hour == floor(drinking_hour)))
        {
            fail("drinking_hours must be whole hours of the day, 0-23: %g", drinking_hour);
            return;
        }
    }
    const F64Array *range = &pars->water_depth_range;
    if (range->count != 2 ||
        !(0.0 <= range->values[0] && range->values[0] <= range->values[1] && range->values[1] <= 1.0))
    {
        fail("water_depth_range must be two depth fractions, 0 <= shallowest <= deepest <= 1");
        return;
    }
    if (pars->retreat_depths_cm.count > max_retreat_depths)
    {
        fail("retreat_depths_cm: at most %d depths", (s32)max_retreat_depths);
        return;
    }
    for (u64 i = 0; i < pars->retreat_depths_cm.count; ++i)
    {
        if (!(pars->retreat_depths_cm.values[i] > 0.0))
        {
            fail("retreat_depths_cm: retreats must be below the surface");
            return;
        }
    }
}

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
    // the minerals CO2, H2O, O2 and the nitrogenous waste: a matrix that is singular when the
    // waste holds no nitrogen (its determinant is 4 n_N)
    if (!(fabs(pars->deb_n_N.values[3]) >= 1e-12))
    {
        fail("deb_n_N: the mineral composition matrix is singular");
        return;
    }
    if (pars->deb_h_N <= 0.0 && nitrogen_waste_enthalpy(&pars->deb_n_N) == 0.0)
    {
        fail("deb_h_N must be given for a nitrogenous waste other than ammonia (0, 3, 0, 1), "
             "urea (1, 4, 1, 2) or uric acid (1, 0.8, 0.6, 0.8)");
        return;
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

// The behaviour's parameters that must go together: what regulation and its rules need.
static void check_behaviour_choices(const Parameters *pars, const ModelOptions *opts)
{
    const bool regulates = pars->thermoregulation || pars->hydroregulation;
    // behaviour, which moves the animal, has every surface place on the soil surface
    if (regulates && pars->substrate_soil_node != 1.0)
    {
        fail("with behaviour the ground at the surface is the soil surface (substrate_soil_node = 1)");
        return;
    }
    // the threshold rules are thresholds on the temperature (water only through a body state for dry)
    const bool thresholds = opts->behaviour_active == BehaviourActive_thresholds;
    if (thresholds && pars->hydroregulation && !pars->thermoregulation)
    {
        fail("behaviour_active = thresholds regulates the temperature: regulation must include temperature");
        return;
    }
    if (thresholds && has_option(&opts->active_places, ActivePlace_water))
    {
        fail("the threshold rules (behaviour_active = thresholds) are for the surface: active_places must be "
             "surface");
        return;
    }
    if (regulates && !has_option(&opts->active_places, ActivePlace_surface) &&
        opts->microhabitat.kind == MicrohabitatKind_surface)
    {
        fail("an animal that is not active at the surface (active_places) needs another usual place (microhabitat)");
        return;
    }
    const F64Array *range = &pars->water_depth_range; // two fractions (check_parameter_values)
    if (!(pars->water_depth_fraction >= range->values[0] && pars->water_depth_fraction <= range->values[1]))
    {
        fail("water_depth_fraction must be within water_depth_range");
        return;
    }
    const f64 t_pref = pars->temperature_preferred_C;
    if (!(pars->temperature_voluntary_min_C <= t_pref && t_pref <= pars->temperature_voluntary_max_C))
    {
        fail("temperature_preferred_C must be between the voluntary minimum and maximum");
        return;
    }
    if (!(pars->hydration_voluntary_min <= pars->hydration_resume))
    {
        fail("hydration_resume must be at least hydration_voluntary_min");
        return;
    }
}

// a breeding cue among those allowed (start_cues or end_cues)
static CueKind cue_of_text(const char *parameter, const char *text, const CueKind *allowed, u64 count)
{
    const char *names[CueKind_count];
    for (u64 i = 0; i < count; ++i)
    {
        names[i] = cue_kind_names[allowed[i]];
    }
    const u32 chosen = option_of_text(parameter, text, names, count, "");
    return failed() ? CueKind_count : allowed[chosen];
}

static ModelOptions prepare_parameters(const Parameters *pars)
{
    // the ranges first: the checks below assume them
    check_parameter_values(pars);
    if (failed())
    {
        return {};
    }
    // an option of its text, the key its field's name (a family's names: <field>_names)
#define OPTION(field, Type) opts.field = (Type)option_of_text(#field, pars->field, field##_names, Type##_count, "")
    ModelOptions opts = {};
    OPTION(shape, Shape);
    OPTION(shape_solid, ShapeSolid);
    OPTION(conduction, Conduction);
    OPTION(convection, Convection);
    OPTION(thermal_layers, ThermalLayers);
    OPTION(appendages, Appendages);
    OPTION(skin_regions, SkinRegions);
    OPTION(turbulence, Turbulence);
    OPTION(sky_radiation, SkyRadiation);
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
    OPTION(orientation, Orientation);
    OPTION(silhouette, Silhouette);
    // A_normal = a W^b, A_parallel = c W^d
    if (opts.silhouette == Silhouette_allometric &&
        !(pars->silhouette_normal_coefficient_cm2 > 0.0 && pars->silhouette_parallel_coefficient_cm2 > 0.0))
    {
        fail("silhouette = allometric needs silhouette_normal_coefficient_cm2 and "
             "silhouette_parallel_coefficient_cm2 (> 0)");
    }
    OPTION(skin_humidity, SkinHumidity);
    OPTION(water_potential, WaterPotential);
    OPTION(soil_hydraulics, SoilHydraulics);
    OPTION(uptake_radius, UptakeRadius);
    OPTION(regulation_priority, RegulationPriority);
    opts.retreat_ground =
        options_of_texts("retreat_ground", &pars->retreat_ground, retreat_ground_names, RetreatGround_count);
    if (opts.retreat_ground.count == 0)
    {
        fail("retreat_ground must name a ground: open and/or shaded");
        return {};
    }
    opts.deb = (DebModel)option_of_text("deb", pars->deb, deb_model_names, DebModel_count, "");
    OPTION(feeding, Feeding);
    const bool deb = opts.deb != DebModel_none;
    // "auto": deb with the energy budget, else allometric
    opts.metabolism =
        same_text(pars->metabolism, "auto")
            ? (deb ? Metabolism_deb : Metabolism_allometric)
            : (Metabolism)option_of_text("metabolism", pars->metabolism, metabolism_names, Metabolism_count, "auto, ");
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
    OPTION(deb_start, DebStart);
    opts.ageing_death = (AgeingDeath)option_of_text("deb_ageing_death", pars->deb_ageing_death, ageing_death_names,
                                                    AgeingDeath_count, "");
    opts.temperature_correction = (TemperatureCorrection)option_of_text(
        "deb_c_T", pars->deb_c_T, temperature_correction_names, TemperatureCorrection_count, "");
    opts.batch = (BatchRule)option_of_text("deb_batch", pars->deb_batch, batch_rule_names, BatchRule_count, "");
    opts.batch_size =
        (BatchSize)option_of_text("deb_batch_size", pars->deb_batch_size, batch_size_names, BatchSize_count, "");
    opts.lambda_change = (LambdaChange)option_of_text("deb_lambda_change", pars->deb_lambda_change, lambda_change_names,
                                                      LambdaChange_count, "");
    opts.reproduction_mode = (ReproductionMode)option_of_text("deb_reproduction_mode", pars->deb_reproduction_mode,
                                                              reproduction_mode_names, ReproductionMode_count, "");
    OPTION(deb_reproduction, DebReproduction);
    opts.breeding_start =
        cue_of_text("deb_breeding_start", pars->deb_breeding_start, start_cues, array_count(start_cues));
    opts.breeding_end = cue_of_text("deb_breeding_end", pars->deb_breeding_end, end_cues, array_count(end_cues));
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
    opts.body_states = read_body_states(pars);
    opts.microhabitat = parse_place_name(pars->microhabitat);
    if (failed())
    {
        return {};
    }
    OPTION(behaviour_active, BehaviourActive);
    OPTION(behaviour_shelter, BehaviourShelter);
    opts.refuges = options_of_texts("refuges", &pars->refuges, refuge_names, Refuge_count);
    opts.active_periods =
        options_of_texts("active_periods", &pars->active_periods, active_period_names, ActivePeriod_count);
    opts.foraging_places =
        options_of_texts("foraging_places", &pars->foraging_places, microhabitat_kind_names, MicrohabitatKind_count);
    opts.spawning_places =
        options_of_texts("spawning_places", &pars->spawning_places, microhabitat_kind_names, MicrohabitatKind_count);
    opts.active_places = options_of_texts("active_places", &pars->active_places, active_place_names, ActivePlace_count);
    check_behaviour_choices(pars, &opts);
    if (failed())
    {
        return {};
    }
    OPTION(water_light, WaterLight);
    if (opts.water_light == WaterLight_attenuated &&
        !(pars->water_light_attenuation_per_m >= 0.0 && isfinite(pars->water_light_attenuation_per_m)))
    {
        fail("water_light = attenuated needs water_light_attenuation_per_m (K_d, 1/m, at least 0)");
        return {};
    }
    OPTION(water_properties, WaterProperties);
    opts.solver = (IntegrationMethod)option_of_text("solver", pars->solver, integration_method_names,
                                                    IntegrationMethod_count, "");
    OPTION(on_dry_pond, OnDryPond);
    OPTION(drinking, Drinking);
    if (opts.drinking == Drinking_rate && !(pars->drinking_rate_per_h > 0.0))
    {
        fail("drinking = rate needs drinking_rate_per_h above 0");
    }
    OPTION(wet_ground, WetGround);
    opts.drinking_water =
        options_of_texts("drinking_water", &pars->drinking_water, drinking_water_names, DrinkingWater_count);
    // the run's
    opts.mode = (RunMode)option_of_text("mode", pars->mode, run_mode_names, RunMode_count, "");
    OPTION(on_lethal_dehydration, OnLethalDehydration);
    // a failed choice above left a zero value: return the zero stub
    if (failed())
    {
        return {};
    }
#undef OPTION
    return opts;
}
