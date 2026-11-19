static void check_each_value(const Parameters *pars)
{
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
        const f64 drinking_hour = pars->drinking_hours.numbers[i];
        if (!(drinking_hour >= 0.0 && drinking_hour <= 23.0 && drinking_hour == floor(drinking_hour)))
        {
            fail("drinking_hours must be whole hours of the day, 0-23: %g", drinking_hour);
            return;
        }
    }
    const F64Array *range = &pars->water_depth_range;
    if (range->count != 2 ||
        !(0.0 <= range->numbers[0] && range->numbers[0] <= range->numbers[1] && range->numbers[1] <= 1.0))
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
        if (!(pars->retreat_depths_cm.numbers[i] > 0.0))
        {
            fail("retreat_depths_cm: retreats must be below the surface");
            return;
        }
    }
}

// The energy budget's parameters that must go together (with deb): what each keyword needs. Its
// constants and the egg are made with the budget (make_energy_budget), and checked there.
static void check_energy_budget_values(const Parameters *pars)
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
    if (pars->deb == DebModel_romoli &&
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
    if (!(fabs(pars->deb_n_N.numbers[3]) >= 1e-12))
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
    const CueKind cues[] = {pars->deb_breeding_start, pars->deb_breeding_end};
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
            fail("%s = %s needs its temperature", cue_names[i], CueKind_names[cues[i]]);
            return;
        }
    }
    if (pars->deb_batch_size == BatchSize_structure && !(pars->deb_batch_J_cm3 > 0.0))
    {
        fail("deb_batch_size = structure needs deb_batch_J_cm3, the energy of a batch per structural volume");
        return;
    }
    if (pars->deb_breeding_end == CueKind_buffer_empty && pars->deb_batch != BatchRule_pecquerie)
    {
        fail("deb_breeding_end = buffer_empty needs deb_batch = pecquerie");
        return;
    }
    const Cue start = cue_of(pars->deb_breeding_start, pars->deb_breeding_start_day, pars->deb_breeding_start_C);
    const Cue end = cue_of(pars->deb_breeding_end, pars->deb_breeding_end_day, pars->deb_breeding_end_C);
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
        pars->deb_batch == BatchRule_pecquerie)
    {
        fail("deb_lambda must be given when the breeding season is not set by two days of the year");
        return;
    }
    const bool continuous = pars->deb_reproduction == DebReproduction_continuous;
    if (pars->deb_reproduction_mode == ReproductionMode_viviparous && continuous)
    {
        fail("deb_reproduction_mode viviparous needs deb_reproduction clutches");
        return;
    }
    // a batch buffer is emptied in clutches: a continuous release (a male) would never empty it
    if (pars->deb_batch == BatchRule_pecquerie && continuous)
    {
        fail("deb_reproduction continuous needs deb_batch none (a batch is released in clutches)");
        return;
    }
}

// The behaviour's parameters that must go together: what regulation and its rules need.
static void check_behaviour_values(const Parameters *pars, const NamedPlace *usual_place)
{
    const bool regulates = pars->regulation.count > 0;
    // behaviour, which moves the animal, has every surface place on the soil surface
    if (regulates && pars->substrate_soil_node != 1.0)
    {
        fail("with behaviour the ground at the surface is the soil surface (substrate_soil_node = 1)");
        return;
    }
    // the threshold rules are thresholds on the temperature (water only through a body state for dry)
    const bool thresholds = pars->behaviour_active == BehaviourActive_thresholds;
    if (thresholds && !has_keyword(&pars->regulation, Regulation_temperature))
    {
        fail("behaviour_active = thresholds regulates the temperature: regulation must include temperature");
        return;
    }
    if (thresholds && has_keyword(&pars->active_places, ActivePlace_water))
    {
        fail("the threshold rules (behaviour_active = thresholds) are for the surface: active_places must be "
             "surface");
        return;
    }
    if (regulates && !has_keyword(&pars->active_places, ActivePlace_surface) &&
        usual_place->kind == MicrohabitatKind_surface)
    {
        fail("an animal that is not active at the surface (active_places) needs another usual place (microhabitat)");
        return;
    }
    const F64Array *range = &pars->water_depth_range; // two fractions (check_each_value)
    if (!(pars->water_depth_fraction >= range->numbers[0] && pars->water_depth_fraction <= range->numbers[1]))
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
static void check_cue(const char *key, CueKind cue, const CueKind *allowed, u64 count)
{
    const char *names[CueKind_count];
    for (u64 i = 0; i < count; ++i)
    {
        if (allowed[i] == cue)
        {
            return;
        }
        names[i] = CueKind_names[allowed[i]];
    }
    fail("%s must be %s", key, names_text(names, count, "or").chars);
}

static void check_parameters(const Parameters *pars)
{
    // each value alone first: the checks below assume it
    check_each_value(pars);
    if (failed())
    {
        return;
    }
    // the body: its layers, appendages and silhouette
    if (pars->thermal_layers == ThermalLayers_core_shell &&
        !(pars->shell_mass_fraction > 0.0 && pars->shell_position > 0.0 && pars->shell_position < 1.0))
    {
        fail("thermal_layers = core_shell needs shell_mass_fraction > 0 and 0 < shell_position < 1");
        return;
    }
    if (pars->appendages == Appendages_limbs &&
        !(pars->appendage_area_fraction > 0.0 && pars->appendage_area_fraction < 1.0 &&
          pars->appendage_mass_fraction > 0.0 && pars->appendage_diameter_m > 0.0))
    {
        fail("appendages = limbs needs 0 < appendage_area_fraction < 1, appendage_mass_fraction > 0 and "
             "appendage_diameter_m > 0");
        return;
    }
    const f64 non_core_fraction = (pars->thermal_layers == ThermalLayers_core_shell ? pars->shell_mass_fraction : 0.0) +
                                  (pars->appendages == Appendages_limbs ? pars->appendage_mass_fraction : 0.0);
    if (!(non_core_fraction < 1.0))
    {
        fail("shell_mass_fraction and appendage_mass_fraction must leave mass to the core (sum < 1)");
        return;
    }
    if (pars->turbulence == Turbulence_kowalski_mitchell && !(pars->height_above_ground_m > 0.0))
    {
        fail("turbulence = kowalski_mitchell needs height_above_ground_m > 0");
        return;
    }
    // A_normal = a W^b, A_parallel = c W^d
    if (pars->silhouette == Silhouette_allometric &&
        !(pars->silhouette_normal_coefficient_cm2 > 0.0 && pars->silhouette_parallel_coefficient_cm2 > 0.0))
    {
        fail("silhouette = allometric needs silhouette_normal_coefficient_cm2 and "
             "silhouette_parallel_coefficient_cm2 (> 0)");
        return;
    }
    if (pars->retreat_ground.count == 0)
    {
        fail("retreat_ground must name a ground: open and/or shaded");
        return;
    }
    // the metabolism and the energy budget
    const bool deb = pars->deb != DebModel_none;
    if (pars->metabolism == Metabolism_deb && !deb)
    {
        fail("metabolism = deb needs the energy budget (deb = std or romoli)");
        return;
    }
    if (pars->metabolism == Metabolism_allometric && deb)
    {
        fail("with the energy budget the metabolic heat is that of the budget: metabolism = auto, deb or none");
        return;
    }
    check_cue("deb_breeding_start", pars->deb_breeding_start, start_cues, array_count(start_cues));
    check_cue("deb_breeding_end", pars->deb_breeding_end, end_cues, array_count(end_cues));
    if (deb && !failed())
    {
        check_energy_budget_values(pars);
    }
    // the texts read with the whole set: the body states, the usual place (animal/animal.cpp keeps them)
    read_body_states(pars);
    const NamedPlace usual_place = parse_place_name(pars->microhabitat);
    if (failed())
    {
        return;
    }
    check_behaviour_values(pars, &usual_place);
    if (failed())
    {
        return;
    }
    // the pond and drinking
    if (pars->water_light == WaterLight_attenuated &&
        !(pars->water_light_attenuation_per_m >= 0.0 && isfinite(pars->water_light_attenuation_per_m)))
    {
        fail("water_light = attenuated needs water_light_attenuation_per_m (K_d, 1/m, at least 0)");
        return;
    }
    if (pars->drinking == Drinking_rate && !(pars->drinking_rate_per_h > 0.0))
    {
        fail("drinking = rate needs drinking_rate_per_h above 0");
    }
}
