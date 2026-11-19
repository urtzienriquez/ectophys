// Every parameter of a run, each once: its type (by macro), name, group, topic, description,
// default and, for a number, its range. Defaults are Tracy's (1976) Rana pipiens; other defaults and formulations are
// attributed where they appear (NicheMapR's ectotherm model: Kearney and Porter 2017, 2020).
//
// An X-macro list, included once per use (parameters/parameters.h, parameters/parameters.cpp):
//   NUMBER(name, group, topic, description, default, range)       f64           key = 1.5
//   NUMBERS(name, group, topic, description, default)             F64Array      key = 1, 2, 3
//   FLAG(name, group, topic, description, default)                bool          key = true
//   TEXT(name, group, topic, description, default)                const char *  key = name
//   TEXTS(name, group, topic, description, default)               TextArray     key = name, name
//   KEYWORD(name, Type, group, topic, description, default)       Type          key = keyword
//   KEYWORDS(name, Type, group, topic, description, default)      KeywordArray  key = keyword, keyword
// A keyword is a word of a fixed list, the family Type (parameters/keywords.h); a text, any name.
// The group is whose parameter it is, and so who gives it: "animal_parameters" (the modelled
// animal, as in a preset: model_parameters(), the parameter file), "run_settings" (the modeller's
// choices: solving, processes, formulations not fitted to an animal, starting state, lethal
// dehydration and dry pond: model_settings(), the settings file) or "environment_conditions" (what
// a microclimate does not give: soil, substrate, water, food: model_environment(), the environment).
// The topic sorts the table (--defaults, model_values()). A number's range is checked where it is
// read: POSITIVE (0, inf), AT_LEAST_ZERO [0, inf), FRACTION [0, 1], UNLIMITED [0, inf] (inf allowed),
// ANY (a finite number) or RANGE(lowest, highest, lowest_in, highest_in).
// NUMBERS, TEXTS and KEYWORDS defaults are written as in a parameter file ("1, 2, 3"), a KEYWORD's
// as its keyword. No include guard.
// A number not given is 0 where 0 is not one of its values ("0 = computed"), else NaN (written NA,
// NaN, nan or nothing: base/text.h is_missing_text), which only those whose default is NaN take.
// ---------------- run control ----------------
KEYWORD(mode, RunMode, "run_settings", "run",
        "how the body temperature is found: transient (integrated through time), steady_state (the steady state "
        "of every row or hour) or given (read from temperature_core_C)",
        transient)
NUMBER(output_interval_s, "run_settings", "run", "output interval (s); 0 = at the environment times", 0.0,
       AT_LEAST_ZERO)
NUMBER(temperature_initial_C, "run_settings", "run", "initial core temperature (C); NA = air temperature at the start",
       NAN, RANGE(-kelvin_offset, INFINITY, false, false))
NUMBER(hydration_initial, "run_settings", "run", "initial body mass / standard mass, above 0 and at most 1", 1.0,
       RANGE(0.0, 1.0, false, true))
KEYWORD(on_lethal_dehydration, OnLethalDehydration, "run_settings", "run",
        "stop, or rehydrate (reset to full hydration, count the event and continue)", stop)
KEYWORD(on_dry_pond, OnDryPond, "run_settings", "run",
        "an animal in the water when the pond dries (water_depth_cm 0): stop the run, or surface (on the dry bed "
        "until the water returns)",
        stop)
// ---------------- integrator ----------------
KEYWORD(solver, IntegrationMethod, "run_settings", "run",
        "the ODE integrator of transient runs: automatic (each of the other two by the stiffness of the moment), "
        "dormand_prince (explicit Runge-Kutta 5(4), whose steps stay below about 3 time constants of the body) or "
        "rosenbrock (Rodas4, implicit and stable at any step: fast when the body has short time constants, small, "
        "wet, in water or with a shell)",
        automatic)
NUMBER(solver_tolerance, "run_settings", "run", "relative tolerance of the temperatures in the ODE integrator", 1.0e-3,
       POSITIVE)
NUMBER(solver_tolerance_C, "run_settings", "run", "absolute tolerance of the temperatures in the ODE integrator (C)",
       1.0e-3, POSITIVE)
NUMBER(solver_tolerance_water, "run_settings", "run",
       "relative tolerance of the body mass and the water totals in the ODE integrator, and absolute as a "
       "fraction of the standard mass",
       1.0e-4, POSITIVE)
// steps never cross an input time
NUMBER(solver_step_max_s, "run_settings", "run", "maximum integration step (s)", 3600.0, POSITIVE)
// ---------------- size (Tracy: standard weight W, g) ----------------
NUMBER(standard_mass_g, "animal_parameters", "body", "standard (fully hydrated) mass W (g)", 60.0, POSITIVE)
// ---------------- body shape and posture ----------------
// allometric: a W^b (W in g, areas in cm2, lengths in cm); cylinder, ellipsoid: after NicheMapR's
// ectotherm model (animal/geometry.cpp)
KEYWORD(shape, Shape, "animal_parameters", "body",
        "how the areas are computed: allometric (power functions of the mass, the coefficients below; defaults "
        "Tracy's leopard frog), cylinder or ellipsoid (geometric solids)",
        allometric)
NUMBER(body_density_kg_m3, "animal_parameters", "body", "body density (kg/m3)", 1000.0, POSITIVE)
NUMBER(shape_ratio_b, "animal_parameters", "body", "cylinder length/diameter ratio, L = 2 R b; ellipsoid b/a", 3.0, ANY)
NUMBER(shape_ratio_c, "animal_parameters", "body", "ellipsoid c/a", 2.0 / 3.0, ANY)
NUMBER(area_contact_fraction, "animal_parameters", "body", "cylinder and ellipsoid: contact area / total area", 0.1,
       ANY)
KEYWORD(orientation, Orientation, "animal_parameters", "body",
        "orientation to the sun, which sets the silhouette (all shapes but allometric with silhouette = zenith): "
        "normal_to_sun, parallel_to_sun or average",
        average)
// animal/body_states.h, BodyState; pressed (contact x 1.2) is NicheMapR's thermoregulation
TEXTS(body_states, "animal_parameters", "body",
      "body states the animal can take, each a name and fields: exposed, contact, silhouette (factors on the "
      "usual body), solar_absorptivity, skin_resistance_s_m, skin_wet_fraction (values while taken), when "
      "(hot, cold, dry joined by +: the needs behaviour tries it for), e.g. water_conserving exposed=0.764 "
      "when=dry; usual and pressed (contact=1.2) are built in",
      "")
TEXT(body_state, "animal_parameters", "body", "the usual body state: usual or one of body_states", "usual")
NUMBER(convection_length_m, "animal_parameters", "body", "convection length (m); 0 = that of the shape", 0.0, ANY)
// ---------------- the allometric shape (W in g, areas in cm2, lengths in cm) ----------------
// defaults: Tracy (1976) Eqs. 8-11, the leopard frog sitting; Eq. 9: (A_s + A_v) = 12.39 W^0.559
NUMBER(area_total_coefficient_cm2, "animal_parameters", "body",
       "allometric: A_s + A_v = coefficient W^exponent cm2 (default Tracy Eq. 9)", 12.39, ANY)
NUMBER(area_total_exponent, "animal_parameters", "body", "allometric: exponent of the total area", 0.559, ANY)
// Eq. 8: A_v = 0.425 W^0.85
NUMBER(area_contact_coefficient_cm2, "animal_parameters", "body",
       "allometric: contact area A_v = coefficient W^exponent cm2 (default Tracy Eq. 8)", 0.425, ANY)
NUMBER(area_contact_exponent, "animal_parameters", "body", "allometric: exponent of the contact area", 0.85, ANY)
// Eq. 10: L_sv = 2.68 W^0.288 (cm)
NUMBER(snout_vent_coefficient_cm, "animal_parameters", "body",
       "allometric: snout-vent length, the convection length with convection = tracy_frog, L_sv = coefficient "
       "W^exponent cm (default Tracy Eq. 10)",
       2.68, ANY)
NUMBER(snout_vent_exponent, "animal_parameters", "body", "allometric: exponent of the snout-vent length", 0.288, ANY)
// Eq. 11: silhouette % of (A_s + A_v) = c0 + c1 z + c2 z^2 + c3 z^3 + c4 z^4 (z in deg)
NUMBERS(silhouette_polynomial_percent, "animal_parameters", "body",
        "allometric with silhouette = zenith or normal_parallel: silhouette percent of total area, c0..c4 of a "
        "polynomial in zenith angle (Tracy Eq. 11)",
        "45.8228, -0.167912, 4.75761e-3, -1.93335e-4, 1.38171e-6")
KEYWORD(silhouette, Silhouette, "animal_parameters", "body",
        "allometric: zenith (Eq. 11 at the zenith angle), normal_parallel (Eq. 11 at 0 deg normal to the sun, at "
        "90 deg parallel, their mean on average) or allometric (the normal and parallel silhouettes as power "
        "functions of the mass)",
        zenith)
// A_normal = a W^b, A_parallel = c W^d (cm2); no default
NUMBER(silhouette_normal_coefficient_cm2, "animal_parameters", "body",
       "allometric with silhouette = allometric: silhouette normal to the sun = coefficient W^exponent cm2", 0.0, ANY)
NUMBER(silhouette_normal_exponent, "animal_parameters", "body",
       "allometric with silhouette = allometric: exponent of the normal silhouette", 0.0, ANY)
NUMBER(silhouette_parallel_coefficient_cm2, "animal_parameters", "body",
       "allometric with silhouette = allometric: silhouette parallel to the sun = coefficient W^exponent cm2", 0.0, ANY)
NUMBER(silhouette_parallel_exponent, "animal_parameters", "body",
       "allometric with silhouette = allometric: exponent of the parallel silhouette", 0.0, ANY)
KEYWORD(shape_solid, ShapeSolid, "animal_parameters", "body",
        "allometric: the solid the body is taken as in internal conduction (uniform_heat_generation) and free "
        "convection: sphere or cylinder (of length 4 R)",
        sphere)
// ---------------- conduction inside the body ----------------
// tracy_hemisphere: Tracy Eqs. 6, 7, Fig. 2. uniform_heat_generation: Bird, Stewart and Lightfoot
// (1960) as cited in NicheMapR; core to skin k_t V / R^2 x 4 (cylinder, allometric cylinder), x 6
// (allometric sphere) or V / S2 x 2 (ellipsoid); substrate to core A_v k_substrate / substrate_depth_m
KEYWORD(conduction, Conduction, "animal_parameters", "conduction",
        "tracy_hemisphere (Eqs. 6, 7) or uniform_heat_generation (Bird, Stewart and Lightfoot 1960)", tracy_hemisphere)
// Tracy's k_t = 0.07 cal/(cm min K) (Chato 1966), x 4.184 / (0.01 x 60)
NUMBER(tissue_conductivity_W_m_K, "animal_parameters", "conduction", "tissue thermal conductivity k_t (W/(m K))",
       0.48813, POSITIVE)
// Tracy Eqs. 12, 13 as printed: A_sphere = 5.15 V^0.667, (A_s + A_v) = 12.39 W^0.559, J their
// ratio, "roughly 2.4"; evaluated as the constant 2.4
NUMBER(conduction_correction, "animal_parameters", "conduction",
       "tracy_hemisphere: Tracy's surface to volume correction J", 2.4, ANY)
// A_c is not given by Tracy; A_c = 3.1 W^(2/3) cm2 reproduces his Table 3 (rms 0.02 C)
NUMBER(area_core_coefficient_cm2, "animal_parameters", "conduction",
       "tracy_hemisphere: A_c = coefficient W^exponent cm2 (fitted to Tracy's Table 3)", 3.1, ANY)
NUMBER(area_core_exponent, "animal_parameters", "conduction", "tracy_hemisphere: exponent of A_c", 2.0 / 3.0, ANY)
// NicheMapR's default
NUMBER(substrate_conductivity_W_m_K, "environment_conditions", "conduction",
       "uniform_heat_generation: substrate thermal conductivity (W/(m K)); environment column overrides; in "
       "water from a microclimate, that of the water at its temperature (water_properties)",
       0.5, ANY)
// NicheMapR's
NUMBER(substrate_depth_m, "environment_conditions", "conduction",
       "uniform_heat_generation: depth of substrate conduction (m)", 0.025, POSITIVE)
NUMBER(substrate_soil_node, "environment_conditions", "conduction",
       "with a NicheMapR micro output and no behaviour: the soil depth of the ground at the surface, as an index "
       "into the micro output's depths (1 = the surface)",
       1.0, ANY)
NUMBER(solar_diffuse_fraction, "environment_conditions", "radiation",
       "with a NicheMapR micro output: the fraction of the global solar radiation that is diffuse", 0.15, ANY)
// given or not (NaN): a value of an old file's -999 is no longer "not given"
NUMBER(latitude_deg, "environment_conditions", "deb",
       "latitude of the site (degrees, negative south; NA = not given): the hemisphere of the breeding "
       "season (deb_breeding_start); from a NicheMapR micro output",
       NAN, RANGE(-90.0, 90.0, true, true))
// ---------------- heat storage ----------------
// Tracy gives no c_p: NicheMapR's ectotherm model value
NUMBER(specific_heat_J_kg_K, "animal_parameters", "conduction", "specific heat of the body (J/(kg K))", 3073.0,
       POSITIVE)
// ---------------- thermal layers, blood flow and appendages (Tracy 1982) ----------------
// core_shell: the two-layer lumped model of Tracy 1982, Fig. 4 (Porter et al. 1973)
KEYWORD(thermal_layers, ThermalLayers, "animal_parameters", "layers",
        "core (one node, a skin of no heat capacity) or core_shell (a shell node with its own heat capacity "
        "between the core and the skin; Tracy 1982 Fig. 4)",
        core)
// assumed
NUMBER(shell_mass_fraction, "animal_parameters", "layers", "core_shell: the shell's part of the body mass", 0.2, ANY)
NUMBER(shell_position, "animal_parameters", "layers",
       "core_shell: the shell node's place on the conduction path from the core (0) to the skin (1)", 0.5, ANY)
// q_b = m_b c_b (T_1 - T_2) (Tracy 1982, Eq. 9)
NUMBER(blood_flow_heating_g_kg_s, "animal_parameters", "layers",
       "blood flow core - shell (core_shell) or core - skin (core) while the outer node is warmer than the "
       "core, per kg body mass (g/(kg s)); 0 = none",
       0.0, AT_LEAST_ZERO)
NUMBER(blood_flow_cooling_g_kg_s, "animal_parameters", "layers",
       "the same while the outer node is cooler than the core (g/(kg s))", 0.0, AT_LEAST_ZERO)
// assumed: whole blood
NUMBER(blood_specific_heat_J_kg_K, "animal_parameters", "layers", "specific heat of blood (J/(kg K))", 3600.0, ANY)
KEYWORD(skin_regions, SkinRegions, "animal_parameters", "layers",
        "one (the exposed skin at one temperature) or by_medium (at the water surface, the skin in the air and "
        "the submerged skin as two surfaces, each with its share of the core-to-skin conductance and blood flow)",
        one)
// Tracy et al. 1980; Tracy 1982, Fig. 6; limbs as cylinders of appendage_diameter_m
KEYWORD(appendages, Appendages, "animal_parameters", "layers",
        "none or limbs (a node of its own, exchanging heat with the environment and with the core; Tracy 1982 "
        "Fig. 6)",
        none)
NUMBER(appendage_area_fraction, "animal_parameters", "layers", "limbs: their part of the total area", 0.0, ANY)
NUMBER(appendage_mass_fraction, "animal_parameters", "layers", "limbs: their part of the body mass", 0.0, ANY)
NUMBER(appendage_diameter_m, "animal_parameters", "layers", "limbs: diameter of a limb, the convection length (m)", 0.0,
       ANY)
NUMBER(appendage_tissue_conductance_W_K, "animal_parameters", "layers",
       "limbs: tissue conductance between the core and the limbs (W/K)", 0.0, AT_LEAST_ZERO)
NUMBER(blood_flow_appendage_heating_g_kg_s, "animal_parameters", "layers",
       "limbs: blood flow core - limbs while the limbs are warmer than the core, per kg body mass (g/(kg s))", 0.0,
       AT_LEAST_ZERO)
NUMBER(blood_flow_appendage_cooling_g_kg_s, "animal_parameters", "layers",
       "limbs: the same while the limbs are cooler than the core (g/(kg s))", 0.0, AT_LEAST_ZERO)
// ---------------- radiation (Tracy Eqs. 5 and 6) ----------------
// a_i, Fig. 9
NUMBER(solar_absorptivity, "animal_parameters", "radiation", "solar absorptivity", 0.86, FRACTION)
// alpha
NUMBER(longwave_absorptivity, "animal_parameters", "radiation", "thermal (long-wave) absorptivity", 0.97, FRACTION)
// epsilon
NUMBER(longwave_emissivity, "animal_parameters", "radiation", "thermal emissivity", 0.97, FRACTION)
// F
NUMBER(view_factor, "animal_parameters", "radiation", "view factor F of the exposed skin to the environment", 0.9,
       FRACTION)
// R_g = epsilon_g sigma T_g^4; Tracy 1982, Eq. D7, takes 1 - r
NUMBER(ground_emissivity, "environment_conditions", "radiation",
       "emissivity of the ground where its long-wave radiation is computed from the substrate temperature (1 = "
       "black body; Tracy 1982 D7: 1 - ground reflectivity)",
       1.0, FRACTION)
// Brunt 1932 (as Tracy 1976); Brutsaert 1975 (as Tracy 1982, Eq. D8)
KEYWORD(sky_radiation, SkyRadiation, "run_settings", "radiation",
        "the clear sky where the environment gives none: brunt (Brunt 1932) or brutsaert (Brutsaert 1975)", brunt)
// ---------------- convection ----------------
// tracy_frog: Tracy Eqs. 14, 15, Fig. 10, length L_sv. mixed: NicheMapR's ectotherm model, Nu by
// shape (McAdams 1954; Bird, Stewart and Lightfoot 1960; cylinders Churchill and Chu 1975, Churchill and
// Bernstein 1977), (Nu_free^3 + Nu_forced^3)^(1/3)
// (Bird, Stewart and Lightfoot 2002), all as cited there; Sh by the Colburn analogy; length: cube root
// of the volume
KEYWORD(convection, Convection, "animal_parameters", "convection",
        "tracy_frog (Eqs. 14, 15) or mixed (free and forced by shape)", tracy_frog)
// turbulence in the field
NUMBER(convection_enhancement, "environment_conditions", "convection",
       "multiplier of the forced-convection coefficients", 1.0, ANY)
// Kowalski and Mitchell 1976; Tracy 1982, Eq. 5; for 0.5 <= z / L < 100, sparse vegetation
KEYWORD(turbulence, Turbulence, "environment_conditions", "convection",
        "none or kowalski_mitchell (forced convection times 1.64 - 0.134 ln(z/L) at the animal's height z; Tracy "
        "1982 Eq. 5)",
        none)
NUMBER(height_above_ground_m, "animal_parameters", "convection",
       "kowalski_mitchell: height z of the animal above the ground (m)", 0.01, ANY)
// Tracy's correlations go to zero in still air
FLAG(convection_floor, "run_settings", "convection", "tracy_frog: free convection as a lower bound (still air)", true)
NUMBER(reynolds_transition, "animal_parameters", "convection",
       "tracy_frog: Reynolds number between the two correlations", 2000.0, ANY)
NUMBER(sherwood_a_low, "animal_parameters", "convection", "tracy_frog: Sh = a Re^b, a for low Re", 0.760, ANY)
NUMBER(sherwood_b_low, "animal_parameters", "convection", "tracy_frog: b for low Re", 0.500, ANY)
NUMBER(sherwood_a_high, "animal_parameters", "convection", "tracy_frog: a for high Re", 0.216, ANY)
NUMBER(sherwood_b_high, "animal_parameters", "convection", "tracy_frog: b for high Re", 0.667, ANY)
NUMBER(nusselt_c_low, "animal_parameters", "convection", "tracy_frog: Nu = c Re^d, c for low Re", 0.880, ANY)
NUMBER(nusselt_d_low, "animal_parameters", "convection", "tracy_frog: d for low Re", 0.500, ANY)
NUMBER(nusselt_c_high, "animal_parameters", "convection", "tracy_frog: c for high Re", 0.258, ANY)
NUMBER(nusselt_d_high, "animal_parameters", "convection", "tracy_frog: d for high Re", 0.667, ANY)
// ---------------- evaporation (Tracy Eq. 3) ----------------
// Tracy: all of A_s
NUMBER(skin_wet_fraction, "animal_parameters", "evaporation", "fraction of the exposed skin evaporating as free water",
       1.0, FRACTION)
// 0 for frogs and newts
NUMBER(skin_resistance_s_m, "animal_parameters", "evaporation",
       "skin resistance to vapour, in series with the boundary layer (s/m)", 0.0, AT_LEAST_ZERO)
KEYWORD(skin_humidity, SkinHumidity, "run_settings", "evaporation",
        "water_potential (Kelvin equation) or saturated (Tracy)", water_potential)
// eyes: NicheMapR's ectotherm model
NUMBER(eyes_area_fraction, "animal_parameters", "evaporation", "eye area / total area", 0.0, FRACTION)
NUMBER(eyes_open_min_C, "animal_parameters", "evaporation", "eyes open (evaporate) above this core temperature (C)",
       -100.0, ANY)
NUMBER(eyes_open_max_C, "animal_parameters", "evaporation", "eyes open below this core temperature (C)", 100.0, ANY)
// ---------------- metabolism and respiration (Tracy Eq. 7: M(T_c, W), L V (rho_l - rho_a)) ----------------
// Tracy neglects both (they nearly cancel). Metabolism: Andrews and Pough (1985), as cited in
// NicheMapR, O2 (ml/h) = coefficient mass_g^mass_exponent 10^(temperature_coefficient T);
// respiration: NicheMapR's ectotherm model
KEYWORD(metabolism, Metabolism, "run_settings", "metabolism",
        "metabolic heat: auto (that of the energy budget when deb runs, else allometric), allometric (Andrews and "
        "Pough 1985, the parameters below), deb (that of the energy budget) or none",
        auto)
NUMBER(metabolic_coefficient_ml_h, "animal_parameters", "metabolism",
       "oxygen consumption of 1 g at 0 C (ml/h); O2 = coefficient x mass_g^mass_exponent x "
       "10^(temperature_coefficient x T) (Andrews and Pough 1985)",
       0.013, ANY)
NUMBER(metabolic_mass_exponent, "animal_parameters", "metabolism", "exponent of body mass in the oxygen consumption",
       0.8, ANY)
NUMBER(metabolic_temperature_coefficient_per_C, "animal_parameters", "metabolism",
       "temperature coefficient of the oxygen consumption (log10 per C)", 0.038, ANY)
FLAG(respiration, "run_settings", "metabolism", "include respiratory water and heat loss", true)
// NicheMapR's F_O2
NUMBER(oxygen_extraction_percent, "animal_parameters", "metabolism", "oxygen extraction efficiency (%)", 20.0,
       RANGE(0.0, 100.0, false, true))
NUMBER(respiratory_quotient, "animal_parameters", "metabolism", "respiratory quotient", 0.8, ANY)
// T_ex = T_a + f (T_c - T_a) (Welch and Tracy 1977; Tracy 1982, Eq. 14)
NUMBER(exhaled_temperature_fraction, "animal_parameters", "metabolism",
       "exhaled air saturated at T_a + f (T_c - T_a): 1 at the core temperature, below 1 cooled by the nasal "
       "passages",
       1.0, FRACTION)
// ---------------- water balance (Tracy Eqs. 1, 2, 4, 19) ----------------
// specific_hydration: psi = psi_full + ln(hydration) / s, of NicheMapR's ectotherm model
KEYWORD(water_potential, WaterPotential, "animal_parameters", "water",
        "polynomial (Tracy Eq. 19) or specific_hydration (ln of hydration)", polynomial)
// Tracy Eq. 19 as printed (p. 305; suction in bars, theta = hydration %):
//   Psi = -0.000284802 theta^3 + 0.0773427 theta^2 - 7.03223 theta + 0.0214809
// evaluated with c0 = 214.809 (a misprint: only it reproduces Fig. 15 and the text's 97% -> 500 mb,
// 85% -> 1000 mb, 76% -> 2000 mb, 70% -> 4000 mb)
NUMBERS(water_potential_polynomial_bar, "animal_parameters", "water",
        "polynomial: suction (bar) = c0 + c1 h + c2 h^2 + c3 h^3, h = hydration (%)",
        "214.809, -7.03223, 0.0773427, -0.000284802")
NUMBER(water_potential_full_J_kg, "animal_parameters", "water",
       "specific_hydration: water potential at full hydration (J/kg)", -707.0, ANY)
NUMBER(specific_hydration_per_J_kg, "animal_parameters", "water",
       "specific_hydration: s, d(psi) = d(m) / (s m) (1/(J/kg))", 0.000304, ANY)
// Tracy's g / (cm2 min mb) x 1e-3 / (1e-4 x 60 x 0.1); Tracy: 1.3e-5
NUMBER(uptake_conductance_warm_kg_s_per_m4, "animal_parameters", "water",
       "skin hydraulic conductance K_frog at warm core temperature (kg/(m2 s J/kg) = kg s/m4); 0 = no liquid uptake",
       2.16667e-5, ANY)
// Tracy: 4.0e-6
NUMBER(uptake_conductance_cold_kg_s_per_m4, "animal_parameters", "water", "K_frog at cold core temperature (kg s/m4)",
       6.66667e-6, ANY)
NUMBER(uptake_warm_C, "animal_parameters", "water", "core temperature (C) at and above which the warm K_frog applies",
       12.0, ANY)
NUMBER(uptake_cold_C, "animal_parameters", "water", "core temperature (C) at and below which the cold K_frog applies",
       6.0, ANY)
// r_0 of Eq. 2: disk, pi r_0^2 = A_v (reproduces Tracy's Table 6 and Fig. 18); printed,
// r_0 = sqrt(A_v / (2 pi))
KEYWORD(uptake_radius, UptakeRadius, "run_settings", "water",
        "disk (pi r0^2 = A_v, reproduces Tracy) or printed (Eq. 2 as printed)", disk)
// k_soil and D of Eq. 2 where the environment gives none. campbell (Campbell 1985; Campbell and
// Norman 1998 Table 9.1): theta = theta_s (psi_e / psi)^(1/b), k_soil = K_s (psi_e / psi)^(2 + 3/b),
// D = k_soil b |psi| / (rho_w theta) (Tracy Eq. I-9), theta_s = 1 - bulk / mineral density
KEYWORD(soil_hydraulics, SoilHydraulics, "run_settings", "water", "campbell (Campbell 1985) or skin_limited", campbell)
// defaults: sandy loam
NUMBER(soil_air_entry_J_kg, "environment_conditions", "water", "campbell: air-entry potential (J/kg)", -1.5, ANY)
NUMBER(soil_campbell_b, "environment_conditions", "water", "campbell: b", 3.1, ANY)
NUMBER(soil_saturated_conductivity_kg_s_per_m3, "environment_conditions", "water",
       "campbell: saturated conductivity (kg s/m3)", 7.2e-4, ANY)
NUMBER(soil_bulk_density_Mg_m3, "environment_conditions", "water", "campbell: bulk density (Mg/m3)", 1.3, ANY)
NUMBER(soil_mineral_density_Mg_m3, "environment_conditions", "water", "campbell: mineral density (Mg/m3)", 2.56, ANY)
FLAG(urination, "animal_parameters", "water",
     "void excess water once fully hydrated (Tracy); false: a full body does not take it up", true)
// Tracy: 35% desiccation is lethal
NUMBER(hydration_lethal, "animal_parameters", "water", "lethal body mass / standard mass", 0.65,
       RANGE(0.0, 1.0, true, false))
// ---------------- behaviour (transient runs from a microclimate) ----------------
// behaviour/behaviour.h
TEXT(microhabitat, "animal_parameters", "place",
     "the usual place, where the animal is without a reason to move: surface, water, retreat_open_<d>cm or "
     "retreat_shade_<d>cm",
     "surface")
NUMBER(shade_percent, "animal_parameters", "place", "the usual shade at the surface (%)", 0.0,
       RANGE(0.0, 100.0, true, true))
NUMBER(water_depth_fraction, "animal_parameters", "place",
       "the usual depth in water, as a fraction of the pond depth: 0 at the surface (partly emerged, "
       "submerged_fraction), 1 at the bottom",
       0.0, FRACTION)
KEYWORDS(active_places, ActivePlace, "animal_parameters", "behaviour",
         "places the animal can be in when active, in the order tried: surface and/or water (target_range rules)",
         "surface")
NUMBERS(water_depth_range, "animal_parameters", "behaviour",
        "in water: the shallowest and the deepest depth fractions the animal reaches (0 surface, 1 bottom); "
        "equal = no thermoregulation in water",
        "0.0, 1.0")
FLAG(enters_water_under_ice, "animal_parameters", "behaviour",
     "whether the animal can enter or leave the water of a pond while ice covers it (water_ice_m), as an "
     "aquatic animal can; false: an animal elsewhere waits until the ice melts, one in the water stays",
     false)
KEYWORDS(regulation, Regulation, "run_settings", "behaviour",
         "what the animal regulates by choosing its place every hour (needs a microclimate): temperature (its "
         "body temperature in the target range) and/or water (its hydration above the voluntary minimum); none "
         "given = no behaviour",
         "")
// defaults: the default lizard of NicheMapR's ectotherm model
NUMBER(temperature_preferred_C, "animal_parameters", "behaviour", "preferred body temperature T_pref (C)", 30.0, ANY)
NUMBER(temperature_voluntary_min_C, "animal_parameters", "behaviour", "voluntary minimum body temperature (C)", 24.0,
       ANY)
NUMBER(temperature_voluntary_max_C, "animal_parameters", "behaviour", "voluntary maximum body temperature (C)", 34.0,
       ANY)
// target range: T_pref - (1 - p)(T_pref - VT_min) to T_pref + (1 - p)(VT_max - T_pref)
NUMBER(temperature_precision, "animal_parameters", "behaviour",
       "precision p of the target range: 1 = as close to T_pref as possible, 0 = move only at the voluntary "
       "limits",
       0.0, FRACTION)
NUMBER(hydration_voluntary_min, "animal_parameters", "behaviour", "voluntary minimum body mass / standard mass", 0.85,
       ANY)
NUMBER(hydration_resume, "animal_parameters", "behaviour",
       "after falling below the minimum, regulate until this body mass / standard mass", 0.95, ANY)
KEYWORD(regulation_priority, RegulationPriority, "animal_parameters", "behaviour",
        "need satisfied first when not both can be: hydration or temperature", hydration)
KEYWORD(wet_ground, WetGround, "run_settings", "drinking",
        "the ground at the surface: none (the soil water potential of the environment) or water_available (in the "
        "hours with water available at the surface by drinking_water, a > 0, the soil water potential is 0: rain, "
        "dew or puddles the skin takes up)",
        none)
// physiology/drinking.h
KEYWORD(drinking, Drinking, "run_settings", "drinking",
        "none, rate (a flux of water into the body, Eq. 1, at drinking_rate_per_h times the water available, where "
        "there is water to drink) or refill (at each environment time where there is water, the deficit drunk at "
        "once, times the water available; after NicheMapR)",
        none)
NUMBER(drinking_rate_per_h, "animal_parameters", "drinking",
       "rate: maximum drinking rate, as a fraction of the standard mass per hour (times the water available; "
       "falls to 0 over the last 1% of hydration)",
       0.5, AT_LEAST_ZERO)
NUMBER(drinking_hydration_start, "animal_parameters", "drinking",
       "thirst: the animal drinks when its hydration is below this, until full (with its body temperature at "
       "or above CT_min)",
       0.95, ANY)
KEYWORDS(drinking_water, DrinkingWater, "environment_conditions", "drinking",
         "when there is water to drink at the surface (any of): always; rain (while the rain of the last "
         "drinking_rain_h is at least drinking_rain_mm); dew (from an hour with dew until "
         "drinking_dew_h after; the DEW of a micro output, or the ground at or below the dew point of the "
         "air); hours (the hours of the day drinking_hours); given (drinking_water_available). In the water "
         "always, in retreats never",
         "always")
NUMBER(drinking_rain_mm, "environment_conditions", "drinking",
       "rain: the rain of the last drinking_rain_h that leaves water to drink (mm; any rain above 0 "
       "at 0)",
       1.0, AT_LEAST_ZERO)
NUMBER(drinking_rain_h, "environment_conditions", "drinking",
       "rain: the hours over which the rain is summed, and so how long its water lasts (h)", 24.0, AT_LEAST_ZERO)
NUMBER(drinking_dew_h, "environment_conditions", "drinking",
       "dew: the hours the dew lasts after the last hour with dew (h)", 2.0, AT_LEAST_ZERO)
NUMBERS(drinking_hours, "environment_conditions", "drinking",
        "hours: the hours of the day (0-23, the environment's hour, else from the start) with water to drink, e.g. 5, "
        "6, 7, 8 (dew at dawn)",
        "5, 6, 7, 8")
NUMBER(drinking_water_available, "environment_conditions", "drinking",
       "given: the water available at the surface, 0-1 (one value, or one per hour from R or the column of an "
       "environment table); NA = not given",
       NAN, FRACTION)
KEYWORDS(refuges, Refuge, "animal_parameters", "behaviour",
         "refuges the animal can use, in the order it tries them: soil (the retreats) and water (needs the water "
         "temperature in the microclimate); none given = no refuges",
         "soil")
// NicheMapR's default soil depths: 2.5 to 200 cm
NUMBERS(retreat_depths_cm, "animal_parameters", "behaviour",
        "soil depths of the retreats the animal can use (cm), each a depth of the microclimate (DEP of the micro "
        "output); empty (the default) = every depth below the surface; no retreats: refuges without soil",
        "")
KEYWORDS(retreat_ground, RetreatGround, "animal_parameters", "behaviour",
         "the ground over the retreats: open and/or shaded, in the order tried at each depth", "open")
NUMBER(submerged_fraction, "animal_parameters", "behaviour",
       "in water at the surface: fraction of the total area under water (the rest is in air); deeper, all of it", 1.0,
       FRACTION)
NUMBERS(temperature_water_profile_C, "environment_conditions", "pond",
        "the water temperature of the pond at evenly spaced depth fractions (0 surface to 1 bottom), an hour x "
        "point matrix: a run of aquaclim (run_aqua()) or measured temperatures (one point = uniform water, two "
        "= surface and bottom); the temperature at a depth is linear between its points; none = no pond",
        "")
NUMBERS(water_depth_cm, "environment_conditions", "pond",
        "the depth of the pond, one per hour (cm; 0 = dry); none = always water", "")
NUMBERS(water_ice_m, "environment_conditions", "pond",
        "the ice on the pond, one per hour (m; a run of aquaclim gives it): while there is ice, an animal elsewhere "
        "enters the water only if it can (enters_water_under_ice); none = no ice",
        "")
NUMBER(water_speed_m_s, "environment_conditions", "pond", "in water: speed of the water past the animal (m/s)", 0.01,
       AT_LEAST_ZERO)
KEYWORD(water_light, WaterLight, "run_settings", "pond",
        "the sunlight on the submerged body: none (none reaches it) or attenuated (the light at the depth of the "
        "body, exp(-K_d z), K_d = water_light_attenuation_per_m; at the surface the submerged part has the full "
        "sunlight)",
        none)
NUMBER(water_light_attenuation_per_m, "environment_conditions", "pond",
       "water_light = attenuated: the attenuation coefficient of the light in the water, K_d (1/m; clear water "
       "small, turbid or coloured water large); NA = not given",
       NAN, ANY)
KEYWORD(water_properties, WaterProperties, "run_settings", "pond",
        "the properties of liquid water in the heat exchange with the water: polynomials or reference (Kell 1975 "
        "density and expansion, Kestin et al. 1978 viscosity, Ramires et al. 1995 conductivity, Jamieson et al. "
        "1969 specific heat)",
        polynomials)
// behaviour/behaviour.h; thresholds: Kearney and Porter 2020
KEYWORD(behaviour_active, BehaviourActive, "animal_parameters", "behaviour",
        "rules in the active periods, which say whether the animal stays at the surface (and how) or shelters: "
        "target_range (predicted options kept in a target range) or thresholds (thresholds on the steady state, "
        "NicheMapR's thermoregulation)",
        target_range)
KEYWORD(behaviour_shelter, BehaviourShelter, "animal_parameters", "behaviour",
        "which refuge when the animal shelters: first_in_range (the first refuge in the target range and above the "
        "hydration target), wettest (the highest soil water potential, the water 0, between CT_min and CT_max) or "
        "thresholds (the shallowest soil between CT_min and CT_max - (CT_max - VT_max)/2, NicheMapR's; no water)",
        first_in_range)
KEYWORDS(active_periods, ActivePeriod, "animal_parameters", "behaviour",
         "periods in which the animal can be at the surface: day, twilight and/or night (threshold rules: "
         "twilight alone, at every hour); none given = never",
         "day, twilight, night")
// defaults: the default lizard of NicheMapR's ectotherm model
NUMBER(temperature_basking_min_C, "animal_parameters", "behaviour",
       "threshold rules: T_B_min, below it the animal leaves the surface (C)", 17.5, ANY)
NUMBER(temperature_emergence_min_C, "animal_parameters", "behaviour",
       "threshold rules: T_RB_min, an animal in a colder burrow stays there (C)", 17.5, ANY)
NUMBER(temperature_critical_min_C, "animal_parameters", "behaviour",
       "critical minimum CT_min (C): threshold rules, lower limit of the burrow soil; wettest shelter, lower "
       "limit of the refuges",
       6.0, ANY)
NUMBER(temperature_critical_max_C, "animal_parameters", "behaviour",
       "critical maximum CT_max (C): threshold rules, burrow soil below CT_max - (CT_max - VT_max)/2; wettest "
       "shelter, upper limit of the refuges",
       40.0, ANY)
NUMBER(shade_step_percent, "run_settings", "behaviour", "threshold rules: steps in which shade is added (%)", 3.0, ANY)
// ---------------- dynamic energy budget (src/deb/) ----------------
// The standard DEB model (Kooijman 2010). Names: deb_ + the Add-my-Pet and DEBtool symbol, in
// Add-my-Pet units (cm, J, d, K; rates at T_ref). Defaults: Eulamprus quoyii of Add-my-Pet
// (allStat, accepted 2017).
KEYWORD(deb, DebModel, "run_settings", "deb",
        "the energy budget (growth, reproduction, metabolic heat and body mass): none, std (the standard DEB "
        "model) or romoli (the standard model with the metamorphosis climax, in which the tadpole does not feed "
        "and recycles structure into reserve at constant reserve density, and kappa(T) from birth to the end of "
        "the climax; Romoli et al. 2025)",
        none)
KEYWORD(feeding, Feeding, "run_settings", "deb",
        "how food is assimilated: direct (while foraging), stomach (food passes through a stomach, which empties "
        "in proportion to its content, so the animal assimilates while not foraging; Kooijman 2010 section 7.3.1) "
        "or stomach_nichemapr (NicheMapR's: the stomach empties at the full rate {p_Am} L^2 / kap_X while it holds "
        "food)",
        direct)
KEYWORD(deb_start, DebStart, "run_settings", "deb",
        "initial state: egg, birth, puberty (reached at constant food f) or given", birth)
// e = [E] / [E_m]
NUMBER(deb_reserve_scaled_initial, "run_settings", "deb", "given start: scaled reserve density e", 1.0, AT_LEAST_ZERO)
NUMBER(deb_structure_initial_cm3, "run_settings", "deb", "given start: structural volume V (cm3)", 0.5, POSITIVE)
NUMBER(deb_maturity_initial_J, "run_settings", "deb",
       "given start: maturity E_H (J); NA = not given: E_H^b (after deb_zoom)", NAN, AT_LEAST_ZERO)
NUMBER(deb_reproduction_initial_J, "run_settings", "deb", "given start: reproduction buffer E_R (J)", 0.0,
       AT_LEAST_ZERO)
NUMBER(deb_stomach_initial_J, "run_settings", "deb", "initial food energy in the stomach E_s (J)", 0.0, AT_LEAST_ZERO)
// f = deb_f X / (X + K), X of the place where the animal forages
NUMBER(deb_f, "environment_conditions", "deb",
       "f: scaled functional response (usually 0-1; above 1, food better than the reference f = 1 of the "
       "parameters, as the f of an Add-my-Pet data set), a multiplier of X / (X + K): the animal assimilates "
       "(with a stomach, eats) at f = deb_f X / (X + K)",
       1.0, AT_LEAST_ZERO)
NUMBER(deb_X, "environment_conditions", "deb",
       "X: food density where the animal forages (in the units of deb_K; inf = unlimited, f = deb_f), for the "
       "places not given below; hourly: a column of the environment or a value of the microclimate",
       INFINITY, UNLIMITED)
NUMBER(deb_X_surface, "environment_conditions", "deb", "X at the surface; NA = deb_X", NAN, UNLIMITED)
NUMBER(deb_X_retreat, "environment_conditions", "deb", "X in the retreats; NA = deb_X", NAN, UNLIMITED)
NUMBER(deb_X_water, "environment_conditions", "deb", "X in the water; NA = deb_X", NAN, UNLIMITED)
NUMBER(deb_K, "animal_parameters", "deb",
       "K: half-saturation coefficient of the functional response X / (X + K), in the units of deb_X (times "
       "deb_zoom)",
       1.0, POSITIVE)
NUMBER(deb_p_Am, "animal_parameters", "deb", "{p_Am}: maximum surface-specific assimilation rate (J/(cm2 d))", 168.6566,
       POSITIVE)
NUMBER(deb_v, "animal_parameters", "deb", "v: energy conductance (cm/d)", 0.028335, POSITIVE)
NUMBER(deb_kap, "animal_parameters", "deb", "kap: allocation fraction to soma", 0.85208, RANGE(0.0, 1.0, false, false))
NUMBER(deb_kap_R, "animal_parameters", "deb",
       "kap_R: reproduction efficiency (the buffer keeps kap_R of the allocation, the rest is dissipated)", 0.95,
       RANGE(0.0, 1.0, false, true))
NUMBER(deb_kap_X, "animal_parameters", "deb", "kap_X: digestion efficiency of food to reserve", 0.85,
       RANGE(0.0, 1.0, false, false))
NUMBER(deb_kap_P, "animal_parameters", "deb", "kap_P: faecation efficiency of food to faeces", 0.1, ANY)
NUMBER(deb_p_M, "animal_parameters", "deb", "[p_M]: volume-specific somatic maintenance (J/(cm3 d))", 50.3024, POSITIVE)
NUMBER(deb_p_T, "animal_parameters", "deb", "{p_T}: surface-specific somatic maintenance (J/(cm2 d))", 0.0,
       AT_LEAST_ZERO)
NUMBER(deb_k_J, "animal_parameters", "deb", "k_J: maturity maintenance rate coefficient (1/d)", 0.002, AT_LEAST_ZERO)
NUMBER(deb_E_G, "animal_parameters", "deb", "[E_G]: specific cost for structure (J/cm3)", 7827.881, POSITIVE)
NUMBER(deb_E_Hb, "animal_parameters", "deb", "E_Hb: maturity at birth (J)", 846.1, POSITIVE)
NUMBER(deb_E_Hp, "animal_parameters", "deb", "E_Hp: maturity at puberty (J)", 14380.0, ANY)
NUMBER(deb_E_Hj, "animal_parameters", "deb",
       "E_Hj: maturity at metamorphosis (J), for the stage larva of a life cycle (birth to E_Hj); 0 = none; "
       "romoli: the end of the climax (Gosner stage 46)",
       0.0, ANY)
// Romoli et al. 2025; kap_V is not reported by them: 0.8 is the Add-my-Pet value of the hex model
// (Llandres et al. 2015)
NUMBER(deb_E_Hc, "animal_parameters", "deb",
       "romoli: E_H^GS42, maturity at the start of the metamorphosis climax (Gosner stage 42), J", 0.0, ANY)
NUMBER(deb_kap_V, "animal_parameters", "deb",
       "romoli: kap_V, efficiency of the conversion of tadpole structure to reserve during the climax", 0.8,
       RANGE(0.0, 1.0, false, true))
NUMBER(deb_b_N, "animal_parameters", "deb",
       "romoli: b_N, strength of the temperature effect on kappa from birth to the end of the climax (0 = none)", 0.0,
       ANY)
NUMBER(deb_h_a, "animal_parameters", "deb", "h_a: Weibull ageing acceleration (1/d2)", 1.118e-8, ANY)
NUMBER(deb_s_G, "animal_parameters", "deb", "s_G: Gompertz stress coefficient", 1.0e-4, ANY)
NUMBER(deb_E_0, "animal_parameters", "deb", "E_0: initial reserve of an egg (J); 0 = computed so that e at birth is f",
       0.0, ANY)
NUMBER(deb_zoom, "animal_parameters", "deb",
       "zoom factor of the covariation rules: a bigger (above 1) or smaller version of the species, {p_Am} (so "
       "{p_Xm}) and deb_K times it, the maturity thresholds times its cube, a given E_0 times its fourth power; 1 = "
       "as the parameters give it",
       1.0, POSITIVE)
NUMBER(deb_del_M, "animal_parameters", "deb", "del_M: shape coefficient, physical length = L / del_M", 0.21957,
       POSITIVE)
// 20 C
NUMBER(deb_T_ref, "animal_parameters", "deb", "T_ref: reference temperature of the rates (K)", 293.15, ANY)
NUMBER(deb_T_A, "animal_parameters", "deb", "T_A: Arrhenius temperature (K)", 8817.0, ANY)
// 6 C
NUMBER(deb_T_L, "animal_parameters", "deb", "T_L: lower boundary of the thermal tolerance range (K)", 279.15, ANY)
// 33 C
NUMBER(deb_T_H, "animal_parameters", "deb", "T_H: upper boundary of the thermal tolerance range (K)", 306.15, ANY)
NUMBER(deb_T_AL, "animal_parameters", "deb", "T_AL: Arrhenius temperature for the decline below T_L (K); 0 = none",
       20000.0, ANY)
NUMBER(deb_T_AH, "animal_parameters", "deb", "T_AH: Arrhenius temperature for the decline above T_H (K); 0 = none",
       20000.0, ANY)
KEYWORD(deb_ageing_death, AgeingDeath, "run_settings", "deb",
        "death from ageing: none (the survival probability S is an output only) or median (the animal dies when S "
        "falls below 0.5, the median life span, as DEBtool's get_t50 defines it; the run stops with stop_reason "
        "ageing)",
        none)
// tempcorr: Lika and Kooijman 2019; tempcorr_old: Sharpe and DeMichele 1977
KEYWORD(deb_c_T, TemperatureCorrection, "run_settings", "deb",
        "temperature correction factor c_T: tempcorr (DEBtool since 2019, used for Add-my-Pet: the decline below "
        "T_L only under T_ref, above T_H only over it) or tempcorr_old (DEBtool's former function: both declines "
        "at every temperature)",
        tempcorr)
NUMBER(deb_d_V, "animal_parameters", "deb", "d_V: specific density of structure (g dry/cm3)", 0.3, ANY)
NUMBER(deb_d_E, "animal_parameters", "deb", "d_E: specific density of reserve and reproduction buffer (g dry/cm3)", 0.3,
       ANY)
NUMBER(deb_d_X, "animal_parameters", "deb", "d_X: specific density of food (g dry/cm3); the rest of the food is water",
       0.3, RANGE(0.0, 1.0, false, true))
NUMBER(deb_mu_X, "animal_parameters", "deb", "mu_X: chemical potential of food (J/C-mol)", 525000.0, ANY)
NUMBER(deb_mu_E, "animal_parameters", "deb", "mu_E: chemical potential of reserve (J/C-mol)", 550000.0, ANY)
NUMBER(deb_mu_V, "animal_parameters", "deb", "mu_V: chemical potential of structure (J/C-mol)", 500000.0, ANY)
NUMBER(deb_mu_P, "animal_parameters", "deb", "mu_P: chemical potential of faeces (J/C-mol)", 480000.0, ANY)
// n_N as DEBtool's get_N_waste: ammonia (aquatic animals, amphibians in water), urea (amphibians,
// mammals), uric acid (reptiles, birds, insects)
NUMBERS(deb_n_X, "animal_parameters", "deb", "n_X: chemical indices of C, H, O and N of food", "1.0, 1.8, 0.5, 0.15")
NUMBERS(deb_n_E, "animal_parameters", "deb", "n_E: chemical indices of C, H, O and N of reserve", "1.0, 1.8, 0.5, 0.15")
NUMBERS(deb_n_V, "animal_parameters", "deb", "n_V: chemical indices of C, H, O and N of structure",
        "1.0, 1.8, 0.5, 0.15")
NUMBERS(deb_n_P, "animal_parameters", "deb", "n_P: chemical indices of C, H, O and N of faeces", "1.0, 1.8, 0.5, 0.15")
NUMBERS(deb_n_N, "animal_parameters", "deb",
        "n_N: chemical indices of C, H, O and N of the nitrogenous waste: ammonia 0,3,0,1; urea 1,4,1,2; uric "
        "acid 1,0.8,0.6,0.8 (default)",
        "1.0, 0.8, 0.6, 0.8")
NUMBER(deb_h_N, "animal_parameters", "deb",
       "h_N: molar enthalpy of the nitrogenous waste (J/C-mol); 0 = that of ammonia, urea or uric acid, from n_N", 0.0,
       ANY)
// so that the heat of the mass balance matches the potentials
FLAG(deb_hydrogen_from_potential, "run_settings", "deb",
     "set the H index of food, reserve, structure and faeces from their chemical potentials (as NicheMapR's "
     "DEB functions with stoich_mode 0)",
     true)
// the stomach (feeding = stomach): Kooijman 2010, section 7.3.1; 350 J/cm3 is NicheMapR's [E_sm]
NUMBER(deb_E_sm, "animal_parameters", "deb",
       "stomach: [E_sm], its capacity in food energy per structural volume (J/cm3); food stays in it t_s = [E_sm] L "
       "kap_X / {p_Am} on average",
       350.0, POSITIVE)
NUMBER(deb_p_Xm, "animal_parameters", "deb",
       "stomach: {p_Xm}, the rate food enters it while foraging, a meal (J/cm2/d, at T_ref); higher than the mean "
       "maximum {p_Am} / kap_X (Kooijman 2010, section 7.3.1); 0 = computed as 10 {p_Am} / kap_X (NicheMapR's)",
       0.0, AT_LEAST_ZERO)
// satiation: at 0 a satiated animal would never be hungry again, or be satiated empty
NUMBER(deb_del_s0, "animal_parameters", "deb",
       "stomach: del_s0, the fraction of its capacity below which a satiated animal is hungry again and forages", 0.95,
       RANGE(0.0, 1.0, false, true))
NUMBER(deb_del_s1, "animal_parameters", "deb",
       "stomach: del_s1, the fraction of its capacity at which the animal is satiated and does not forage "
       "(threshold rules: and goes to its burrow unless its body temperature has reached T_pref and T_RB_min)",
       1.0, RANGE(0.0, 1.0, false, true))
NUMBER(deb_clutch_size, "animal_parameters", "deb", "eggs per clutch", 5.0, RANGE(1.0, INFINITY, true, false))
KEYWORD(deb_breeding_start, CueKind, "animal_parameters", "deb",
        "what opens the breeding season: always, day (deb_breeding_start_day), summer_solstice, autumn_equinox, "
        "winter_solstice, spring_equinox (their usual days, by the hemisphere of latitude_deg) or warm (the mean "
        "body temperature reaches deb_breeding_start_C); clutches are laid, pregnancies begin and batches are "
        "prepared only in it",
        always)
KEYWORD(deb_breeding_end, CueKind, "animal_parameters", "deb",
        "what closes the breeding season: never, day (deb_breeding_end_day), summer_solstice, autumn_equinox, "
        "winter_solstice, spring_equinox, cool (the mean body temperature falls below deb_breeding_end_C) or "
        "buffer_empty (the batch has emptied the reproduction buffer; the last, smaller batch is laid)",
        never)
NUMBER(deb_breeding_start_day, "animal_parameters", "deb", "deb_breeding_start = day: the day of the year (1-366)", 0.0,
       ANY)
NUMBER(deb_breeding_end_day, "animal_parameters", "deb", "deb_breeding_end = day: the day of the year (1-366)", 0.0,
       ANY)
NUMBER(deb_breeding_start_C, "animal_parameters", "deb",
       "deb_breeding_start = warm: the mean body temperature (C; NA = not given)", NAN, ANY)
NUMBER(deb_breeding_end_C, "animal_parameters", "deb",
       "deb_breeding_end = cool: the mean body temperature (C; NA = not given)", NAN, ANY)
NUMBER(deb_breeding_temperature_d, "animal_parameters", "deb",
       "the time scale of the mean body temperature of the warm and cool cues (d; exponential mean)", 1.0, POSITIVE)
KEYWORD(deb_batch, BatchRule, "animal_parameters", "deb",
        "the batch buffer: none (clutches from the reproduction buffer) or pecquerie (Pecquerie et al. 2009: in "
        "the season a batch is prepared from the buffer at their rate, and clutches come from the batch)",
        none)
KEYWORD(deb_batch_size, BatchSize, "animal_parameters", "deb",
        "when a batch is complete: clutch (deb_clutch_size eggs of E_0) or structure (deb_batch_J_cm3 per "
        "structural volume)",
        clutch)
NUMBER(deb_batch_J_cm3, "animal_parameters", "deb",
       "[E_B]: the energy of a batch per structural volume (J/cm3), with deb_batch_size = structure", 0.0, ANY)
NUMBER(deb_lambda, "animal_parameters", "deb",
       "lambda: the largest fraction of the year in which the animal breeds, in the batch's preparation rate "
       "(0: 1 when always breeding, else the length of a calendar season between two days; with "
       "deb_batch = pecquerie it must then be given for a season set otherwise)",
       0.0, FRACTION)
KEYWORD(deb_lambda_change, LambdaChange, "animal_parameters", "deb",
        "how lambda changes: none, or pregnancy (it falls by the fraction of the year spent pregnant, and is 0.1 "
        "when below 0; NicheMapR's rule)",
        none)
KEYWORD(deb_reproduction_mode, ReproductionMode, "animal_parameters", "deb",
        "oviparous (clutches laid as eggs) or viviparous (a litter ready in the season starts a pregnancy; the "
        "young develop at the mother's body temperature and are born at deb_young_birth_maturity_J where and when "
        "she can spawn)",
        oviparous)
NUMBER(deb_young_birth_maturity_J, "animal_parameters", "deb",
       "viviparous: the maturity of the young at birth (J; 0 = deb_E_Hb)", 0.0, AT_LEAST_ZERO)
KEYWORD(deb_reproduction, DebReproduction, "animal_parameters", "deb",
        "how the reproduction buffer is emptied where and when the animal can spawn (spawning_places, its "
        "voluntary temperatures): clutches (of deb_clutch_size eggs, when the buffer holds one; females) or "
        "continuous (all of it every hour, counted as reproductive output, reproduction_released_J, not eggs; "
        "males)",
        clutches)
KEYWORDS(foraging_places, MicrohabitatKind, "animal_parameters", "behaviour",
         "where the animal can forage (within its voluntary temperatures and hydration, not satiated): surface, "
         "retreat (e.g. amphibians feeding underground) and/or water; none given = nowhere",
         "surface")
KEYWORDS(spawning_places, MicrohabitatKind, "animal_parameters", "behaviour",
         "where the animal lays a clutch (when its buffer holds one and its body temperature is in the voluntary "
         "range): surface, retreat and/or water (e.g. water for pond-breeding amphibians)",
         "surface, retreat, water")
// default: NicheMapR's ectotherm model, pct_H_P = 73 (%)
// fractions of water, and the dry mass of a cm3 of food whose rest is water (1 / d_X - 1 its water)
NUMBER(deb_faeces_water, "animal_parameters", "deb", "water fraction of the wet faeces", 0.73,
       RANGE(0.0, 1.0, true, false))
// its pct_H_N = 0 (uric acid: none)
NUMBER(deb_urine_water, "animal_parameters", "deb", "water fraction of the urine (nitrogenous waste plus water)", 0.0,
       RANGE(0.0, 1.0, true, false))
