// The parameters, each once: type (by kind), name, group, table text and default. Defaults are
// Tracy's (1976) Rana pipiens; other defaults and formulations are attributed where they appear
// (NicheMapR's ectotherm model: Kearney and Porter 2017, 2020).
//
// An X-macro list, included once per kind (parameters/parameters.h, parameters/parameters.cpp):
//   NUMBER(name, group, text, default)    f64               key = 1.5
//   NUMBERS(name, group, text, default)   Numbers           key = 1, 2, 3
//   FLAG(name, group, text, default)      bool              key = true
//   TEXT(name, group, text, default)      const char *      key = word
//   TEXTS(name, group, text, default)     TextList          key = word, word
//   FIELD(type, name, default)            a member set by an ENTRY, not a key of its own
//   ENTRY(name, kind, group, text, set, get)  a key whose value is not one member
// NUMBERS and TEXTS defaults are written as in a parameter file ("1, 2, 3"). No include guard.
// ---------------- run control ----------------
TEXT(mode, "run",
     "how the body temperature is found: transient (integrated through time), steady_state (the steady state "
     "of every row or hour) or given (read from temperature_core_C)",
     "transient")
NUMBER(output_interval_s, "run", "output interval (s); 0 = at the environment times", 0.0)
NUMBER(temperature_initial_C, "run", "initial core temperature (C); -999 = air temperature at the start", -999.0)
NUMBER(hydration_initial, "run",
       "initial body mass / standard mass (at most 1: a transient run sets a body above full hydration to it)", 1.0)
TEXT(on_lethal_dehydration, "run", "stop, or rehydrate (reset to full hydration, count the event and continue)", "stop")
TEXT(on_dry_pond, "run",
     "an animal in the water when the pond dries (water_depth_cm 0): stop the run, or surface (on the dry bed "
     "until the water returns)",
     "stop")
// ---------------- integrator ----------------
TEXT(solver, "run",
     "the ODE integrator of transient runs: automatic (each of the other two by the stiffness of the moment), "
     "dormand_prince (explicit Runge-Kutta 5(4), whose steps stay below about 3 time constants of the body) or "
     "rosenbrock (Rodas4, implicit and stable at any step: fast when the body has short time constants, small, "
     "wet, in water or with a shell)",
     "automatic")
NUMBER(solver_tolerance, "run", "relative tolerance of the temperatures in the ODE integrator", 1.0e-3)
NUMBER(solver_tolerance_C, "run", "absolute tolerance of the temperatures in the ODE integrator (C)", 1.0e-3)
NUMBER(solver_tolerance_water, "run",
       "relative tolerance of the body mass, the water totals and the physiological time in the ODE "
       "integrator, and absolute as a fraction of the standard mass",
       1.0e-4)
// steps never cross an input time
NUMBER(solver_step_max_s, "run", "maximum integration step (s)", 3600.0)
// ---------------- size (Tracy: standard weight W, g) ----------------
NUMBER(standard_mass_g, "body", "standard (fully hydrated) mass W (g)", 60.0)
// ---------------- body shape and posture ----------------
// allometric: a W^b (W in g, areas in cm2, lengths in cm); cylinder, ellipsoid: after NicheMapR's
// ectotherm model (animal/geometry.cpp)
TEXT(shape, "body",
     "how the areas are computed: allometric (power functions of the mass, the coefficients below; defaults "
     "Tracy's leopard frog), cylinder or ellipsoid (geometric solids)",
     "allometric")
NUMBER(body_density_kg_m3, "body", "body density (kg/m3)", 1000.0)
NUMBER(shape_ratio_b, "body", "cylinder length/diameter ratio, L = 2 R b; ellipsoid b/a", 3.0)
NUMBER(shape_ratio_c, "body", "ellipsoid c/a", 2.0 / 3.0)
NUMBER(area_contact_fraction, "body", "cylinder and ellipsoid: contact area / total area", 0.1)
TEXT(orientation, "body",
     "orientation to the sun, which sets the silhouette (all shapes but allometric with silhouette = zenith): "
     "normal_to_sun, parallel_to_sun or average",
     "average")
// parameters/options.h, BodyState; pressed (contact x 1.2) is NicheMapR's thermoregulation
TEXTS(body_states, "body",
      "body states the animal can take, each a name and fields: exposed, contact, silhouette (factors on the "
      "usual body), solar_absorptivity, skin_resistance_s_m, skin_wet_fraction (values while taken), when "
      "(hot, cold, dry joined by +: the needs behaviour tries it for), e.g. water_conserving exposed=0.764 "
      "when=dry; usual and pressed (contact=1.2) are built in",
      "")
TEXT(body_state, "body", "the usual body state: usual or one of body_states", "usual")
NUMBER(convection_length_m, "body", "convection length (m); 0 = that of the shape", 0.0)
// ---------------- the allometric shape (W in g, areas in cm2, lengths in cm) ----------------
// defaults: Tracy (1976) Eqs. 8-11, the leopard frog sitting; Eq. 9: (A_s + A_v) = 12.39 W^0.559
NUMBER(area_total_coefficient, "body", "allometric: A_s + A_v = coefficient W^exponent cm2 (default Tracy Eq. 9)",
       12.39)
NUMBER(area_total_exponent, "body", "allometric: exponent of the total area", 0.559)
// Eq. 8: A_v = 0.425 W^0.85
NUMBER(area_contact_coefficient, "body",
       "allometric: contact area A_v = coefficient W^exponent cm2 (default Tracy Eq. 8)", 0.425)
NUMBER(area_contact_exponent, "body", "allometric: exponent of the contact area", 0.85)
// Eq. 10: L_sv = 2.68 W^0.288 (cm)
NUMBER(snout_vent_coefficient, "body",
       "allometric: snout-vent length, the convection length with convection = tracy_frog, L_sv = coefficient "
       "W^exponent cm (default Tracy Eq. 10)",
       2.68)
NUMBER(snout_vent_exponent, "body", "allometric: exponent of the snout-vent length", 0.288)
// Eq. 11: silhouette % of (A_s + A_v) = c0 + c1 z + c2 z^2 + c3 z^3 + c4 z^4 (z in deg)
NUMBERS(silhouette_polynomial, "body",
        "allometric with silhouette = zenith or normal_parallel: silhouette percent of total area, c0..c4 of a "
        "polynomial in zenith angle (Tracy Eq. 11)",
        "45.8228, -0.167912, 4.75761e-3, -1.93335e-4, 1.38171e-6")
TEXT(silhouette, "body",
     "allometric: zenith (Eq. 11 at the zenith angle), normal_parallel (Eq. 11 at 0 deg normal to the sun, at "
     "90 deg parallel, their mean on average) or allometric (the normal and parallel silhouettes as power "
     "functions of the mass)",
     "zenith")
// A_normal = a W^b, A_parallel = c W^d (cm2); no default
NUMBER(silhouette_normal_coefficient, "body",
       "allometric with silhouette = allometric: silhouette normal to the sun = coefficient W^exponent cm2", 0.0)
NUMBER(silhouette_normal_exponent, "body", "allometric with silhouette = allometric: exponent of the normal silhouette",
       0.0)
NUMBER(silhouette_parallel_coefficient, "body",
       "allometric with silhouette = allometric: silhouette parallel to the sun = coefficient W^exponent cm2", 0.0)
NUMBER(silhouette_parallel_exponent, "body",
       "allometric with silhouette = allometric: exponent of the parallel silhouette", 0.0)
TEXT(shape_solid, "body",
     "allometric: the solid the body is taken as in internal conduction (uniform_heat_generation) and free "
     "convection: sphere or cylinder (of length 4 R)",
     "sphere")
// ---------------- conduction inside the body ----------------
// tracy_hemisphere: Tracy Eqs. 6, 7, Fig. 2. uniform_heat_generation: Bird, Stewart and Lightfoot
// (1960) as cited in NicheMapR; core to skin k_t V / R^2 x 4 (cylinder, allometric cylinder), x 6
// (allometric sphere) or V / S2 x 2 (ellipsoid); substrate to core A_v k_substrate / substrate_depth_m
TEXT(conduction, "conduction",
     "tracy_hemisphere (Eqs. 6, 7) or uniform_heat_generation (Bird, Stewart and Lightfoot 1960)", "tracy_hemisphere")
// Tracy's k_t = 0.07 cal/(cm min K) (Chato 1966), x 4.184 / (0.01 x 60)
NUMBER(tissue_conductivity_W_m_K, "conduction", "tissue thermal conductivity k_t (W/(m K))", 0.48813)
// Tracy Eqs. 12, 13 as printed: A_sphere = 5.15 V^0.667, (A_s + A_v) = 12.39 W^0.559, J their
// ratio, "roughly 2.4"; evaluated as the constant 2.4
NUMBER(conduction_correction, "conduction", "tracy_hemisphere: Tracy's surface to volume correction J", 2.4)
// A_c is not given by Tracy; A_c = 3.1 W^(2/3) cm2 reproduces his Table 3 (rms 0.02 C)
NUMBER(area_core_coefficient, "conduction",
       "tracy_hemisphere: A_c = coefficient W^exponent cm2 (fitted to Tracy's Table 3)", 3.1)
NUMBER(area_core_exponent, "conduction", "tracy_hemisphere: exponent of A_c", 2.0 / 3.0)
// NicheMapR's default
NUMBER(substrate_conductivity_W_m_K, "conduction",
       "uniform_heat_generation: substrate thermal conductivity (W/(m K)); environment column overrides; in "
       "water from a microclimate, that of the water at its temperature (water_properties)",
       0.5)
// NicheMapR's
NUMBER(substrate_depth_m, "conduction", "uniform_heat_generation: depth of substrate conduction (m)", 0.025)
NUMBER(substrate_soil_node, "conduction",
       "with a NicheMapR micro output and no behaviour: the soil node of the substrate at the surface (1 = the "
       "surface)",
       1.0)
NUMBER(solar_diffuse_fraction, "radiation",
       "with a NicheMapR micro output: the fraction of the global solar radiation that is diffuse", 0.15)
NUMBER(latitude_deg, "deb",
       "latitude of the site (degrees, negative south; -999 = not given): the hemisphere of the breeding "
       "season (deb_breeding_start); from a NicheMapR micro output",
       -999.0)
// ---------------- heat storage ----------------
// Tracy gives no c_p: NicheMapR's ectotherm model value
NUMBER(specific_heat_J_kg_K, "conduction", "specific heat of the body (J/(kg K))", 3073.0)
// ---------------- thermal layers, blood flow and appendages (Tracy 1982) ----------------
// core_shell: the two-layer lumped model of Tracy 1982, Fig. 4 (Porter et al. 1973)
TEXT(thermal_layers, "layers",
     "core (one node, a skin of no heat capacity) or core_shell (a shell node with its own heat capacity "
     "between the core and the skin; Tracy 1982 Fig. 4)",
     "core")
// assumed
NUMBER(shell_mass_fraction, "layers", "core_shell: the shell's part of the body mass", 0.2)
NUMBER(shell_position, "layers",
       "core_shell: the shell node's place on the conduction path from the core (0) to the skin (1)", 0.5)
// q_b = m_b c_b (T_1 - T_2) (Tracy 1982, Eq. 9)
NUMBER(blood_flow_heating_g_kg_s, "layers",
       "blood flow core - shell (core_shell) or core - skin (core) while the outer node is warmer than the "
       "core, per kg body mass (g/(kg s)); 0 = none",
       0.0)
NUMBER(blood_flow_cooling_g_kg_s, "layers", "the same while the outer node is cooler than the core (g/(kg s))", 0.0)
// assumed: whole blood
NUMBER(blood_specific_heat_J_kg_K, "layers", "specific heat of blood (J/(kg K))", 3600.0)
TEXT(skin_regions, "layers",
     "one (the exposed skin at one temperature) or by_medium (at the water surface, the skin in the air and "
     "the submerged skin as two surfaces, each with its share of the core-to-skin conductance and blood flow)",
     "one")
// Tracy et al. 1980; Tracy 1982, Fig. 6; limbs as cylinders of appendage_diameter_m
TEXT(appendages, "layers",
     "none or limbs (a node of its own, exchanging heat with the environment and with the core; Tracy 1982 "
     "Fig. 6)",
     "none")
NUMBER(appendage_area_fraction, "layers", "limbs: their part of the total area", 0.0)
NUMBER(appendage_mass_fraction, "layers", "limbs: their part of the body mass", 0.0)
NUMBER(appendage_diameter_m, "layers", "limbs: diameter of a limb, the convection length (m)", 0.0)
NUMBER(appendage_tissue_conductance_W_K, "layers", "limbs: tissue conductance between the core and the limbs (W/K)",
       0.0)
NUMBER(blood_flow_appendage_heating_g_kg_s, "layers",
       "limbs: blood flow core - limbs while the limbs are warmer than the core, per kg body mass (g/(kg s))", 0.0)
NUMBER(blood_flow_appendage_cooling_g_kg_s, "layers",
       "limbs: the same while the limbs are cooler than the core (g/(kg s))", 0.0)
// ---------------- radiation (Tracy Eqs. 5 and 6) ----------------
// a_i, Fig. 9
NUMBER(solar_absorptivity, "radiation", "solar absorptivity", 0.86)
// alpha
NUMBER(longwave_absorptivity, "radiation", "thermal (long-wave) absorptivity", 0.97)
// epsilon
NUMBER(longwave_emissivity, "radiation", "thermal emissivity", 0.97)
// F
NUMBER(view_factor, "radiation", "view factor F of the exposed skin to the environment", 0.9)
// R_g = epsilon_g sigma T_g^4; Tracy 1982, Eq. D7, takes 1 - r
NUMBER(ground_emissivity, "radiation",
       "emissivity of the ground where its long-wave radiation is computed from the substrate temperature (1 = "
       "black body; Tracy 1982 D7: 1 - ground reflectivity)",
       1.0)
// Brunt 1932 (as Tracy 1976); Brutsaert 1975 (as Tracy 1982, Eq. D8)
TEXT(sky_radiation, "radiation",
     "the clear sky where the environment gives none: brunt (Brunt 1932) or brutsaert (Brutsaert 1975)", "brunt")
// ---------------- convection ----------------
// tracy_frog: Tracy Eqs. 14, 15, Fig. 10, length L_sv. mixed: NicheMapR's ectotherm model, Nu by
// shape (McAdams 1954; Kreith 1965; Bird, Stewart and Lightfoot 1960), (Nu_free^3 + Nu_forced^3)^(1/3)
// (Bird, Stewart and Lightfoot 2002), all as cited there; Sh by the Colburn analogy; length: cube root
// of the volume
TEXT(convection, "convection", "tracy_frog (Eqs. 14, 15) or mixed (free and forced by shape)", "tracy_frog")
// turbulence in the field
NUMBER(convection_enhancement, "convection", "multiplier of the forced-convection coefficients", 1.0)
// Kowalski and Mitchell 1976; Tracy 1982, Eq. 5; for 0.5 <= z / L < 100, sparse vegetation
TEXT(turbulence, "convection",
     "none or kowalski_mitchell (forced convection times 1.64 - 0.134 ln(z/L) at the animal's height z; Tracy "
     "1982 Eq. 5)",
     "none")
NUMBER(height_above_ground_m, "convection", "kowalski_mitchell: height z of the animal above the ground (m)", 0.01)
// Tracy's correlations go to zero in still air
FLAG(convection_floor, "convection", "tracy_frog: free convection as a lower bound (still air)", true)
NUMBER(reynolds_transition, "convection", "tracy_frog: Reynolds number between the two correlations", 2000.0)
NUMBER(sherwood_a_low, "convection", "tracy_frog: Sh = a Re^b, a for low Re", 0.760)
NUMBER(sherwood_b_low, "convection", "tracy_frog: b for low Re", 0.500)
NUMBER(sherwood_a_high, "convection", "tracy_frog: a for high Re", 0.216)
NUMBER(sherwood_b_high, "convection", "tracy_frog: b for high Re", 0.667)
NUMBER(nusselt_c_low, "convection", "tracy_frog: Nu = c Re^d, c for low Re", 0.880)
NUMBER(nusselt_d_low, "convection", "tracy_frog: d for low Re", 0.500)
NUMBER(nusselt_c_high, "convection", "tracy_frog: c for high Re", 0.258)
NUMBER(nusselt_d_high, "convection", "tracy_frog: d for high Re", 0.667)
// ---------------- evaporation (Tracy Eq. 3) ----------------
// Tracy: all of A_s
NUMBER(skin_wet_fraction, "evaporation", "fraction of the exposed skin evaporating as free water", 1.0)
// 0 for frogs and newts
NUMBER(skin_resistance_s_m, "evaporation", "skin resistance to vapour, in series with the boundary layer (s/m)", 0.0)
TEXT(skin_humidity, "evaporation", "water_potential (Kelvin equation) or saturated (Tracy)", "water_potential")
// at_zero_C: NicheMapR's rule for a living animal
TEXT(skin_below_zero, "evaporation", "skin below 0 C: skin_temperature (vapour over ice) or at_zero_C (as if at 0 C)",
     "skin_temperature")
// eyes: NicheMapR's ectotherm model
NUMBER(eyes_area_fraction, "evaporation", "eye area / total area", 0.0)
NUMBER(eyes_open_min_C, "evaporation", "eyes open (evaporate) above this core temperature (C)", -100.0)
NUMBER(eyes_open_max_C, "evaporation", "eyes open below this core temperature (C)", 100.0)
// ---------------- metabolism and respiration (Tracy Eq. 7: M(T_c, W), L V (rho_l - rho_a)) ----------------
// Tracy neglects both (they nearly cancel). Metabolism: Andrews and Pough (1985), as cited in
// NicheMapR, O2 (ml/h) = coefficient mass_g^mass_exponent 10^(temperature_coefficient T);
// respiration: NicheMapR's ectotherm model
TEXT(metabolism, "metabolism",
     "metabolic heat: auto (that of the energy budget when deb runs, else allometric), allometric (Andrews and "
     "Pough 1985, the parameters below), deb (that of the energy budget) or none",
     "auto")
NUMBER(metabolic_coefficient, "metabolism",
       "oxygen consumption of 1 g at 0 C (ml/h); O2 = coefficient x mass_g^mass_exponent x "
       "10^(temperature_coefficient x T) (Andrews and Pough 1985)",
       0.013)
NUMBER(metabolic_mass_exponent, "metabolism", "exponent of body mass in the oxygen consumption", 0.8)
NUMBER(metabolic_temperature_coefficient, "metabolism",
       "temperature coefficient of the oxygen consumption (log10 per C)", 0.038)
FLAG(respiration, "metabolism", "include respiratory water and heat loss", true)
// NicheMapR's F_O2
NUMBER(oxygen_extraction_percent, "metabolism", "oxygen extraction efficiency (%)", 20.0)
NUMBER(respiratory_quotient, "metabolism", "respiratory quotient", 0.8)
// T_ex = T_a + f (T_c - T_a) (Welch and Tracy 1977; Tracy 1982, Eq. 14)
NUMBER(exhaled_temperature_fraction, "metabolism",
       "exhaled air saturated at T_a + f (T_c - T_a): 1 at the core temperature, below 1 cooled by the nasal "
       "passages",
       1.0)
// ---------------- water balance (Tracy Eqs. 1, 2, 4, 19) ----------------
// specific_hydration: psi = psi_full + ln(hydration) / s, of NicheMapR's ectotherm model
TEXT(water_potential, "water", "polynomial (Tracy Eq. 19) or specific_hydration (ln of hydration)", "polynomial")
// Tracy Eq. 19 as printed (p. 305; suction in bars, theta = hydration %):
//   Psi = -0.000284802 theta^3 + 0.0773427 theta^2 - 7.03223 theta + 0.0214809
// evaluated with c0 = 214.809 (a misprint: only it reproduces Fig. 15 and the text's 97% -> 500 mb,
// 85% -> 1000 mb, 76% -> 2000 mb, 70% -> 4000 mb)
NUMBERS(water_potential_polynomial, "water",
        "polynomial: suction (bar) = c0 + c1 h + c2 h^2 + c3 h^3, h = hydration (%)",
        "214.809, -7.03223, 0.0773427, -0.000284802")
NUMBER(water_potential_full_J_kg, "water", "specific_hydration: water potential at full hydration (J/kg)", -707.0)
NUMBER(specific_hydration_per_J_kg, "water", "specific_hydration: s, d(psi) = d(m) / (s m) (1/(J/kg))", 0.000304)
// Tracy's g / (cm2 min mb) x 1e-3 / (1e-4 x 60 x 0.1); Tracy: 1.3e-5
NUMBER(uptake_conductance_warm, "water",
       "skin hydraulic conductance K_frog at warm core temperature (kg/(m2 s J/kg)); 0 = no liquid uptake", 2.16667e-5)
// Tracy: 4.0e-6
NUMBER(uptake_conductance_cold, "water", "K_frog at cold core temperature", 6.66667e-6)
NUMBER(uptake_warm_C, "water", "core temperature (C) at and above which the warm K_frog applies", 12.0)
NUMBER(uptake_cold_C, "water", "core temperature (C) at and below which the cold K_frog applies", 6.0)
// r_0 of Eq. 2: disk, pi r_0^2 = A_v (reproduces Tracy's Table 6 and Fig. 18); printed,
// r_0 = sqrt(A_v / (2 pi))
TEXT(uptake_radius, "water", "disk (pi r0^2 = A_v, reproduces Tracy) or printed (Eq. 2 as printed)", "disk")
// k_soil and D of Eq. 2 where the environment gives none. campbell (Campbell 1985; Campbell and
// Norman 1998 Table 9.1): theta = theta_s (psi_e / psi)^(1/b), k_soil = K_s (psi_e / psi)^(2 + 3/b),
// D = k_soil b |psi| / (rho_w theta) (Tracy Eq. I-9), theta_s = 1 - bulk / mineral density
TEXT(soil_hydraulics, "water", "campbell (Campbell 1985) or skin_limited", "campbell")
// defaults: sandy loam
NUMBER(soil_air_entry_J_kg, "water", "campbell: air-entry potential (J/kg)", -1.5)
NUMBER(soil_campbell_b, "water", "campbell: b", 3.1)
NUMBER(soil_saturated_conductivity_kg_s_m3, "water", "campbell: saturated conductivity (kg s/m3)", 7.2e-4)
NUMBER(soil_bulk_density_Mg_m3, "water", "campbell: bulk density (Mg/m3)", 1.3)
NUMBER(soil_mineral_density_Mg_m3, "water", "campbell: mineral density (Mg/m3)", 2.56)
FLAG(urination, "water", "void excess water once fully hydrated (Tracy)", true)
// Tracy: 35% desiccation is lethal
NUMBER(hydration_lethal, "water", "lethal body mass / standard mass", 0.65)
// ---------------- behaviour (transient runs from a microclimate) ----------------
// behaviour/behaviour.h
TEXT(microhabitat, "place",
     "the usual place, where the animal is without a reason to move: surface, water, retreat_open_<d>cm or "
     "retreat_shade_<d>cm",
     "surface")
NUMBER(shade_percent, "place", "the usual shade at the surface (%)", 0.0)
NUMBER(water_depth_fraction, "place",
       "the usual depth in water, as a fraction of the pond depth: 0 at the surface (partly emerged, "
       "submerged_fraction), 1 at the bottom",
       0.0)
TEXTS(active_places, "behaviour",
      "places the animal can be in when active, in the order tried: surface and/or water (target_range rules)",
      "surface")
NUMBERS(water_depth_range, "behaviour",
        "in water: the shallowest and the deepest depth fractions the animal reaches (0 surface, 1 bottom); "
        "equal = no thermoregulation in water",
        "0.0, 1.0")
FLAG(enters_water_under_ice, "behaviour",
     "whether the animal can enter the water of a pond while ice covers it (water_ice_m), as an aquatic animal "
     "can; false: an animal elsewhere waits until the ice melts",
     false)

// set by regulation
FIELD(bool, thermoregulation, false)
FIELD(bool, hydroregulation, false)
ENTRY(regulation, "texts", "behaviour",
      "what the animal regulates by choosing its place every hour (needs a microclimate): temperature (its "
      "body temperature in the target range) and/or water (its hydration above the voluntary minimum); none "
      "given = no behaviour",
      set_regulation, get_regulation)
// defaults: the default lizard of NicheMapR's ectotherm model
NUMBER(temperature_preferred_C, "behaviour", "preferred body temperature T_pref (C)", 30.0)
NUMBER(temperature_voluntary_min_C, "behaviour", "voluntary minimum body temperature (C)", 24.0)
NUMBER(temperature_voluntary_max_C, "behaviour", "voluntary maximum body temperature (C)", 34.0)
// target range: T_pref - (1 - p)(T_pref - VT_min) to T_pref + (1 - p)(VT_max - T_pref)
NUMBER(temperature_precision, "behaviour",
       "precision p of the target range: 1 = as close to T_pref as possible, 0 = move only at the voluntary "
       "limits",
       0.0)
NUMBER(hydration_voluntary_min, "behaviour", "voluntary minimum body mass / standard mass", 0.85)
NUMBER(hydration_resume, "behaviour", "after falling below the minimum, regulate until this body mass / standard mass",
       0.95)
TEXT(regulation_priority, "behaviour", "need satisfied first when not both can be: hydration or temperature",
     "hydration")
TEXT(wet_ground, "drinking",
     "the ground at the surface: none (the soil water potential of the environment) or water_available (in the "
     "hours with water available at the surface by drinking_water, a > 0, the soil water potential is 0: rain, "
     "dew or puddles the skin takes up)",
     "none")
// physiology/drinking.h
TEXT(drinking, "drinking",
     "none, rate (a flux of water into the body, Eq. 1, at drinking_rate times the water available, where "
     "there is water to drink) or refill (at the start of an hour where there is water, the deficit drunk at "
     "once, times the water available; after NicheMapR)",
     "none")
NUMBER(drinking_rate, "drinking",
       "rate: maximum drinking rate, as a fraction of the standard mass per hour (times the water available; "
       "falls to 0 over the last 1% of hydration)",
       0.5)
NUMBER(drinking_hydration_start, "drinking",
       "thirst: the animal drinks when its hydration is below this, until full (with its body temperature at "
       "or above CT_min)",
       0.95)
TEXTS(drinking_water, "drinking",
      "when there is water to drink at the surface (any of): always; rain (while the rain of the last "
      "drinking_rain_hours hours is at least drinking_rain_mm); dew (from an hour with dew until "
      "drinking_dew_hours after; the DEW of a micro output, or the ground at or below the dew point of the "
      "air); hours (the hours of the day drinking_hours); given (drinking_water_available). In the water "
      "always, in retreats never",
      "always")
NUMBER(drinking_rain_mm, "drinking",
       "rain: the rain of the last drinking_rain_hours hours that leaves water to drink (mm; any rain above 0 "
       "at 0)",
       1.0)
NUMBER(drinking_rain_hours, "drinking",
       "rain: the hours over which the rain is summed, and so how long its water lasts (h)", 24.0)
NUMBER(drinking_dew_hours, "drinking", "dew: the hours the dew lasts after the last hour with dew (h)", 2.0)
NUMBERS(drinking_hours, "drinking",
        "hours: the hours of the day (0-23) with water to drink, e.g. 5, 6, 7, 8 (dew at dawn)", "5, 6, 7, 8")
NUMBER(drinking_water_available, "drinking",
       "given: the water available at the surface, 0-1 (one value, or one per hour from R or the column of an "
       "environment table); -1 = none",
       -1.0)
TEXTS(refuges, "behaviour",
      "refuges the animal can use, in the order it tries them: soil (the retreats) and water (needs the water "
      "temperature in the microclimate); none given = no refuges",
      "soil")
// NicheMapR's default nodes: 2.5 to 200 cm
NUMBERS(retreat_depths_cm, "behaviour",
        "soil depths of the retreats the animal can use (cm), each a soil node of the microclimate (DEP of the "
        "micro output); empty (the default) = every node below the surface; no retreats: refuges without soil",
        "")
TEXTS(retreat_ground, "behaviour", "the ground over the retreats: open and/or shaded, in the order tried at each depth",
      "open")
NUMBER(submerged_fraction, "behaviour",
       "in water at the surface: fraction of the total area under water (the rest is in air); deeper, all of it", 1.0)
NUMBERS(temperature_water_profile_C, "pond",
        "the water temperature of the pond at evenly spaced depth fractions (0 surface to 1 bottom), an hour x "
        "point matrix: a run of aquaclim (run_aqua()) or measured temperatures (one point = uniform water, two "
        "= surface and bottom); the temperature at a depth is linear between its points; none = no pond",
        "")
NUMBERS(water_depth_cm, "pond", "the depth of the pond, one per hour (cm; 0 = dry); none = always water", "")
NUMBERS(water_ice_m, "pond",
        "the ice on the pond, one per hour (m; a run of aquaclim gives it): while there is ice, an animal elsewhere "
        "enters the water only if it can (enters_water_under_ice); none = no ice",
        "")
NUMBER(water_speed_m_s, "pond", "in water: speed of the water past the animal (m/s)", 0.01)
TEXT(water_light, "pond",
     "the sunlight on the submerged body: none (none reaches it) or attenuated (the light at the depth of the "
     "body, exp(-K_d z), K_d = water_light_attenuation_per_m; at the surface the submerged part has the full "
     "sunlight)",
     "none")
NUMBER(water_light_attenuation_per_m, "pond",
       "water_light = attenuated: the attenuation coefficient of the light in the water, K_d (1/m; clear water "
       "small, turbid or coloured water large); -999 = not given",
       -999.0)
TEXT(water_properties, "pond",
     "the properties of liquid water in the heat exchange with the water: polynomials or reference (Kell 1975 "
     "density and expansion, Kestin et al. 1978 viscosity, Ramires et al. 1995 conductivity, Jamieson et al. "
     "1969 specific heat)",
     "polynomials")
// behaviour/behaviour.h; thresholds: Kearney and Porter 2020
TEXT(behaviour_active, "behaviour",
     "rules in the active periods, which say whether the animal stays at the surface (and how) or shelters: "
     "target_range (predicted options kept in a target range) or thresholds (thresholds on the steady state, "
     "NicheMapR's thermoregulation)",
     "target_range")
TEXT(behaviour_shelter, "behaviour",
     "which refuge when the animal shelters: first_in_range (the first refuge in the target range and above the "
     "hydration target), wettest (the highest soil water potential, the water 0, between CT_min and CT_max) or "
     "thresholds (the shallowest soil between CT_min and CT_max - (CT_max - VT_max)/2, NicheMapR's; no water)",
     "first_in_range")
TEXTS(active_periods, "behaviour",
      "periods in which the animal can be at the surface: day, twilight and/or night (threshold rules: "
      "twilight alone, at every hour); none given = never",
      "day, twilight, night")
// defaults: the default lizard of NicheMapR's ectotherm model
NUMBER(temperature_basking_min_C, "behaviour", "threshold rules: T_B_min, below it the animal leaves the surface (C)",
       17.5)
NUMBER(temperature_emergence_min_C, "behaviour",
       "threshold rules: T_RB_min, an animal in a colder burrow stays there (C)", 17.5)
NUMBER(temperature_critical_min_C, "behaviour",
       "critical minimum CT_min (C): threshold rules, lower limit of the burrow soil; wettest shelter, lower "
       "limit of the refuges",
       6.0)
NUMBER(temperature_critical_max_C, "behaviour",
       "critical maximum CT_max (C): threshold rules, burrow soil below CT_max - (CT_max - VT_max)/2; wettest "
       "shelter, upper limit of the refuges",
       40.0)
NUMBER(shade_step_percent, "behaviour", "threshold rules: steps in which shade is added (%)", 3.0)
// ---------------- dynamic energy budget (src/deb/) ----------------
// The standard DEB model (Kooijman 2010). Names: deb_ + the Add-my-Pet and DEBtool symbol, in
// Add-my-Pet units (cm, J, d, K; rates at T_ref). Defaults: Eulamprus quoyii of Add-my-Pet
// (allStat, accepted 2017).
// set by deb
FIELD(bool, deb, false)
FIELD(const char *, deb_model, "std")
ENTRY(deb, "text", "deb",
      "the energy budget (growth, reproduction, metabolic heat and body mass): none, std (the standard DEB "
      "model) or romoli (the standard model with the metamorphosis climax, in which the tadpole does not feed "
      "and recycles structure into reserve at constant reserve density, and kappa(T) from birth to the end of "
      "the climax; Romoli et al. 2025)",
      set_deb, get_deb)
// set by feeding
FIELD(bool, deb_gut, false)
ENTRY(feeding, "text", "deb",
      "how food is assimilated: direct (while foraging) or stomach (food passes through a stomach, so the "
      "animal assimilates while not foraging; NicheMapR's gut model)",
      set_feeding, get_feeding)
TEXT(deb_start, "deb", "initial state: egg, birth, puberty (reached at constant food f) or given", "birth")
// e = [E] / [E_m]
NUMBER(deb_reserve_scaled_initial, "deb", "given start: scaled reserve density e", 1.0)
NUMBER(deb_structure_initial_cm3, "deb", "given start: structural volume V (cm3)", 0.5)
NUMBER(deb_maturity_initial_J, "deb", "given start: maturity E_H (J)", 846.1)
NUMBER(deb_reproduction_initial_J, "deb", "given start: reproduction buffer E_R (J)", 0.0)
NUMBER(deb_stomach_initial_J, "deb", "initial food energy in the stomach E_s (J)", 0.0)
// f = deb_f X / (X + K), X of the place where the animal forages
NUMBER(deb_f, "deb",
       "f: scaled functional response (usually 0-1; above 1, food better than the reference f = 1 of the "
       "parameters, as the f of an Add-my-Pet data set), a multiplier of X / (X + K): the animal assimilates "
       "(with a stomach, eats) at f = deb_f X / (X + K)",
       1.0)
NUMBER(deb_X, "deb",
       "X: food density where the animal forages (in the units of deb_K; inf = unlimited, f = deb_f), for the "
       "places not given below; hourly from R",
       INFINITY)
NUMBER(deb_X_surface, "deb", "X at the surface; -1 = deb_X", -1.0)
NUMBER(deb_X_retreat, "deb", "X in the retreats; -1 = deb_X", -1.0)
NUMBER(deb_X_water, "deb", "X in the water; -1 = deb_X", -1.0)
NUMBER(deb_K, "deb", "K: half-saturation coefficient of the functional response X / (X + K), in the units of deb_X",
       1.0)
NUMBER(deb_p_Am, "deb", "{p_Am}: maximum surface-specific assimilation rate (J/(cm2 d))", 168.6566)
NUMBER(deb_v, "deb", "v: energy conductance (cm/d)", 0.028335)
NUMBER(deb_kap, "deb", "kap: allocation fraction to soma", 0.85208)
NUMBER(deb_kap_R, "deb",
       "kap_R: reproduction efficiency (the buffer keeps kap_R of the allocation, the rest is dissipated)", 0.95)
NUMBER(deb_kap_X, "deb", "kap_X: digestion efficiency of food to reserve", 0.85)
NUMBER(deb_kap_P, "deb", "kap_P: faecation efficiency of food to faeces", 0.1)
NUMBER(deb_p_M, "deb", "[p_M]: volume-specific somatic maintenance (J/(cm3 d))", 50.3024)
NUMBER(deb_p_T, "deb", "{p_T}: surface-specific somatic maintenance (J/(cm2 d))", 0.0)
NUMBER(deb_k_J, "deb", "k_J: maturity maintenance rate coefficient (1/d)", 0.002)
NUMBER(deb_E_G, "deb", "[E_G]: specific cost for structure (J/cm3)", 7827.881)
NUMBER(deb_E_Hb, "deb", "E_Hb: maturity at birth (J)", 846.1)
NUMBER(deb_E_Hp, "deb", "E_Hp: maturity at puberty (J)", 14380.0)
NUMBER(deb_E_Hj, "deb",
       "E_Hj: maturity at metamorphosis (J), for the stage larva of a life cycle (birth to E_Hj); 0 = none; "
       "romoli: the end of the climax (Gosner stage 46)",
       0.0)
// Romoli et al. 2025; kap_V is not reported by them: 0.8 is the Add-my-Pet value of the hex model
// (Llandres et al. 2015)
NUMBER(deb_E_Hc, "deb", "romoli: E_H^GS42, maturity at the start of the metamorphosis climax (Gosner stage 42), J", 0.0)
NUMBER(deb_kap_V, "deb",
       "romoli: kap_V, efficiency of the conversion of tadpole structure to reserve during the climax", 0.8)
NUMBER(deb_b_N, "deb",
       "romoli: b_N, strength of the temperature effect on kappa from birth to the end of the climax (0 = none)", 0.0)
NUMBER(deb_h_a, "deb", "h_a: Weibull ageing acceleration (1/d2)", 1.118e-8)
NUMBER(deb_s_G, "deb", "s_G: Gompertz stress coefficient", 1.0e-4)
NUMBER(deb_E_0, "deb", "E_0: initial reserve of an egg (J); 0 = computed so that e at birth is f", 0.0)
NUMBER(deb_zoom, "deb",
       "zoom factor of the covariation rules: a bigger (above 1) or smaller version of the species, {p_Am} and "
       "{p_Xm} times it, the maturity thresholds times its cube, a given E_0 times its fourth power; 1 = as "
       "the parameters give it",
       1.0)
NUMBER(deb_z_m, "deb",
       "z_m: zoom factor of the males (cm; Add-my-Pet), not used by the model: a male is the animal with "
       "deb_p_Am = deb_z_m deb_p_M / deb_kap, built by amp_parameters(sex = male) in R; 0 = not given",
       0.0)
NUMBER(deb_del_M, "deb", "del_M: shape coefficient, physical length = L / del_M", 0.21957)
// 20 C
NUMBER(deb_T_ref, "deb", "T_ref: reference temperature of the rates (K)", 293.15)
NUMBER(deb_T_A, "deb", "T_A: Arrhenius temperature (K)", 8817.0)
// 6 C
NUMBER(deb_T_L, "deb", "T_L: lower boundary of the thermal tolerance range (K)", 279.15)
// 33 C
NUMBER(deb_T_H, "deb", "T_H: upper boundary of the thermal tolerance range (K)", 306.15)
NUMBER(deb_T_AL, "deb", "T_AL: Arrhenius temperature for the decline below T_L (K); 0 = none", 20000.0)
NUMBER(deb_T_AH, "deb", "T_AH: Arrhenius temperature for the decline above T_H (K); 0 = none", 20000.0)
TEXT(deb_ageing_death, "deb",
     "death from ageing: none (the survival probability S is an output only) or median (the animal dies when S "
     "falls below 0.5, the median life span, as DEBtool's get_t50 defines it; the run stops with stop_reason "
     "ageing)",
     "none")
// tempcorr: Lika and Kooijman 2019; tempcorr_old: Sharpe and DeMichele 1977
TEXT(deb_c_T, "deb",
     "temperature correction factor c_T: tempcorr (DEBtool since 2019, used for Add-my-Pet: the decline below "
     "T_L only under T_ref, above T_H only over it) or tempcorr_old (DEBtool's former function: both declines "
     "at every temperature)",
     "tempcorr")
NUMBER(deb_d_V, "deb", "d_V: specific density of structure (g dry/cm3)", 0.3)
NUMBER(deb_d_E, "deb", "d_E: specific density of reserve and reproduction buffer (g dry/cm3)", 0.3)
NUMBER(deb_d_X, "deb", "d_X: specific density of food (g dry/cm3); the rest of the food is water", 0.3)
NUMBER(deb_mu_X, "deb", "mu_X: chemical potential of food (J/C-mol)", 525000.0)
NUMBER(deb_mu_E, "deb", "mu_E: chemical potential of reserve (J/C-mol)", 550000.0)
NUMBER(deb_mu_V, "deb", "mu_V: chemical potential of structure (J/C-mol)", 500000.0)
NUMBER(deb_mu_P, "deb", "mu_P: chemical potential of faeces (J/C-mol)", 480000.0)
// n_N as DEBtool's get_N_waste: ammonia (aquatic animals, amphibians in water), urea (amphibians,
// mammals), uric acid (reptiles, birds, insects)
NUMBERS(deb_n_X, "deb", "n_X: chemical indices of C, H, O and N of food", "1.0, 1.8, 0.5, 0.15")
NUMBERS(deb_n_E, "deb", "n_E: chemical indices of C, H, O and N of reserve", "1.0, 1.8, 0.5, 0.15")
NUMBERS(deb_n_V, "deb", "n_V: chemical indices of C, H, O and N of structure", "1.0, 1.8, 0.5, 0.15")
NUMBERS(deb_n_P, "deb", "n_P: chemical indices of C, H, O and N of faeces", "1.0, 1.8, 0.5, 0.15")
NUMBERS(deb_n_N, "deb",
        "n_N: chemical indices of C, H, O and N of the nitrogenous waste: ammonia 0,3,0,1; urea 1,4,1,2; uric "
        "acid 1,0.8,0.6,0.8 (default)",
        "1.0, 0.8, 0.6, 0.8")
NUMBER(deb_h_N, "deb",
       "h_N: molar enthalpy of the nitrogenous waste (J/C-mol); 0 = that of ammonia, urea or uric acid, from n_N", 0.0)
// so that the heat of the mass balance matches the potentials
FLAG(deb_hydrogen_from_potential, "deb",
     "set the H index of food, reserve, structure and faeces from their chemical potentials (as NicheMapR's "
     "DEB functions with stoich_mode 0)",
     true)
// gut: NicheMapR's gut model; {p_Xm} = 10 {p_Am} / kap_X (NicheMapR's DEB vignette)
NUMBER(deb_p_Xm, "deb", "gut: {p_Xm}, maximum surface-specific ingestion rate (J/(cm2 d))", 1984.195)
NUMBER(deb_E_sm, "deb", "gut: [E_sm], maximum stomach energy per structural volume (J/cm3)", 350.0)
NUMBER(deb_stomach_satiation, "deb",
       "gut: stomach fullness at and above which the animal does not forage (threshold rules: and goes to its "
       "burrow unless its body temperature has reached T_pref and T_RB_min)",
       0.75)
NUMBER(deb_clutch_size, "deb", "eggs per clutch", 5.0)
TEXT(deb_breeding_start, "deb",
     "what opens the breeding season: always, day (deb_breeding_start_day), summer_solstice, autumn_equinox, "
     "winter_solstice, spring_equinox (their usual days, by the hemisphere of latitude_deg) or warm (the mean "
     "body temperature reaches deb_breeding_start_C); clutches are laid, pregnancies begin and batches are "
     "prepared only in it",
     "always")
TEXT(deb_breeding_end, "deb",
     "what closes the breeding season: never, day (deb_breeding_end_day), summer_solstice, autumn_equinox, "
     "winter_solstice, spring_equinox, cool (the mean body temperature falls below deb_breeding_end_C) or "
     "buffer_empty (the batch has emptied the reproduction buffer; the last, smaller batch is laid)",
     "never")
NUMBER(deb_breeding_start_day, "deb", "deb_breeding_start = day: the day of the year (1-366)", 0.0)
NUMBER(deb_breeding_end_day, "deb", "deb_breeding_end = day: the day of the year (1-366)", 0.0)
NUMBER(deb_breeding_start_C, "deb", "deb_breeding_start = warm: the mean body temperature (C; -999 = not given)",
       -999.0)
NUMBER(deb_breeding_end_C, "deb", "deb_breeding_end = cool: the mean body temperature (C; -999 = not given)", -999.0)
NUMBER(deb_breeding_temperature_days, "deb",
       "the time scale of the mean body temperature of the warm and cool cues (d; exponential mean)", 1.0)
TEXT(deb_batch, "deb",
     "the batch buffer: none (clutches from the reproduction buffer) or pecquerie (Pecquerie et al. 2009: in "
     "the season a batch is prepared from the buffer at their rate, and clutches come from the batch)",
     "none")
TEXT(deb_batch_size, "deb",
     "when a batch is complete: clutch (deb_clutch_size eggs of E_0) or structure (deb_batch_J_cm3 per "
     "structural volume)",
     "clutch")
NUMBER(deb_batch_J_cm3, "deb",
       "[E_B]: the energy of a batch per structural volume (J/cm3), with deb_batch_size = structure", 0.0)
NUMBER(deb_lambda, "deb",
       "lambda: the largest fraction of the year in which the animal breeds, in the batch's preparation rate "
       "(0 = the length of a calendar season)",
       0.0)
TEXT(deb_lambda_change, "deb",
     "how lambda changes: none, or pregnancy (it falls by the fraction of the year spent pregnant, and is 0.1 "
     "when below 0; NicheMapR's rule)",
     "none")
TEXT(deb_reproduction_mode, "deb",
     "oviparous (clutches laid as eggs) or viviparous (a litter ready in the season starts a pregnancy; the "
     "young develop at the mother's body temperature and are born at deb_young_birth_maturity_J where and when "
     "she can spawn)",
     "oviparous")
NUMBER(deb_young_birth_maturity_J, "deb", "viviparous: the maturity of the young at birth (J; 0 = deb_E_Hb)", 0.0)
TEXT(deb_reproduction, "deb",
     "how the reproduction buffer is emptied where and when the animal can spawn (spawning_places, its "
     "voluntary temperatures): clutches (of deb_clutch_size eggs, when the buffer holds one; females) or "
     "continuous (all of it every hour, counted as reproductive output, reproduction_released_J, not eggs; "
     "males)",
     "clutches")
TEXTS(foraging_places, "behaviour",
      "where the animal can forage (within its voluntary temperatures and hydration, not satiated): surface, "
      "retreat (e.g. amphibians feeding underground) and/or water; none given = nowhere",
      "surface")
TEXTS(spawning_places, "behaviour",
      "where the animal lays a clutch (when its buffer holds one and its body temperature is in the voluntary "
      "range): surface, retreat and/or water (e.g. water for pond-breeding amphibians)",
      "surface, retreat, water")
// default: NicheMapR's ectotherm model, pct_H_P = 73 (%)
NUMBER(deb_faeces_water, "deb", "water fraction of the wet faeces", 0.73)
// its pct_H_N = 0 (uric acid: none)
NUMBER(deb_urine_water, "deb", "water fraction of the urine (nitrogenous waste plus water)", 0.0)
