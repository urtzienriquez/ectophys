# The parameters of a run

Written by `docs/make_values.R` from `model_values()` (also `bin/ectophys --defaults`). An empty
default is an empty list, or a value that is not given.

## Animal parameters

The animal: its body, skin, physiology, limits, behaviour and energy budget (`model_parameters()`).

| name | topic | type | default | allowed | description |
|---|---|---|---|---|---|
| `standard_mass_g` | body | number | `60` | (0, inf) | standard (fully hydrated) mass W (g) |
| `shape` | body | keyword | `allometric` | allometric, cylinder or ellipsoid | how the areas are computed: allometric (power functions of the mass, the coefficients below; defaults Tracy's leopard frog), cylinder or ellipsoid (geometric solids) |
| `body_density_kg_m3` | body | number | `1000` | (0, inf) | body density (kg/m3) |
| `shape_ratio_b` | body | number | `3` | (-inf, inf) | cylinder length/diameter ratio, L = 2 R b; ellipsoid b/a |
| `shape_ratio_c` | body | number | `0.6666666666666666` | (-inf, inf) | ellipsoid c/a |
| `area_contact_fraction` | body | number | `0.1` | (-inf, inf) | cylinder and ellipsoid: contact area / total area |
| `orientation` | body | keyword | `average` | average, normal_to_sun or parallel_to_sun | orientation to the sun, which sets the silhouette (all shapes but allometric with silhouette = zenith): normal_to_sun, parallel_to_sun or average |
| `body_states` | body | texts |  |  | body states the animal can take, each a name and fields: exposed, contact, silhouette (factors on the usual body), solar_absorptivity, skin_resistance_s_m, skin_wet_fraction (values while taken), when (hot, cold, dry joined by +: the needs behaviour tries it for), e.g. water_conserving exposed=0.764 when=dry; usual and pressed (contact=1.2) are built in |
| `body_state` | body | text | `usual` |  | the usual body state: usual or one of body_states |
| `convection_length_m` | body | number | `0` | (-inf, inf) | convection length (m); 0 = that of the shape |
| `area_total_coefficient_cm2` | body | number | `12.39` | (-inf, inf) | allometric: A_s + A_v = coefficient W^exponent cm2 (default Tracy Eq. 9) |
| `area_total_exponent` | body | number | `0.559` | (-inf, inf) | allometric: exponent of the total area |
| `area_contact_coefficient_cm2` | body | number | `0.425` | (-inf, inf) | allometric: contact area A_v = coefficient W^exponent cm2 (default Tracy Eq. 8) |
| `area_contact_exponent` | body | number | `0.85` | (-inf, inf) | allometric: exponent of the contact area |
| `snout_vent_coefficient_cm` | body | number | `2.68` | (-inf, inf) | allometric: snout-vent length, the convection length with convection = tracy_frog, L_sv = coefficient W^exponent cm (default Tracy Eq. 10) |
| `snout_vent_exponent` | body | number | `0.288` | (-inf, inf) | allometric: exponent of the snout-vent length |
| `silhouette_polynomial_percent` | body | numbers | `45.8228, -0.167912, 0.00475761, -0.000193335, 1.38171e-06` |  | allometric with silhouette = zenith or normal_parallel: silhouette percent of total area, c0..c4 of a polynomial in zenith angle (Tracy Eq. 11) |
| `silhouette` | body | keyword | `zenith` | zenith, normal_parallel or allometric | allometric: zenith (Eq. 11 at the zenith angle), normal_parallel (Eq. 11 at 0 deg normal to the sun, at 90 deg parallel, their mean on average) or allometric (the normal and parallel silhouettes as power functions of the mass) |
| `silhouette_normal_coefficient_cm2` | body | number | `0` | (-inf, inf) | allometric with silhouette = allometric: silhouette normal to the sun = coefficient W^exponent cm2 |
| `silhouette_normal_exponent` | body | number | `0` | (-inf, inf) | allometric with silhouette = allometric: exponent of the normal silhouette |
| `silhouette_parallel_coefficient_cm2` | body | number | `0` | (-inf, inf) | allometric with silhouette = allometric: silhouette parallel to the sun = coefficient W^exponent cm2 |
| `silhouette_parallel_exponent` | body | number | `0` | (-inf, inf) | allometric with silhouette = allometric: exponent of the parallel silhouette |
| `shape_solid` | body | keyword | `sphere` | sphere or cylinder | allometric: the solid the body is taken as in internal conduction (uniform_heat_generation) and free convection: sphere or cylinder (of length 4 R) |
| `conduction` | conduction | keyword | `tracy_hemisphere` | tracy_hemisphere or uniform_heat_generation | tracy_hemisphere (Eqs. 6, 7) or uniform_heat_generation (Bird, Stewart and Lightfoot 1960) |
| `tissue_conductivity_W_m_K` | conduction | number | `0.48813` | (0, inf) | tissue thermal conductivity k_t (W/(m K)) |
| `conduction_correction` | conduction | number | `2.4` | (-inf, inf) | tracy_hemisphere: Tracy's surface to volume correction J |
| `area_core_coefficient_cm2` | conduction | number | `3.1` | (-inf, inf) | tracy_hemisphere: A_c = coefficient W^exponent cm2 (fitted to Tracy's Table 3) |
| `area_core_exponent` | conduction | number | `0.6666666666666666` | (-inf, inf) | tracy_hemisphere: exponent of A_c |
| `specific_heat_J_kg_K` | conduction | number | `3073` | (0, inf) | specific heat of the body (J/(kg K)) |
| `thermal_layers` | layers | keyword | `core` | core or core_shell | core (one node, a skin of no heat capacity) or core_shell (a shell node with its own heat capacity between the core and the skin; Tracy 1982 Fig. 4) |
| `shell_mass_fraction` | layers | number | `0.2` | (-inf, inf) | core_shell: the shell's part of the body mass |
| `shell_position` | layers | number | `0.5` | (-inf, inf) | core_shell: the shell node's place on the conduction path from the core (0) to the skin (1) |
| `blood_flow_heating_g_kg_s` | layers | number | `0` | [0, inf) | blood flow core - shell (core_shell) or core - skin (core) while the outer node is warmer than the core, per kg body mass (g/(kg s)); 0 = none |
| `blood_flow_cooling_g_kg_s` | layers | number | `0` | [0, inf) | the same while the outer node is cooler than the core (g/(kg s)) |
| `blood_specific_heat_J_kg_K` | layers | number | `3600` | (-inf, inf) | specific heat of blood (J/(kg K)) |
| `skin_regions` | layers | keyword | `one` | one or by_medium | one (the exposed skin at one temperature) or by_medium (at the water surface, the skin in the air and the submerged skin as two surfaces, each with its share of the core-to-skin conductance and blood flow) |
| `appendages` | layers | keyword | `none` | none or limbs | none or limbs (a node of its own, exchanging heat with the environment and with the core; Tracy 1982 Fig. 6) |
| `appendage_area_fraction` | layers | number | `0` | (-inf, inf) | limbs: their part of the total area |
| `appendage_mass_fraction` | layers | number | `0` | (-inf, inf) | limbs: their part of the body mass |
| `appendage_diameter_m` | layers | number | `0` | (-inf, inf) | limbs: diameter of a limb, the convection length (m) |
| `appendage_tissue_conductance_W_K` | layers | number | `0` | [0, inf) | limbs: tissue conductance between the core and the limbs (W/K) |
| `blood_flow_appendage_heating_g_kg_s` | layers | number | `0` | [0, inf) | limbs: blood flow core - limbs while the limbs are warmer than the core, per kg body mass (g/(kg s)) |
| `blood_flow_appendage_cooling_g_kg_s` | layers | number | `0` | [0, inf) | limbs: the same while the limbs are cooler than the core (g/(kg s)) |
| `solar_absorptivity` | radiation | number | `0.86` | [0, 1] | solar absorptivity |
| `longwave_absorptivity` | radiation | number | `0.97` | [0, 1] | thermal (long-wave) absorptivity |
| `longwave_emissivity` | radiation | number | `0.97` | [0, 1] | thermal emissivity |
| `view_factor` | radiation | number | `0.9` | [0, 1] | view factor F of the exposed skin to the environment |
| `convection` | convection | keyword | `tracy_frog` | tracy_frog or mixed | tracy_frog (Eqs. 14, 15) or mixed (free and forced by shape) |
| `height_above_ground_m` | convection | number | `0.01` | (-inf, inf) | kowalski_mitchell: height z of the animal above the ground (m) |
| `reynolds_transition` | convection | number | `2000` | (-inf, inf) | tracy_frog: Reynolds number between the two correlations |
| `sherwood_a_low` | convection | number | `0.76` | (-inf, inf) | tracy_frog: Sh = a Re^b, a for low Re |
| `sherwood_b_low` | convection | number | `0.5` | (-inf, inf) | tracy_frog: b for low Re |
| `sherwood_a_high` | convection | number | `0.216` | (-inf, inf) | tracy_frog: a for high Re |
| `sherwood_b_high` | convection | number | `0.667` | (-inf, inf) | tracy_frog: b for high Re |
| `nusselt_c_low` | convection | number | `0.88` | (-inf, inf) | tracy_frog: Nu = c Re^d, c for low Re |
| `nusselt_d_low` | convection | number | `0.5` | (-inf, inf) | tracy_frog: d for low Re |
| `nusselt_c_high` | convection | number | `0.258` | (-inf, inf) | tracy_frog: c for high Re |
| `nusselt_d_high` | convection | number | `0.667` | (-inf, inf) | tracy_frog: d for high Re |
| `skin_wet_fraction` | evaporation | number | `1` | [0, 1] | fraction of the exposed skin evaporating as free water |
| `skin_resistance_s_m` | evaporation | number | `0` | [0, inf) | skin resistance to vapour, in series with the boundary layer (s/m) |
| `eyes_area_fraction` | evaporation | number | `0` | [0, 1] | eye area / total area |
| `eyes_open_min_C` | evaporation | number | `-100` | (-inf, inf) | eyes open (evaporate) above this core temperature (C) |
| `eyes_open_max_C` | evaporation | number | `100` | (-inf, inf) | eyes open below this core temperature (C) |
| `metabolic_coefficient_ml_h` | metabolism | number | `0.013` | (-inf, inf) | oxygen consumption of 1 g at 0 C (ml/h); O2 = coefficient x mass_g^mass_exponent x 10^(temperature_coefficient x T) (Andrews and Pough 1985) |
| `metabolic_mass_exponent` | metabolism | number | `0.8` | (-inf, inf) | exponent of body mass in the oxygen consumption |
| `metabolic_temperature_coefficient_per_C` | metabolism | number | `0.038` | (-inf, inf) | temperature coefficient of the oxygen consumption (log10 per C) |
| `oxygen_extraction_percent` | metabolism | number | `20` | (0, 100] | oxygen extraction efficiency (%) |
| `respiratory_quotient` | metabolism | number | `0.8` | (-inf, inf) | respiratory quotient |
| `exhaled_temperature_fraction` | metabolism | number | `1` | [0, 1] | exhaled air saturated at T_a + f (T_c - T_a): 1 at the core temperature, below 1 cooled by the nasal passages |
| `water_potential` | water | keyword | `polynomial` | polynomial or specific_hydration | polynomial (Tracy Eq. 19) or specific_hydration (ln of hydration) |
| `water_potential_polynomial_bar` | water | numbers | `214.809, -7.03223, 0.0773427, -0.000284802` |  | polynomial: suction (bar) = c0 + c1 h + c2 h^2 + c3 h^3, h = hydration (%) |
| `water_potential_full_J_kg` | water | number | `-707` | (-inf, inf) | specific_hydration: water potential at full hydration (J/kg) |
| `specific_hydration_per_J_kg` | water | number | `0.000304` | (-inf, inf) | specific_hydration: s, d(psi) = d(m) / (s m) (1/(J/kg)) |
| `uptake_conductance_warm_kg_s_per_m4` | water | number | `2.16667e-05` | (-inf, inf) | skin hydraulic conductance K_frog at warm core temperature (kg/(m2 s J/kg) = kg s/m4); 0 = no liquid uptake |
| `uptake_conductance_cold_kg_s_per_m4` | water | number | `6.66667e-06` | (-inf, inf) | K_frog at cold core temperature (kg s/m4) |
| `uptake_warm_C` | water | number | `12` | (-inf, inf) | core temperature (C) at and above which the warm K_frog applies |
| `uptake_cold_C` | water | number | `6` | (-inf, inf) | core temperature (C) at and below which the cold K_frog applies |
| `urination` | water | flag | `true` | true, false | void excess water once fully hydrated (Tracy); false: a full body does not take it up |
| `hydration_lethal` | water | number | `0.65` | [0, 1) | lethal body mass / standard mass |
| `microhabitat` | place | text | `surface` |  | the usual place, where the animal is without a reason to move: surface, water, retreat_open_<d>cm or retreat_shade_<d>cm |
| `shade_percent` | place | number | `0` | [0, 100] | the usual shade at the surface (%) |
| `water_depth_fraction` | place | number | `0` | [0, 1] | the usual depth in water, as a fraction of the pond depth: 0 at the surface (partly emerged, submerged_fraction), 1 at the bottom |
| `active_places` | behaviour | keywords | `surface` | surface and/or water | places the animal can be in when active, in the order tried: surface and/or water (target_range rules) |
| `water_depth_range` | behaviour | numbers | `0, 1` |  | in water: the shallowest and the deepest depth fractions the animal reaches (0 surface, 1 bottom); equal = no thermoregulation in water |
| `enters_water_under_ice` | behaviour | flag | `false` | true, false | whether the animal can enter or leave the water of a pond while ice covers it (water_ice_m), as an aquatic animal can; false: an animal elsewhere waits until the ice melts, one in the water stays |
| `temperature_preferred_C` | behaviour | number | `30` | (-inf, inf) | preferred body temperature T_pref (C) |
| `temperature_voluntary_min_C` | behaviour | number | `24` | (-inf, inf) | voluntary minimum body temperature (C) |
| `temperature_voluntary_max_C` | behaviour | number | `34` | (-inf, inf) | voluntary maximum body temperature (C) |
| `temperature_precision` | behaviour | number | `0` | [0, 1] | precision p of the target range: 1 = as close to T_pref as possible, 0 = move only at the voluntary limits |
| `hydration_voluntary_min` | behaviour | number | `0.85` | (-inf, inf) | voluntary minimum body mass / standard mass |
| `hydration_resume` | behaviour | number | `0.95` | (-inf, inf) | after falling below the minimum, regulate until this body mass / standard mass |
| `regulation_priority` | behaviour | keyword | `hydration` | hydration or temperature | need satisfied first when not both can be: hydration or temperature |
| `drinking_rate_per_h` | drinking | number | `0.5` | [0, inf) | rate: maximum drinking rate, as a fraction of the standard mass per hour (times the water available; falls to 0 over the last 1% of hydration) |
| `drinking_hydration_start` | drinking | number | `0.95` | (-inf, inf) | thirst: the animal drinks when its hydration is below this, until full (with its body temperature at or above CT_min) |
| `refuges` | behaviour | keywords | `soil` | soil and/or water | refuges the animal can use, in the order it tries them: soil (the retreats) and water (needs the water temperature in the microclimate); none given = no refuges |
| `retreat_depths_cm` | behaviour | numbers |  |  | soil depths of the retreats the animal can use (cm), each a depth of the microclimate (DEP of the micro output); empty (the default) = every depth below the surface; no retreats: refuges without soil |
| `retreat_ground` | behaviour | keywords | `open` | open and/or shaded | the ground over the retreats: open and/or shaded, in the order tried at each depth |
| `submerged_fraction` | behaviour | number | `1` | [0, 1] | in water at the surface: fraction of the total area under water (the rest is in air); deeper, all of it |
| `behaviour_active` | behaviour | keyword | `target_range` | target_range or thresholds | rules in the active periods, which say whether the animal stays at the surface (and how) or shelters: target_range (predicted options kept in a target range) or thresholds (thresholds on the steady state, NicheMapR's thermoregulation) |
| `behaviour_shelter` | behaviour | keyword | `first_in_range` | first_in_range, wettest or thresholds | which refuge when the animal shelters: first_in_range (the first refuge in the target range and above the hydration target), wettest (the highest soil water potential, the water 0, between CT_min and CT_max) or thresholds (the shallowest soil between CT_min and CT_max - (CT_max - VT_max)/2, NicheMapR's; no water) |
| `active_periods` | behaviour | keywords | `day, twilight, night` | day, twilight and/or night | periods in which the animal can be at the surface: day, twilight and/or night (threshold rules: twilight alone, at every hour); none given = never |
| `temperature_basking_min_C` | behaviour | number | `17.5` | (-inf, inf) | threshold rules: T_B_min, below it the animal leaves the surface (C) |
| `temperature_emergence_min_C` | behaviour | number | `17.5` | (-inf, inf) | threshold rules: T_RB_min, an animal in a colder burrow stays there (C) |
| `temperature_critical_min_C` | behaviour | number | `6` | (-inf, inf) | critical minimum CT_min (C): threshold rules, lower limit of the burrow soil; wettest shelter, lower limit of the refuges |
| `temperature_critical_max_C` | behaviour | number | `40` | (-inf, inf) | critical maximum CT_max (C): threshold rules, burrow soil below CT_max - (CT_max - VT_max)/2; wettest shelter, upper limit of the refuges |
| `deb_K` | deb | number | `1` | (0, inf) | K: half-saturation coefficient of the functional response X / (X + K), in the units of deb_X (times deb_zoom) |
| `deb_p_Am` | deb | number | `168.6566` | (0, inf) | {p_Am}: maximum surface-specific assimilation rate (J/(cm2 d)) |
| `deb_v` | deb | number | `0.028335` | (0, inf) | v: energy conductance (cm/d) |
| `deb_kap` | deb | number | `0.85208` | (0, 1) | kap: allocation fraction to soma |
| `deb_kap_R` | deb | number | `0.95` | (0, 1] | kap_R: reproduction efficiency (the buffer keeps kap_R of the allocation, the rest is dissipated) |
| `deb_kap_X` | deb | number | `0.85` | (0, 1) | kap_X: digestion efficiency of food to reserve |
| `deb_kap_P` | deb | number | `0.1` | (-inf, inf) | kap_P: faecation efficiency of food to faeces |
| `deb_p_M` | deb | number | `50.3024` | (0, inf) | [p_M]: volume-specific somatic maintenance (J/(cm3 d)) |
| `deb_p_T` | deb | number | `0` | [0, inf) | {p_T}: surface-specific somatic maintenance (J/(cm2 d)) |
| `deb_k_J` | deb | number | `0.002` | [0, inf) | k_J: maturity maintenance rate coefficient (1/d) |
| `deb_E_G` | deb | number | `7827.881` | (0, inf) | [E_G]: specific cost for structure (J/cm3) |
| `deb_E_Hb` | deb | number | `846.1` | (0, inf) | E_Hb: maturity at birth (J) |
| `deb_E_Hp` | deb | number | `14380` | (-inf, inf) | E_Hp: maturity at puberty (J) |
| `deb_E_Hj` | deb | number | `0` | (-inf, inf) | E_Hj: maturity at metamorphosis (J), for the stage larva of a life cycle (birth to E_Hj); 0 = none; romoli: the end of the climax (Gosner stage 46) |
| `deb_E_Hc` | deb | number | `0` | (-inf, inf) | romoli: E_H^GS42, maturity at the start of the metamorphosis climax (Gosner stage 42), J |
| `deb_kap_V` | deb | number | `0.8` | (0, 1] | romoli: kap_V, efficiency of the conversion of tadpole structure to reserve during the climax |
| `deb_b_N` | deb | number | `0` | (-inf, inf) | romoli: b_N, strength of the temperature effect on kappa from birth to the end of the climax (0 = none) |
| `deb_h_a` | deb | number | `1.118e-08` | (-inf, inf) | h_a: Weibull ageing acceleration (1/d2) |
| `deb_s_G` | deb | number | `0.0001` | (-inf, inf) | s_G: Gompertz stress coefficient |
| `deb_E_0` | deb | number | `0` | (-inf, inf) | E_0: initial reserve of an egg (J); 0 = computed so that e at birth is f |
| `deb_zoom` | deb | number | `1` | (0, inf) | zoom factor of the covariation rules: a bigger (above 1) or smaller version of the species, {p_Am} (so {p_Xm}) and deb_K times it, the maturity thresholds times its cube, a given E_0 times its fourth power; 1 = as the parameters give it |
| `deb_del_M` | deb | number | `0.21957` | (0, inf) | del_M: shape coefficient, physical length = L / del_M |
| `deb_T_ref` | deb | number | `293.15` | (-inf, inf) | T_ref: reference temperature of the rates (K) |
| `deb_T_A` | deb | number | `8817` | (-inf, inf) | T_A: Arrhenius temperature (K) |
| `deb_T_L` | deb | number | `279.15` | (-inf, inf) | T_L: lower boundary of the thermal tolerance range (K) |
| `deb_T_H` | deb | number | `306.15` | (-inf, inf) | T_H: upper boundary of the thermal tolerance range (K) |
| `deb_T_AL` | deb | number | `20000` | (-inf, inf) | T_AL: Arrhenius temperature for the decline below T_L (K); 0 = none |
| `deb_T_AH` | deb | number | `20000` | (-inf, inf) | T_AH: Arrhenius temperature for the decline above T_H (K); 0 = none |
| `deb_d_V` | deb | number | `0.3` | (-inf, inf) | d_V: specific density of structure (g dry/cm3) |
| `deb_d_E` | deb | number | `0.3` | (-inf, inf) | d_E: specific density of reserve and reproduction buffer (g dry/cm3) |
| `deb_d_X` | deb | number | `0.3` | (0, 1] | d_X: specific density of food (g dry/cm3); the rest of the food is water |
| `deb_mu_X` | deb | number | `525000` | (-inf, inf) | mu_X: chemical potential of food (J/C-mol) |
| `deb_mu_E` | deb | number | `550000` | (-inf, inf) | mu_E: chemical potential of reserve (J/C-mol) |
| `deb_mu_V` | deb | number | `500000` | (-inf, inf) | mu_V: chemical potential of structure (J/C-mol) |
| `deb_mu_P` | deb | number | `480000` | (-inf, inf) | mu_P: chemical potential of faeces (J/C-mol) |
| `deb_n_X` | deb | numbers | `1, 1.8, 0.5, 0.15` |  | n_X: chemical indices of C, H, O and N of food |
| `deb_n_E` | deb | numbers | `1, 1.8, 0.5, 0.15` |  | n_E: chemical indices of C, H, O and N of reserve |
| `deb_n_V` | deb | numbers | `1, 1.8, 0.5, 0.15` |  | n_V: chemical indices of C, H, O and N of structure |
| `deb_n_P` | deb | numbers | `1, 1.8, 0.5, 0.15` |  | n_P: chemical indices of C, H, O and N of faeces |
| `deb_n_N` | deb | numbers | `1, 0.8, 0.6, 0.8` |  | n_N: chemical indices of C, H, O and N of the nitrogenous waste: ammonia 0,3,0,1; urea 1,4,1,2; uric acid 1,0.8,0.6,0.8 (default) |
| `deb_h_N` | deb | number | `0` | (-inf, inf) | h_N: molar enthalpy of the nitrogenous waste (J/C-mol); 0 = that of ammonia, urea or uric acid, from n_N |
| `deb_E_sm` | deb | number | `350` | (0, inf) | stomach: [E_sm], its capacity in food energy per structural volume (J/cm3); food stays in it t_s = [E_sm] L kap_X / {p_Am} on average |
| `deb_p_Xm` | deb | number | `0` | [0, inf) | stomach: {p_Xm}, the rate food enters it while foraging, a meal (J/cm2/d, at T_ref); higher than the mean maximum {p_Am} / kap_X (Kooijman 2010, section 7.3.1); 0 = computed as 10 {p_Am} / kap_X (NicheMapR's) |
| `deb_del_s0` | deb | number | `0.95` | (0, 1] | stomach: del_s0, the fraction of its capacity below which a satiated animal is hungry again and forages |
| `deb_del_s1` | deb | number | `1` | (0, 1] | stomach: del_s1, the fraction of its capacity at which the animal is satiated and does not forage (threshold rules: and goes to its burrow unless its body temperature has reached T_pref and T_RB_min) |
| `deb_clutch_size` | deb | number | `5` | [1, inf) | eggs per clutch |
| `deb_breeding_start` | deb | keyword | `always` | always, never, day, summer_solstice, autumn_equinox, winter_solstice, spring_equinox, warm, cool or buffer_empty | what opens the breeding season: always, day (deb_breeding_start_day), summer_solstice, autumn_equinox, winter_solstice, spring_equinox (their usual days, by the hemisphere of latitude_deg) or warm (the mean body temperature reaches deb_breeding_start_C); clutches are laid, pregnancies begin and batches are prepared only in it |
| `deb_breeding_end` | deb | keyword | `never` | always, never, day, summer_solstice, autumn_equinox, winter_solstice, spring_equinox, warm, cool or buffer_empty | what closes the breeding season: never, day (deb_breeding_end_day), summer_solstice, autumn_equinox, winter_solstice, spring_equinox, cool (the mean body temperature falls below deb_breeding_end_C) or buffer_empty (the batch has emptied the reproduction buffer; the last, smaller batch is laid) |
| `deb_breeding_start_day` | deb | number | `0` | (-inf, inf) | deb_breeding_start = day: the day of the year (1-366) |
| `deb_breeding_end_day` | deb | number | `0` | (-inf, inf) | deb_breeding_end = day: the day of the year (1-366) |
| `deb_breeding_start_C` | deb | number | `nan` | (-inf, inf) | deb_breeding_start = warm: the mean body temperature (C; NA = not given) |
| `deb_breeding_end_C` | deb | number | `nan` | (-inf, inf) | deb_breeding_end = cool: the mean body temperature (C; NA = not given) |
| `deb_breeding_temperature_d` | deb | number | `1` | (0, inf) | the time scale of the mean body temperature of the warm and cool cues (d; exponential mean) |
| `deb_batch` | deb | keyword | `none` | none or pecquerie | the batch buffer: none (clutches from the reproduction buffer) or pecquerie (Pecquerie et al. 2009: in the season a batch is prepared from the buffer at their rate, and clutches come from the batch) |
| `deb_batch_size` | deb | keyword | `clutch` | clutch or structure | when a batch is complete: clutch (deb_clutch_size eggs of E_0) or structure (deb_batch_J_cm3 per structural volume) |
| `deb_batch_J_cm3` | deb | number | `0` | (-inf, inf) | [E_B]: the energy of a batch per structural volume (J/cm3), with deb_batch_size = structure |
| `deb_lambda` | deb | number | `0` | [0, 1] | lambda: the largest fraction of the year in which the animal breeds, in the batch's preparation rate (0: 1 when always breeding, else the length of a calendar season between two days; with deb_batch = pecquerie it must then be given for a season set otherwise) |
| `deb_lambda_change` | deb | keyword | `none` | none or pregnancy | how lambda changes: none, or pregnancy (it falls by the fraction of the year spent pregnant, and is 0.1 when below 0; NicheMapR's rule) |
| `deb_reproduction_mode` | deb | keyword | `oviparous` | oviparous or viviparous | oviparous (clutches laid as eggs) or viviparous (a litter ready in the season starts a pregnancy; the young develop at the mother's body temperature and are born at deb_young_birth_maturity_J where and when she can spawn) |
| `deb_young_birth_maturity_J` | deb | number | `0` | [0, inf) | viviparous: the maturity of the young at birth (J; 0 = deb_E_Hb) |
| `deb_reproduction` | deb | keyword | `clutches` | clutches or continuous | how the reproduction buffer is emptied where and when the animal can spawn (spawning_places, its voluntary temperatures): clutches (of deb_clutch_size eggs, when the buffer holds one; females) or continuous (all of it every hour, counted as reproductive output, reproduction_released_J, not eggs; males) |
| `foraging_places` | behaviour | keywords | `surface` | surface, retreat and/or water | where the animal can forage (within its voluntary temperatures and hydration, not satiated): surface, retreat (e.g. amphibians feeding underground) and/or water; none given = nowhere |
| `spawning_places` | behaviour | keywords | `surface, retreat, water` | surface, retreat and/or water | where the animal lays a clutch (when its buffer holds one and its body temperature is in the voluntary range): surface, retreat and/or water (e.g. water for pond-breeding amphibians) |
| `deb_faeces_water` | deb | number | `0.73` | [0, 1) | water fraction of the wet faeces |
| `deb_urine_water` | deb | number | `0` | [0, 1) | water fraction of the urine (nitrogenous waste plus water) |

## Run settings

How the run is solved, which processes are on and which formulations are used (`model_settings()`).

| name | topic | type | default | allowed | description |
|---|---|---|---|---|---|
| `mode` | run | keyword | `transient` | transient, steady_state or given | how the body temperature is found: transient (integrated through time), steady_state (the steady state of every row or hour) or given (read from temperature_core_C) |
| `output_interval_s` | run | number | `0` | [0, inf) | output interval (s); 0 = at the environment times |
| `temperature_initial_C` | run | number | `nan` | (-273.15, inf) | initial core temperature (C); NA = air temperature at the start |
| `hydration_initial` | run | number | `1` | (0, 1] | initial body mass / standard mass, above 0 and at most 1 |
| `on_lethal_dehydration` | run | keyword | `stop` | stop or rehydrate | stop, or rehydrate (reset to full hydration, count the event and continue) |
| `on_dry_pond` | run | keyword | `stop` | stop or surface | an animal in the water when the pond dries (water_depth_cm 0): stop the run, or surface (on the dry bed until the water returns) |
| `solver` | run | keyword | `automatic` | dormand_prince, rosenbrock or automatic | the ODE integrator of transient runs: automatic (each of the other two by the stiffness of the moment), dormand_prince (explicit Runge-Kutta 5(4), whose steps stay below about 3 time constants of the body) or rosenbrock (Rodas4, implicit and stable at any step: fast when the body has short time constants, small, wet, in water or with a shell) |
| `solver_tolerance` | run | number | `0.001` | (0, inf) | relative tolerance of the temperatures in the ODE integrator |
| `solver_tolerance_C` | run | number | `0.001` | (0, inf) | absolute tolerance of the temperatures in the ODE integrator (C) |
| `solver_tolerance_water` | run | number | `0.0001` | (0, inf) | relative tolerance of the body mass and the water totals in the ODE integrator, and absolute as a fraction of the standard mass |
| `solver_step_max_s` | run | number | `3600` | (0, inf) | maximum integration step (s) |
| `sky_radiation` | radiation | keyword | `brunt` | brunt or brutsaert | the clear sky where the environment gives none: brunt (Brunt 1932) or brutsaert (Brutsaert 1975) |
| `convection_floor` | convection | flag | `true` | true, false | tracy_frog: free convection as a lower bound (still air) |
| `skin_humidity` | evaporation | keyword | `water_potential` | saturated or water_potential | water_potential (Kelvin equation) or saturated (Tracy) |
| `metabolism` | metabolism | keyword | `auto` | auto, allometric, deb or none | metabolic heat: auto (that of the energy budget when deb runs, else allometric), allometric (Andrews and Pough 1985, the parameters below), deb (that of the energy budget) or none |
| `respiration` | metabolism | flag | `true` | true, false | include respiratory water and heat loss |
| `uptake_radius` | water | keyword | `disk` | disk or printed | disk (pi r0^2 = A_v, reproduces Tracy) or printed (Eq. 2 as printed) |
| `soil_hydraulics` | water | keyword | `campbell` | campbell or skin_limited | campbell (Campbell 1985) or skin_limited |
| `regulation` | behaviour | keywords |  | temperature and/or water | what the animal regulates by choosing its place every hour (needs a microclimate): temperature (its body temperature in the target range) and/or water (its hydration above the voluntary minimum); none given = no behaviour |
| `wet_ground` | drinking | keyword | `none` | none or water_available | the ground at the surface: none (the soil water potential of the environment) or water_available (in the hours with water available at the surface by drinking_water, a > 0, the soil water potential is 0: rain, dew or puddles the skin takes up) |
| `drinking` | drinking | keyword | `none` | none, rate or refill | none, rate (a flux of water into the body, Eq. 1, at drinking_rate_per_h times the water available, where there is water to drink) or refill (at each environment time where there is water, the deficit drunk at once, times the water available; after NicheMapR) |
| `water_light` | pond | keyword | `none` | none or attenuated | the sunlight on the submerged body: none (none reaches it) or attenuated (the light at the depth of the body, exp(-K_d z), K_d = water_light_attenuation_per_m; at the surface the submerged part has the full sunlight) |
| `water_properties` | pond | keyword | `polynomials` | polynomials or reference | the properties of liquid water in the heat exchange with the water: polynomials or reference (Kell 1975 density and expansion, Kestin et al. 1978 viscosity, Ramires et al. 1995 conductivity, Jamieson et al. 1969 specific heat) |
| `shade_step_percent` | behaviour | number | `3` | (-inf, inf) | threshold rules: steps in which shade is added (%) |
| `deb` | deb | keyword | `none` | none, std or romoli | the energy budget (growth, reproduction, metabolic heat and body mass): none, std (the standard DEB model) or romoli (the standard model with the metamorphosis climax, in which the tadpole does not feed and recycles structure into reserve at constant reserve density, and kappa(T) from birth to the end of the climax; Romoli et al. 2025) |
| `feeding` | deb | keyword | `direct` | direct, stomach or stomach_nichemapr | how food is assimilated: direct (while foraging), stomach (food passes through a stomach, which empties in proportion to its content, so the animal assimilates while not foraging; Kooijman 2010 section 7.3.1) or stomach_nichemapr (NicheMapR's: the stomach empties at the full rate {p_Am} L^2 / kap_X while it holds food) |
| `deb_start` | deb | keyword | `birth` | egg, birth, puberty or given | initial state: egg, birth, puberty (reached at constant food f) or given |
| `deb_reserve_scaled_initial` | deb | number | `1` | [0, inf) | given start: scaled reserve density e |
| `deb_structure_initial_cm3` | deb | number | `0.5` | (0, inf) | given start: structural volume V (cm3) |
| `deb_maturity_initial_J` | deb | number | `nan` | [0, inf) | given start: maturity E_H (J); NA = not given: E_H^b (after deb_zoom) |
| `deb_reproduction_initial_J` | deb | number | `0` | [0, inf) | given start: reproduction buffer E_R (J) |
| `deb_stomach_initial_J` | deb | number | `0` | [0, inf) | initial food energy in the stomach E_s (J) |
| `deb_ageing_death` | deb | keyword | `none` | none or median | death from ageing: none (the survival probability S is an output only) or median (the animal dies when S falls below 0.5, the median life span, as DEBtool's get_t50 defines it; the run stops with stop_reason ageing) |
| `deb_c_T` | deb | keyword | `tempcorr` | tempcorr or tempcorr_old | temperature correction factor c_T: tempcorr (DEBtool since 2019, used for Add-my-Pet: the decline below T_L only under T_ref, above T_H only over it) or tempcorr_old (DEBtool's former function: both declines at every temperature) |
| `deb_hydrogen_from_potential` | deb | flag | `true` | true, false | set the H index of food, reserve, structure and faeces from their chemical potentials (as NicheMapR's DEB functions with stoich_mode 0) |

## Environment conditions

What a microclimate or a table does not give: soil, substrate, the pond, food, water to drink (`model_environment()`).

| name | topic | type | default | allowed | description |
|---|---|---|---|---|---|
| `substrate_conductivity_W_m_K` | conduction | number | `0.5` | (-inf, inf) | uniform_heat_generation: substrate thermal conductivity (W/(m K)); environment column overrides; in water from a microclimate, that of the water at its temperature (water_properties) |
| `substrate_depth_m` | conduction | number | `0.025` | (0, inf) | uniform_heat_generation: depth of substrate conduction (m) |
| `substrate_soil_node` | conduction | number | `1` | (-inf, inf) | with a NicheMapR micro output and no behaviour: the soil depth of the ground at the surface, as an index into the micro output's depths (1 = the surface) |
| `solar_diffuse_fraction` | radiation | number | `0.15` | (-inf, inf) | with a NicheMapR micro output: the fraction of the global solar radiation that is diffuse |
| `latitude_deg` | deb | number | `nan` | [-90, 90] | latitude of the site (degrees, negative south; NA = not given): the hemisphere of the breeding season (deb_breeding_start); from a NicheMapR micro output |
| `ground_emissivity` | radiation | number | `1` | [0, 1] | emissivity of the ground where its long-wave radiation is computed from the substrate temperature (1 = black body; Tracy 1982 D7: 1 - ground reflectivity) |
| `convection_enhancement` | convection | number | `1` | (-inf, inf) | multiplier of the forced-convection coefficients |
| `turbulence` | convection | keyword | `none` | none or kowalski_mitchell | none or kowalski_mitchell (forced convection times 1.64 - 0.134 ln(z/L) at the animal's height z; Tracy 1982 Eq. 5) |
| `soil_air_entry_J_kg` | water | number | `-1.5` | (-inf, inf) | campbell: air-entry potential (J/kg) |
| `soil_campbell_b` | water | number | `3.1` | (-inf, inf) | campbell: b |
| `soil_saturated_conductivity_kg_s_per_m3` | water | number | `0.00072` | (-inf, inf) | campbell: saturated conductivity (kg s/m3) |
| `soil_bulk_density_Mg_m3` | water | number | `1.3` | (-inf, inf) | campbell: bulk density (Mg/m3) |
| `soil_mineral_density_Mg_m3` | water | number | `2.56` | (-inf, inf) | campbell: mineral density (Mg/m3) |
| `drinking_water` | drinking | keywords | `always` | always, rain, dew, hours and/or given | when there is water to drink at the surface (any of): always; rain (while the rain of the last drinking_rain_h is at least drinking_rain_mm); dew (from an hour with dew until drinking_dew_h after; the DEW of a micro output, or the ground at or below the dew point of the air); hours (the hours of the day drinking_hours); given (drinking_water_available). In the water always, in retreats never |
| `drinking_rain_mm` | drinking | number | `1` | [0, inf) | rain: the rain of the last drinking_rain_h that leaves water to drink (mm; any rain above 0 at 0) |
| `drinking_rain_h` | drinking | number | `24` | [0, inf) | rain: the hours over which the rain is summed, and so how long its water lasts (h) |
| `drinking_dew_h` | drinking | number | `2` | [0, inf) | dew: the hours the dew lasts after the last hour with dew (h) |
| `drinking_hours` | drinking | numbers | `5, 6, 7, 8` |  | hours: the hours of the day (0-23, the environment's hour, else from the start) with water to drink, e.g. 5, 6, 7, 8 (dew at dawn) |
| `drinking_water_available` | drinking | number | `nan` | [0, 1] | given: the water available at the surface, 0-1 (one value, or one per hour from R or the column of an environment table); NA = not given |
| `temperature_water_profile_C` | pond | numbers |  |  | the water temperature of the pond at evenly spaced depth fractions (0 surface to 1 bottom), an hour x point matrix: a run of aquaclim (run_aqua()) or measured temperatures (one point = uniform water, two = surface and bottom); the temperature at a depth is linear between its points; none = no pond |
| `water_depth_cm` | pond | numbers |  |  | the depth of the pond, one per hour (cm; 0 = dry); none = always water |
| `water_ice_m` | pond | numbers |  |  | the ice on the pond, one per hour (m; a run of aquaclim gives it): while there is ice, an animal elsewhere enters the water only if it can (enters_water_under_ice); none = no ice |
| `water_speed_m_s` | pond | number | `0.01` | [0, inf) | in water: speed of the water past the animal (m/s) |
| `water_light_attenuation_per_m` | pond | number | `nan` | (-inf, inf) | water_light = attenuated: the attenuation coefficient of the light in the water, K_d (1/m; clear water small, turbid or coloured water large); NA = not given |
| `deb_f` | deb | number | `1` | [0, inf) | f: scaled functional response (usually 0-1; above 1, food better than the reference f = 1 of the parameters, as the f of an Add-my-Pet data set), a multiplier of X / (X + K): the animal assimilates (with a stomach, eats) at f = deb_f X / (X + K) |
| `deb_X` | deb | number | `inf` | [0, inf] | X: food density where the animal forages (in the units of deb_K; inf = unlimited, f = deb_f), for the places not given below; hourly: a column of the environment or a value of the microclimate |
| `deb_X_surface` | deb | number | `nan` | [0, inf] | X at the surface; NA = deb_X |
| `deb_X_retreat` | deb | number | `nan` | [0, inf] | X in the retreats; NA = deb_X |
| `deb_X_water` | deb | number | `nan` | [0, inf] | X in the water; NA = deb_X |

