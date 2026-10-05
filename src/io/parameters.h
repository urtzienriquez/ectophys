// Model parameters. Defaults are Tracy's (1976) values for Rana pipiens; where
// Tracy gives no value, or where NicheMapR made a different decision, the default
// and its source are noted. Values are read from a "key = value" text file.

#ifndef ECTOPHYS_IO_PARAMETERS_H
#define ECTOPHYS_IO_PARAMETERS_H

#include <string>
#include <vector>

namespace frog {

struct Parameters {
  // ---------------- run control ----------------
  std::string mode = "transient";  // transient, steady_state, core_from_surface, geometry
  double output_interval_s = 0.0;  // 0 = output at the environment times
  double initial_core_temperature_C = -999.0;  // -999 = first air temperature
  double initial_hydration_level = 1.0;        // body mass / standard mass
  // what a transient run does when the hydration level reaches lethal_hydration_level:
  // "stop" the run, or "rehydrate" (reset to full hydration, count the event, carry on;
  // useful for long runs without behaviour)
  std::string on_lethal_dehydration = "stop";

  // ---------------- size (Tracy: standard weight W, g) ----------------
  double standard_mass_g = 60.0;

  // ---------------- body shape ----------------
  // "tracy_frog": Tracy's sitting frog (Eqs. 8-11, coefficients below)
  // "lizard": NicheMapR shape 3, desert iguana allometry (Porter et al. 1973), also used
  //           for newts and salamanders
  // "cylinder", "ellipsoid": NicheMapR shapes 1 and 2 from mass, density and axis ratios
  // "custom_allometry": NicheMapR shape 5, area_cm2 = a W^b for total, contact, normal
  //           and parallel silhouette areas (custom_area_coefficients, 8 values)
  std::string shape = "tracy_frog";
  double body_density_kg_m3 = 1000.0;
  double shape_ratio_b = 3.0;          // NicheMapR shape_b: cylinder length/radius ratio; ellipsoid b/a
  double shape_ratio_c = 2.0 / 3.0;    // NicheMapR shape_c: ellipsoid c/a
  std::vector<double> custom_area_coefficients = {10.4713, 0.688, 0.425, 0.85, 3.798, 0.683, 0.694, 0.743};
  double contact_area_fraction = 0.1;  // A_v / total area for all shapes but tracy_frog (NicheMapR pct_cond)
  // silhouette (all shapes but tracy_frog with frog_silhouette = zenith): normal_to_sun,
  // parallel_to_sun or average
  std::string sun_posture = "average";
  // water-conserving posture (amphibians): part of the exposed skin is folded against the
  // body (NicheMapR pct_touch) and the contact with the substrate can change; 1 = no change
  // (the values are to be set from the literature)
  bool water_conserving_posture = false;
  double water_conserving_exposed_fraction = 1.0;  // exposed area / that of the normal posture
  double water_conserving_contact_fraction = 1.0;  // contact area / that of the normal posture
  double characteristic_length_m = 0.0;  // > 0 overrides the shape's convection length

  // ---------------- functional allometry of tracy_frog (Tracy Eqs. 8-11; W in g, areas in cm2) ----------------
  double total_area_coefficient = 12.39;   // Eq. 9: A_s + A_v = 12.39 W^0.559
  double total_area_exponent = 0.559;
  double contact_area_coefficient = 0.425; // Eq. 8: A_v = 0.425 W^0.85
  double contact_area_exponent = 0.85;
  double snout_vent_coefficient = 2.68;    // Eq. 10: L_sv = 2.68 W^0.288 (cm)
  double snout_vent_exponent = 0.288;
  // Eq. 11: silhouette area as percent of (A_s + A_v), polynomial in z (deg):
  // c0 + c1 z + c2 z^2 + c3 z^3 + c4 z^4
  std::vector<double> silhouette_polynomial = {45.8228, -0.167912, 4.75761e-3, -1.93335e-4,
                                               1.38171e-6};
  // zenith: Eq. 11 at the zenith angle of the sun (the orientation to the sun is ignored);
  // nichemapr: NicheMapR shape 4, Eq. 11 at 0 deg normal to the sun, at 90 deg parallel to
  // it, and their mean in the average posture (sun_posture)
  std::string frog_silhouette = "zenith";

  // ---------------- conduction inside the body ----------------
  // "tracy_hemisphere": Tracy Eqs. 6, 7 and Fig. 2 (uses J, k_t and A_c below)
  // "uniform_heat_generation": NicheMapR. Core to surface k_t V / R^2 times 4 (cylinder,
  //   lizard, custom), 6 (tracy_frog shape, treated as a sphere) or V / S2 times 2
  //   (ellipsoid); substrate to core A_v k_substrate / substrate_conduction_depth
  std::string internal_conduction = "tracy_hemisphere";
  double substrate_conductivity_W_m_K = 0.5;   // NicheMapR default; environment column overrides
  double substrate_conduction_depth_m = 0.025; // NicheMapR COND.f
  double tissue_conductivity_W_m_K = 0.48813;   // k_t = 0.07 cal/(cm min K) (Chato 1966)
  double surface_to_volume_correction = 2.4;    // J
  // A_c, "surface area of an imaginary plane in the frog's core", is not given by
  // Tracy; A_c = 3.1 W^(2/3) cm2 reproduces his Table 3 predictions (rms 0.02 C).
  double core_area_coefficient = 3.1;
  double core_area_exponent = 2.0 / 3.0;

  // ---------------- heat storage ----------------
  // Tracy gives no value for c_p; NicheMapR default
  double specific_heat_J_kg_K = 3073.0;

  // ---------------- radiation (Tracy Eqs. 5 and 6) ----------------
  double solar_absorptivity = 0.86;     // a_i, Fig. 9
  double longwave_absorptivity = 0.97;  // alpha
  double longwave_emissivity = 0.97;    // epsilon
  double view_factor = 0.9;             // F

  // ---------------- convection ----------------
  // "tracy_frog": Tracy Eqs. 14, 15 and Fig. 10 (coefficients below), length L_sv
  // "nichemapr": NicheMapR CONV.f, free and forced Nusselt numbers by shape, combined as
  //   (Nu_free^3 + Nu_forced^3)^(1/3); Sherwood number from the Colburn analogy
  std::string convection = "tracy_frog";
  double convection_enhancement = 1.0;  // NicheMapR conv_enhance (multiplies forced Nu, Sh)
  double reynolds_transition = 2000.0;
  double sherwood_a_low = 0.760, sherwood_b_low = 0.500;   // Re < 2000
  double sherwood_a_high = 0.216, sherwood_b_high = 0.667; // Re > 2000
  double nusselt_c_low = 0.880, nusselt_d_low = 0.500;
  double nusselt_c_high = 0.258, nusselt_d_high = 0.667;
  // NicheMapR decision: never let the coefficients fall below free convection from a
  // sphere (needed in still air, where Tracy's correlations go to zero)
  bool free_convection_floor = true;

  // ---------------- evaporation (Tracy Eq. 3) ----------------
  double skin_wet_fraction = 1.0;  // Tracy: the whole of A_s evaporates as free water
  // "saturated" (Tracy: rho_s at 100% RH) or "water_potential" (NicheMapR: skin RH
  // from the body water potential, Kelvin equation)
  std::string skin_humidity = "water_potential";
  // below 0 C: skin_temperature (vapour over ice at the skin temperature) or at_zero_C
  // (NicheMapR SEVAP.f for a live animal: the skin evaporates as if it were at 0 C)
  std::string skin_vapour_below_zero = "skin_temperature";
  // resistance of the skin to vapour, in series with the boundary layer (s/m):
  // 0 for frogs and newts; NicheMapR lizards use a small wet fraction instead
  double skin_vapour_resistance_s_m = 0.0;
  // eyes evaporate as free water while the core is in the open-eye window (NicheMapR)
  double eye_area_fraction = 0.0;  // of the total area (NicheMapR pct_eyes / 100)
  double eyes_open_min_temperature_C = -100.0;
  double eyes_open_max_temperature_C = 100.0;

  // ---------------- metabolism and respiration (Tracy Eq. 7: M(T_c, W), L V (rho_l - rho_a)) ----------------
  // Tracy neglects both (they nearly cancel); the NicheMapR formulations are used.
  bool include_metabolism = true;
  double metabolic_coefficient = 0.013;              // NicheMapR M_1
  double metabolic_mass_exponent = 0.8;              // M_2
  double metabolic_temperature_coefficient = 0.038;  // M_3
  bool include_respiration = true;
  double oxygen_extraction_efficiency_percent = 20.0;
  double respiratory_quotient = 0.8;

  // ---------------- water balance (Tracy Eqs. 1, 2, 4, 19) ----------------
  // water potential vs hydration: "polynomial" (Tracy Eq. 19, coefficients below) or
  // "specific_hydration" (NicheMapR: d(psi) = d(mass) / (s mass), so
  // psi = psi_full + ln(hydration) / s)
  std::string water_potential_model = "polynomial";
  double water_potential_full_hydration_J_kg = -707.0;  // NicheMapR psi_body
  double specific_hydration_per_J_kg = 0.000304;         // NicheMapR spec_hyd_body
  // Eq. 19 polynomial, water potential (bars of suction) vs hydration level (%):
  // c3 theta^3 + c2 theta^2 + c1 theta + c0. The paper prints c0 = 0.0214809, a
  // misprint: only 214.809 reproduces Fig. 15 and the values quoted in the text
  // (97% -> 500 mb, 85% -> 1000 mb, 76% -> 2000 mb, 70% -> 4000 mb).
  std::vector<double> water_potential_polynomial = {214.809, -7.03223, 0.0773427, -0.000284802};
  // K_frog: 1.3e-5 g/(cm2 min mb) at core 12-28 C; 4.0e-6 at 6 C
  double hydraulic_conductance_warm = 2.16667e-5;  // kg / (m2 s (J/kg))
  double hydraulic_conductance_cold = 6.66667e-6;
  double hydraulic_conductance_warm_temperature_C = 12.0;
  double hydraulic_conductance_cold_temperature_C = 6.0;
  // Radius r_0 of the hemisphere through which soil water reaches the frog.
  // "disk": pi r_0^2 = A_v (hemisphere area 2 A_v); reproduces Tracy's Table 6 and
  // Fig. 18 predictions. "printed": r_0 = sqrt(A_v / (2 pi)) as Eq. 2 is printed.
  std::string soil_contact_radius = "disk";
  // Soil capillary conductivity k_soil and diffusivity D of Eq. 2, when the environment
  // does not give them. "campbell" (NicheMapR INFIL.f, Campbell and Norman 1998 Table 9.1):
  //   theta = theta_s (psi_e / psi)^(1/b),  k_soil = K_s (psi_e / psi)^(2 + 3/b),
  //   D = k_soil d(psi)/d(theta) / rho_w = k_soil b |psi| / (rho_w theta)   (Tracy Eq. I-9)
  // with theta_s = 1 - bulk density / mineral density. Default soil: sandy loam.
  // "skin_limited": k_soil infinite (the soil never limits uptake).
  std::string soil_hydraulics = "campbell";
  double soil_air_entry_potential_J_kg = -1.5;          // psi_e, sandy loam
  double soil_campbell_b = 3.1;                         // b, sandy loam
  double soil_saturated_conductivity_kg_s_m3 = 7.2e-4;  // K_s, sandy loam
  double soil_bulk_density_Mg_m3 = 1.3;                 // NicheMapR default
  double soil_mineral_density_Mg_m3 = 2.56;             // NicheMapR default
  bool allow_urination = true;   // no urination until fully hydrated (Tracy)
  double lethal_hydration_level = 0.65;  // 35% desiccation is lethal (Tracy)

  // ---------------- behaviour (transient runs from a microclimate) ----------------
  // Every hour the animal keeps its body temperature within a target range and its
  // hydration above a voluntary minimum by changing posture, moving into more or less
  // shade, or retreating underground (src/behaviour/behaviour.h).
  // Where the animal is when it has no reason to move: "surface" (at shade_percent) or a
  // retreat, "retreat_open_<d>cm" or "retreat_shade_<d>cm".
  std::string microhabitat = "surface";
  double shade_percent = 0.0;
  bool thermoregulation = false;
  double preferred_temperature_C = 30.0;          // T_pref (NicheMapR T_pref)
  double voluntary_minimum_temperature_C = 24.0;  // VT_min (NicheMapR T_F_min)
  double voluntary_maximum_temperature_C = 34.0;  // VT_max (NicheMapR T_F_max)
  // target range T_pref - (1 - p)(T_pref - VT_min) to T_pref + (1 - p)(VT_max - T_pref):
  // 1 = as close to T_pref as possible, 0 = move only at the voluntary limits
  double thermoregulation_precision = 0.0;
  bool hydroregulation = false;
  double voluntary_minimum_hydration = 0.85;  // body mass / standard mass (NicheMapR pct_H_R = 15)
  double resume_hydration = 0.95;             // after falling below the minimum, regulate until this
  std::string regulation_priority = "hydration";  // need satisfied first: hydration or temperature
  std::vector<double> retreat_depths_cm = {2.5, 5, 10, 15, 20, 30, 50, 100, 200};  // empty: no retreats
  std::string retreat_ground = "open";  // retreats under open or shaded ground, or both
  // the rules of the hourly choice: "ectophys" (behaviour/behaviour.h) or "nichemapr" (the
  // thermoregulation of NicheMapR's ectotherm model: ECTOTHERM.f, THERMO.f, SELDEP.f)
  std::string behaviour_rules = "ectophys";
  // periods in which the animal can be at the surface (NicheMapR diurn, crepus, nocturn);
  // outside them it goes to a retreat
  bool active_by_day = true;
  bool active_at_twilight = true;   // sun below the horizon, sky still light
  bool active_at_night = true;
  // used by the nichemapr rules
  double basking_minimum_temperature_C = 17.5;    // NicheMapR T_B_min: below it, leave the surface
  double emergence_minimum_temperature_C = 17.5;  // NicheMapR T_RB_min: leave a colder burrow only above it
  double critical_minimum_temperature_C = 6.0;    // NicheMapR CT_min
  double critical_maximum_temperature_C = 40.0;   // NicheMapR CT_max
  double shade_step_percent = 3.0;                // NicheMapR delta_shade

  // ---------------- integrator ----------------
  double relative_tolerance = 1.0e-6;
  double temperature_tolerance_C = 1.0e-5;  // absolute tolerance of the core temperature
  double maximum_step_s = 3600.0;  // steps are also limited by accuracy and never cross an input time
};

// Reads "key = value" lines ("#" starts a comment) into the parameters.
void read_parameter_file(const std::string& path, Parameters& parameters);
// Sets one parameter from text; throws on unknown keys or bad values.
void set_parameter(Parameters& parameters, const std::string& key, const std::string& value);
// Writes every parameter as "key = value" (used to document a run).
std::string describe_parameters(const Parameters& parameters);
// Tab-separated table: name, group, value, description (printed by --defaults).
std::string parameter_table(const Parameters& parameters);

}  // namespace frog

#endif
