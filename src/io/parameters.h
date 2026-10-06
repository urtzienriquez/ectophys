// Model parameters. Defaults are Tracy's (1976) values for Rana pipiens; where Tracy
// gives no value the default and its source are noted. Several formulations and defaults
// are taken from the ectotherm model of NicheMapR (Kearney and Porter 2017, 2020); they are
// acknowledged where they appear, with the sources NicheMapR follows. Values are read from
// a "key = value" text file.

#ifndef ECTOPHYS_IO_PARAMETERS_H
#define ECTOPHYS_IO_PARAMETERS_H

#include <string>
#include <vector>

namespace ectophys {

struct Parameters {
  // ---------------- run control ----------------
  std::string mode = "transient";         // transient, steady_state, core_from_skin, geometry
  double output_interval_s = 0.0;         // 0 = output at the environment times
  double temperature_initial_C = -999.0;  // initial T_c; -999 = first air temperature
  double hydration_initial = 1.0;         // initial body mass / standard mass
  // what a transient run does when the hydration level reaches hydration_lethal:
  // "stop" the run, or "rehydrate" (reset to full hydration, count the event, carry on;
  // useful for long runs without behaviour)
  std::string on_lethal_dehydration = "stop";

  // ---------------- size (Tracy: standard weight W, g) ----------------
  double standard_mass_g = 60.0;

  // ---------------- body shape and posture ----------------
  // "tracy_frog": Tracy's sitting frog (Eqs. 8-11, coefficients below)
  // "lizard": desert iguana allometry (Porter et al. 1973; silhouettes Porter and Tracy
  //           1984), also used for newts and salamanders
  // "cylinder", "ellipsoid": from mass, density and axis ratios
  // "custom": area_cm2 = a W^b for total, contact, normal and parallel silhouette areas
  //           (area_custom_coefficients, 8 values)
  // (the lizard, cylinder, ellipsoid and custom shapes are those of NicheMapR)
  std::string shape = "tracy_frog";
  double body_density_kg_m3 = 1000.0;
  double shape_ratio_b = 3.0;          // cylinder length/radius ratio; ellipsoid b/a
  double shape_ratio_c = 2.0 / 3.0;    // ellipsoid c/a
  std::vector<double> area_custom_coefficients = {10.4713, 0.688, 0.425, 0.85, 3.798, 0.683, 0.694, 0.743};
  double area_contact_fraction = 0.1;  // A_v / total area for all shapes but tracy_frog
  // orientation to the sun, which sets the silhouette (all shapes but tracy_frog with
  // silhouette = zenith): normal_to_sun, parallel_to_sun or average
  std::string orientation = "average";
  // water-conserving posture (amphibians): part of the exposed skin is folded against the
  // body and the contact with the substrate can change; 1 = no change
  // (the values are to be set from the literature)
  bool water_conserving = false;
  double water_conserving_exposed = 1.0;  // exposed area / that of the normal posture
  double water_conserving_contact = 1.0;  // contact area / that of the normal posture
  double convection_length_m = 0.0;       // > 0 overrides the shape's convection length

  // ---------------- functional allometry of tracy_frog (Tracy Eqs. 8-11; W in g, areas in cm2) ----------------
  double area_total_coefficient = 12.39;    // Eq. 9: A_s + A_v = 12.39 W^0.559
  double area_total_exponent = 0.559;
  double area_contact_coefficient = 0.425;  // Eq. 8: A_v = 0.425 W^0.85
  double area_contact_exponent = 0.85;
  double snout_vent_coefficient = 2.68;     // Eq. 10: L_sv = 2.68 W^0.288 (cm)
  double snout_vent_exponent = 0.288;
  // Eq. 11: silhouette area as percent of (A_s + A_v), polynomial in z (deg):
  // c0 + c1 z + c2 z^2 + c3 z^3 + c4 z^4
  std::vector<double> silhouette_polynomial = {45.8228, -0.167912, 4.75761e-3, -1.93335e-4,
                                               1.38171e-6};
  // "zenith": Eq. 11 at the zenith angle of the sun (the orientation to the sun is ignored);
  // "normal_parallel": Eq. 11 at 0 deg normal to the sun and at 90 deg parallel to it, and
  // their mean in the average posture (orientation), as NicheMapR's leopard frog shape
  std::string silhouette = "zenith";

  // ---------------- conduction inside the body ----------------
  // "tracy_hemisphere": Tracy Eqs. 6, 7 and Fig. 2 (uses J, k_t and A_c below)
  // "uniform_heat_generation": temperature profile of a body with uniform heat generation
  //   (Bird, Stewart and Lightfoot 1960; the ellipsoid derived by W. Porter), as in
  //   NicheMapR. Core to skin k_t V / R^2 times 4 (cylinder, lizard, custom), 6
  //   (tracy_frog shape, treated as a sphere) or V / S2 times 2 (ellipsoid); substrate to
  //   core A_v k_substrate / substrate_depth_m
  std::string conduction = "tracy_hemisphere";
  double substrate_conductivity_W_m_K = 0.5;  // environment column overrides (NicheMapR's default)
  double substrate_depth_m = 0.025;           // depth of the conduction into the substrate (NicheMapR's)
  double tissue_conductivity_W_m_K = 0.48813; // k_t = 0.07 cal/(cm min K) (Chato 1966)
  double conduction_correction = 2.4;         // Tracy's J, the surface to volume correction
  // A_c, "surface area of an imaginary plane in the frog's core", is not given by
  // Tracy; A_c = 3.1 W^(2/3) cm2 reproduces his Table 3 predictions (rms 0.02 C).
  double area_core_coefficient = 3.1;
  double area_core_exponent = 2.0 / 3.0;

  // ---------------- heat storage ----------------
  // Tracy gives no value for c_p; the default of NicheMapR
  double specific_heat_J_kg_K = 3073.0;

  // ---------------- radiation (Tracy Eqs. 5 and 6) ----------------
  double solar_absorptivity = 0.86;     // a_i, Fig. 9
  double longwave_absorptivity = 0.97;  // alpha
  double longwave_emissivity = 0.97;    // epsilon
  double view_factor = 0.9;             // F

  // ---------------- convection ----------------
  // "tracy_frog": Tracy Eqs. 14, 15 and Fig. 10 (coefficients below), length L_sv
  // "mixed": free and forced Nusselt numbers by shape (McAdams 1954; Kreith 1965; Bird,
  //   Stewart and Lightfoot 1960), combined as mixed convection, (Nu_free^3 +
  //   Nu_forced^3)^(1/3) (Bird, Stewart and Lightfoot 2002); Sherwood number from the
  //   Colburn analogy; length: cube root of the volume (as NicheMapR's convection)
  std::string convection = "tracy_frog";
  double convection_enhancement = 1.0;  // multiplies the forced Nu and Sh (turbulence in the field)
  double reynolds_transition = 2000.0;
  double sherwood_a_low = 0.760, sherwood_b_low = 0.500;    // Sh = a Re^b, Re < 2000
  double sherwood_a_high = 0.216, sherwood_b_high = 0.667;  // Re > 2000
  double nusselt_c_low = 0.880, nusselt_d_low = 0.500;      // Nu = c Re^d
  double nusselt_c_high = 0.258, nusselt_d_high = 0.667;
  // never let the coefficients fall below free convection from a sphere (needed in still
  // air, where Tracy's correlations go to zero)
  bool convection_floor = true;

  // ---------------- evaporation (Tracy Eq. 3) ----------------
  double skin_wet_fraction = 1.0;  // Tracy: the whole of A_s evaporates as free water
  // "saturated" (Tracy: rho_s at 100% RH) or "water_potential" (skin RH from the body water
  // potential, Kelvin equation)
  std::string skin_humidity = "water_potential";
  // below 0 C: skin_temperature (vapour over ice at the skin temperature) or at_zero_C
  // (the skin evaporates as if it were at 0 C, as NicheMapR does for a live animal)
  std::string skin_below_zero = "skin_temperature";
  // resistance of the skin to vapour, in series with the boundary layer (s/m):
  // 0 for frogs and newts; dry-skinned lizards can use a small wet fraction instead
  double skin_resistance_s_m = 0.0;
  // eyes evaporate as free water while the core is in the open-eye window (from NicheMapR)
  double eyes_area_fraction = 0.0;  // of the total area
  double eyes_open_min_C = -100.0;  // core temperature at and above which the eyes are open
  double eyes_open_max_C = 100.0;   // and at and below which

  // ---------------- metabolism and respiration (Tracy Eq. 7: M(T_c, W), L V (rho_l - rho_a)) ----------------
  // Tracy neglects both (they nearly cancel); those of NicheMapR are used: metabolism by
  // Andrews and Pough (1985), oxygen consumption (ml/h) = metabolic_coefficient
  // x mass_g^metabolic_mass_exponent x 10^(metabolic_temperature_coefficient x T), and
  // respiration from the oxygen demand.
  bool metabolism = true;
  double metabolic_coefficient = 0.013;              // ml O2 per hour, 1 g at 0 C
  double metabolic_mass_exponent = 0.8;              // exponent of body mass
  double metabolic_temperature_coefficient = 0.038;  // log10 per C
  bool respiration = true;
  double oxygen_extraction_percent = 20.0;           // oxygen extraction efficiency
  double respiratory_quotient = 0.8;

  // ---------------- water balance (Tracy Eqs. 1, 2, 4, 19) ----------------
  // water potential vs hydration: "polynomial" (Tracy Eq. 19, coefficients below) or
  // "specific_hydration" (d(psi) = d(mass) / (s mass), so psi = psi_full + ln(hydration) / s;
  // the formulation and defaults of NicheMapR)
  std::string water_potential = "polynomial";
  double water_potential_full_J_kg = -707.0;      // psi_full, at full hydration
  double specific_hydration_per_J_kg = 0.000304;  // s
  // Eq. 19 polynomial, water potential (bars of suction) vs hydration level (%):
  // c3 theta^3 + c2 theta^2 + c1 theta + c0. The paper prints c0 = 0.0214809, a
  // misprint: only 214.809 reproduces Fig. 15 and the values quoted in the text
  // (97% -> 500 mb, 85% -> 1000 mb, 76% -> 2000 mb, 70% -> 4000 mb).
  std::vector<double> water_potential_polynomial = {214.809, -7.03223, 0.0773427, -0.000284802};
  // uptake of liquid water through the skin: K_frog, 1.3e-5 g/(cm2 min mb) at core
  // 12-28 C and 4.0e-6 at 6 C, linear in between
  double uptake_conductance_warm = 2.16667e-5;  // kg / (m2 s (J/kg))
  double uptake_conductance_cold = 6.66667e-6;
  double uptake_warm_C = 12.0;                  // core temperature of the warm K_frog and above
  double uptake_cold_C = 6.0;                   // core temperature of the cold K_frog and below
  // Radius r_0 of the hemisphere through which soil water reaches the frog.
  // "disk": pi r_0^2 = A_v (hemisphere area 2 A_v); reproduces Tracy's Table 6 and
  // Fig. 18 predictions. "printed": r_0 = sqrt(A_v / (2 pi)) as Eq. 2 is printed.
  std::string uptake_radius = "disk";
  // Soil capillary conductivity k_soil and diffusivity D of Eq. 2, when the environment
  // does not give them. "campbell" (Campbell 1985; Campbell and Norman 1998 Table 9.1):
  //   theta = theta_s (psi_e / psi)^(1/b),  k_soil = K_s (psi_e / psi)^(2 + 3/b),
  //   D = k_soil d(psi)/d(theta) / rho_w = k_soil b |psi| / (rho_w theta)   (Tracy Eq. I-9)
  // with theta_s = 1 - bulk density / mineral density. Default soil: sandy loam.
  // "skin_limited": k_soil infinite (the soil never limits uptake).
  std::string soil_hydraulics = "campbell";
  double soil_air_entry_J_kg = -1.5;                    // psi_e, sandy loam
  double soil_campbell_b = 3.1;                         // b, sandy loam
  double soil_saturated_conductivity_kg_s_m3 = 7.2e-4;  // K_s, sandy loam
  double soil_bulk_density_Mg_m3 = 1.3;
  double soil_mineral_density_Mg_m3 = 2.56;
  bool urination = true;           // no urination until fully hydrated (Tracy)
  double hydration_lethal = 0.65;  // 35% desiccation is lethal (Tracy)

  // ---------------- behaviour (transient runs from a microclimate) ----------------
  // Every hour the animal keeps its body temperature within a target range and its
  // hydration above a voluntary minimum by changing posture, moving into more or less
  // shade, or retreating underground (src/behaviour/behaviour.h).
  // Where the animal is when it has no reason to move: "surface" (at shade_percent), the
  // water ("water") or a retreat, "retreat_open_<d>cm" or "retreat_shade_<d>cm".
  std::string microhabitat = "surface";
  double shade_percent = 0.0;
  bool thermoregulation = false;
  // the default temperatures are those of NicheMapR's default lizard; set them for others
  double temperature_preferred_C = 30.0;      // T_pref
  double temperature_voluntary_min_C = 24.0;  // VT_min
  double temperature_voluntary_max_C = 34.0;  // VT_max
  // target range T_pref - (1 - p)(T_pref - VT_min) to T_pref + (1 - p)(VT_max - T_pref):
  // 1 = as close to T_pref as possible, 0 = move only at the voluntary limits
  double temperature_precision = 0.0;
  bool hydroregulation = false;
  double hydration_voluntary_min = 0.85;  // body mass / standard mass
  double hydration_resume = 0.95;         // after falling below the minimum, regulate until this
  std::string regulation_priority = "hydration";  // need satisfied first: hydration or temperature
  std::vector<double> retreat_depths_cm = {2.5, 5, 10, 15, 20, 30, 50, 100, 200};  // empty: no retreats
  std::string retreat_ground = "open";  // retreats under open or shaded ground, or both
  // water (microhabitat "water", needs the water temperature in the microclimate): the
  // animal can go into the water as a refuge (target_range rules), with this fraction of its
  // area submerged, in water moving at this speed
  bool water_refuge = false;
  double submerged_fraction = 1.0;
  double water_speed_m_s = 0.01;
  // the rules of the hourly choice (behaviour/behaviour.h): "target_range" (the predicted
  // body temperature and hydration kept in a target range) or "thresholds" (thresholds on
  // the steady-state body temperature: the thermoregulation of NicheMapR's ectotherm model,
  // Kearney and Porter 2020)
  std::string behaviour_rules = "target_range";
  // periods in which the animal can be at the surface; outside them it goes to a retreat
  bool active_day = true;
  bool active_twilight = true;  // sun below the horizon, sky still light
  bool active_night = true;
  // used by the threshold rules (defaults: NicheMapR's default lizard)
  double temperature_basking_min_C = 17.5;    // T_B_min: below it, leave the surface
  double temperature_emergence_min_C = 17.5;  // T_RB_min: leave a colder burrow only above it
  double temperature_critical_min_C = 6.0;    // CT_min
  double temperature_critical_max_C = 40.0;   // CT_max
  double shade_step_percent = 3.0;            // steps in which shade is added

  // ---------------- integrator ----------------
  double solver_tolerance = 1.0e-6;   // relative tolerance
  double solver_tolerance_C = 1.0e-5; // absolute tolerance of the core temperature
  double solver_step_max_s = 3600.0;  // steps are also limited by accuracy and never cross an input time
};

// Reads "key = value" lines ("#" starts a comment) into the parameters.
void read_parameter_file(const std::string& path, Parameters& parameters);
// Sets one parameter from text; throws on unknown keys or bad values.
void set_parameter(Parameters& parameters, const std::string& key, const std::string& value);
// Writes every parameter as "key = value" (used to document a run).
std::string describe_parameters(const Parameters& parameters);
// Tab-separated table: name, group, value, description (printed by --defaults).
std::string parameter_table(const Parameters& parameters);

}  // namespace ectophys

#endif
