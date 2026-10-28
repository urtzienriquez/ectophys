// Model parameters. Defaults are Tracy's (1976) values for Rana pipiens; where Tracy
// gives no value the default and its source are noted. Several formulations and defaults
// come from other models and sources, acknowledged where they appear: the original source
// where one exists, and NicheMapR's ectotherm model (Kearney and Porter 2017, 2020) for its
// own formulations and values. Values are read from
// a "key = value" text file.

#ifndef ECTOPHYS_IO_PARAMETERS_H
#define ECTOPHYS_IO_PARAMETERS_H

#include <limits>
#include <string>
#include <vector>

namespace ectophys
{

struct Parameters
{
    // ---------------- run control ----------------
    std::string mode = "transient";        // how T_c is found: transient, steady_state or given
    double output_interval_s = 0.0;        // 0 = output at the environment times
    double temperature_initial_C = -999.0; // initial T_c; -999 = first air temperature
    double hydration_initial = 1.0;        // initial body mass / standard mass
    // what a transient run does when the hydration level reaches hydration_lethal:
    // "stop" the run, or "rehydrate" (reset to full hydration, count the event, carry on;
    // useful for long runs without behaviour)
    std::string on_lethal_dehydration = "stop";
    // what happens to an animal in the water when the pond dries (water_depth_cm of the
    // microclimate reaches 0): "stop" the run (an aquatic stage dies), or "surface" (it is on
    // the dry bed, the surface, until the water returns)
    std::string on_dry_pond = "stop";
    // the water temperature between the surface and the bottom of a pond (environment):
    // "linear" (in the depth) or "mixed" (linear, but uniform at the mean when the surface
    // water is denser than the bottom water, as a pond overturns)
    std::string water_profile = "linear";
    // environment values read by the R interface when it builds the environment from a
    // NicheMapR micro output: the soil node of the substrate at the surface (1 = surface), the
    // diffuse fraction of the solar radiation, and a pond, per hour (the water temperature at
    // its surface and bottom, C, and its depth, cm; empty = no pond)
    double substrate_soil_node = 1.0;
    double solar_diffuse_fraction = 0.15;
    // the latitude of the site (degrees, negative south; -999 = not given): the hemisphere of
    // the breeding season of the energy budget (deb_breeding_start); read from a NicheMapR
    // micro output
    double latitude_deg = -999.0;
    std::vector<double> temperature_water_surface_C, temperature_water_bottom_C, water_depth_cm;
    // the water temperature at evenly spaced depth fractions, hour by hour (a pond model's
    // profile, e.g. aquaclim's; read from R as an hour x point matrix)
    std::vector<double> temperature_water_profile_C;

    // ---------------- size (Tracy: standard weight W, g) ----------------
    double standard_mass_g = 60.0;

    // ---------------- body shape and posture ----------------
    // How the areas, silhouettes and lengths of the body are computed (body/geometry.cpp):
    // "allometric": as power functions of the standard mass, a W^b (W in g, areas in cm2,
    //   lengths in cm), with the coefficients below. The defaults are Tracy's (1976) leopard
    //   frog; the presets give other species (presets/lizard.txt: the desert iguana of
    //   NicheMapR's ectotherm model). A species without measured values can borrow another's, marked ASSUMED
    //   in its preset.
    // "cylinder", "ellipsoid": a geometric solid from the mass, the body density and the
    //   axis ratios (after NicheMapR's ectotherm model)
    std::string shape = "allometric";
    double body_density_kg_m3 = 1000.0;
    double shape_ratio_b = 3.0;         // cylinder length/diameter ratio (L = 2 R b); ellipsoid b/a
    double shape_ratio_c = 2.0 / 3.0;   // ellipsoid c/a
    double area_contact_fraction = 0.1; // cylinder and ellipsoid: A_v / total area
    // orientation to the sun, which sets the silhouette (all shapes but allometric with
    // silhouette = zenith): normal_to_sun, parallel_to_sun or average
    std::string orientation = "average";
    // body states: named changes of the body that the animal can take, each a name and
    // fields, e.g. "water_conserving exposed=0.764 when=dry" (core/options.h, BodyState):
    // factors on the exposed and contact areas and the silhouettes, values replacing the
    // solar absorptivity, skin resistance and wet fraction, and the needs (hot, cold, dry)
    // for which behaviour tries them. "usual" (no change) and "pressed" (contact x 1.2,
    // of NicheMapR's thermoregulation, for the threshold rules) are built in; body_states can
    // redefine pressed.
    std::vector<std::string> body_states;
    std::string body_state = "usual"; // the usual body state of the animal
    double convection_length_m = 0.0; // > 0 overrides the shape's convection length

    // ---------------- the allometric shape (W in g, areas in cm2, lengths in cm) ----------------
    // defaults: Tracy (1976) Eqs. 8-11, the leopard frog in the sitting posture
    double area_total_coefficient = 12.39; // Eq. 9: (A_s + A_v) = 12.39 W^0.559
    double area_total_exponent = 0.559;
    double area_contact_coefficient = 0.425; // Eq. 8: A_v = 0.425 W^0.85
    double area_contact_exponent = 0.85;
    // the convection length with convection = tracy_frog, as Tracy's correlations were fitted
    // (with convection = mixed it is the cube root of the volume)
    double snout_vent_coefficient = 2.68; // Eq. 10: L_sv = 2.68 W^0.288 (cm)
    double snout_vent_exponent = 0.288;
    // the silhouette receiving the direct beam:
    // "zenith": Tracy's Eq. 11 at the zenith angle of the sun (the orientation is ignored);
    // "normal_parallel": Eq. 11 at 0 deg normal to the sun and at 90 deg parallel to it, and
    //   their mean in the average posture (orientation);
    // "allometric": the silhouettes normal and parallel to the sun as power functions of the
    //   mass (the coefficients below)
    std::string silhouette = "zenith";
    // Eq. 11: silhouette area as percent of (A_s + A_v), polynomial in z (deg):
    // c0 + c1 z + c2 z^2 + c3 z^3 + c4 z^4
    std::vector<double> silhouette_polynomial = {45.8228, -0.167912, 4.75761e-3, -1.93335e-4, 1.38171e-6};
    // silhouette = allometric: A_normal = a W^b, A_parallel = c W^d (cm2); no default (0)
    double silhouette_normal_coefficient = 0.0;
    double silhouette_normal_exponent = 0.0;
    double silhouette_parallel_coefficient = 0.0;
    double silhouette_parallel_exponent = 0.0;
    // the solid the allometric body is taken as in internal conduction (conduction =
    // uniform_heat_generation) and in free convection: "sphere" or "cylinder" of length 4 R
    std::string shape_solid = "sphere";

    // ---------------- conduction inside the body ----------------
    // "tracy_hemisphere": Tracy Eqs. 6, 7 and Fig. 2 (uses J, k_t and A_c below)
    // "uniform_heat_generation": temperature profile of a body with uniform heat generation
    //   (Bird, Stewart and Lightfoot 1960, as cited in NicheMapR; the ellipsoid of NicheMapR's
    //   ectotherm model, derived by W. Porter). Core to skin k_t V / R^2 times 4 (cylinder, and allometric with
    //   shape_solid = cylinder), 6 (allometric with shape_solid = sphere) or V / S2 times 2
    //   (ellipsoid); substrate to
    //   core A_v k_substrate / substrate_depth_m
    std::string conduction = "tracy_hemisphere";
    double substrate_conductivity_W_m_K = 0.5;  // environment column overrides (NicheMapR's default)
    double substrate_depth_m = 0.025;           // depth of the conduction into the substrate (NicheMapR's)
    double tissue_conductivity_W_m_K = 0.48813; // Tracy's k_t = 0.07 cal/(cm min K) (Chato 1966), x 4.184 / (0.01 x 60)
    // Tracy's J, the surface to volume correction: Eqs. 12 and 13 as printed,
    //   A_sphere = 5.15 V_sphere^0.667,  (A_s + A_v) = 12.39 W^0.559,
    // and J = their ratio for the same volume, "roughly 2.4" (W^0.559 taken as V^0.667);
    // evaluated as the constant 2.4
    double conduction_correction = 2.4;
    // A_c, "surface area of an imaginary plane in the frog's core", is not given by
    // Tracy; A_c = 3.1 W^(2/3) cm2 reproduces his Table 3 predictions (rms 0.02 C).
    double area_core_coefficient = 3.1;
    double area_core_exponent = 2.0 / 3.0;

    // ---------------- heat storage ----------------
    // Tracy gives no value for c_p; the value of NicheMapR's ectotherm model
    double specific_heat_J_kg_K = 3073.0;

    // ---------------- thermal layers, blood flow and appendages (Tracy 1982) ----------------
    // "core": the body is one node, the core, with a skin of no heat capacity (Tracy 1976);
    // "core_shell": a second node, the shell (a layer under the skin), with a heat capacity
    //   of its own, placed along the conduction path from the core to the skin (the two-layer
    //   lumped model of Tracy 1982, Fig. 4; Porter et al. 1973)
    std::string thermal_layers = "core";
    double shell_mass_fraction = 0.2; // core_shell: the shell's part of the body mass (assumed)
    double shell_position = 0.5;      // core_shell: the shell node's place on the conduction path, 0 core to 1 skin
    // blood flow from the core to the shell (core_shell) or to the skin (core), per kg of
    // body mass (g/(kg s)), when the outer node is warmer than the core (heating) and when it
    // is cooler (cooling): q_b = m_b c_b (T_1 - T_2) (Tracy 1982, Eq. 9); 0 = no blood flow
    double blood_flow_heating_g_kg_s = 0.0;
    double blood_flow_cooling_g_kg_s = 0.0;
    double blood_specific_heat_J_kg_K = 3600.0; // c_b (assumed: whole blood)
    // "one": the exposed skin is one surface at one temperature (Tracy 1976); "by_medium": a
    // body at the water surface (0 < submerged_fraction < 1) has two, the skin in the air and
    // the submerged skin, each joined to the inner node by its share of the conductance and
    // of the blood flow
    std::string skin_regions = "one";
    // "none" or "limbs": the appendages as a node of their own (Tracy et al. 1980; Tracy
    // 1982, Fig. 6), a part of the area and mass of the body at one temperature, exchanging
    // heat with the environment over their own area (as cylinders of appendage_diameter_m)
    // and with the core by tissue conduction and blood flow
    std::string appendages = "none";
    double appendage_area_fraction = 0.0;             // limbs: their part of the total area
    double appendage_mass_fraction = 0.0;             // limbs: their part of the body mass
    double appendage_diameter_m = 0.0;                // limbs: the diameter of a limb (the convection length)
    double appendage_tissue_conductance_W_K = 0.0;    // limbs: tissue conduction core - limbs
    double blood_flow_appendage_heating_g_kg_s = 0.0; // limbs: blood flow core - limbs per kg of body mass
    double blood_flow_appendage_cooling_g_kg_s = 0.0;

    // ---------------- radiation (Tracy Eqs. 5 and 6) ----------------
    double solar_absorptivity = 0.86;    // a_i, Fig. 9
    double longwave_absorptivity = 0.97; // alpha
    double longwave_emissivity = 0.97;   // epsilon
    double view_factor = 0.9;            // F
    // the emissivity of the ground where its long-wave radiation is computed from the
    // substrate temperature: R_g = epsilon_g sigma T_g^4 (1: a black body; Tracy 1982, Eq. D7,
    // takes 1 - r, r the ground reflectivity)
    double ground_emissivity = 1.0;
    // the clear sky where the environment gives none: "brunt" (Brunt 1932, as Tracy 1976) or
    // "brutsaert" (Brutsaert 1975, as Tracy 1982, Eq. D8)
    std::string sky_radiation = "brunt";

    // ---------------- convection ----------------
    // "tracy_frog": Tracy Eqs. 14, 15 and Fig. 10 (coefficients below), length L_sv
    // "mixed": the convection of NicheMapR's ectotherm model: free and forced Nusselt numbers
    //   by shape (McAdams 1954; Kreith 1965; Bird, Stewart and Lightfoot 1960), combined as
    //   mixed convection, (Nu_free^3 + Nu_forced^3)^(1/3) (Bird, Stewart and Lightfoot 2002;
    //   all as cited there); Sherwood number from the Colburn analogy; length: cube root of
    //   the volume
    std::string convection = "tracy_frog";
    double convection_enhancement = 1.0; // multiplies the forced Nu and Sh (turbulence in the field)
    // "none" or "kowalski_mitchell": the forced Nu and Sh multiplied by the natural turbulence
    // at the animal's height z, 1.64 - 0.134 ln(z / L) (Kowalski and Mitchell 1976; Tracy
    // 1982, Eq. 5; 0.5 <= z / L < 100, sparse vegetation)
    std::string turbulence = "none";
    double height_above_ground_m = 0.01; // z, the height of the animal's centre (kowalski_mitchell)
    double reynolds_transition = 2000.0;
    double sherwood_a_low = 0.760, sherwood_b_low = 0.500;   // Sh = a Re^b, Re < 2000
    double sherwood_a_high = 0.216, sherwood_b_high = 0.667; // Re > 2000
    double nusselt_c_low = 0.880, nusselt_d_low = 0.500;     // Nu = c Re^d
    double nusselt_c_high = 0.258, nusselt_d_high = 0.667;
    // never let the coefficients fall below free convection from a sphere (needed in still
    // air, where Tracy's correlations go to zero)
    bool convection_floor = true;

    // ---------------- evaporation (Tracy Eq. 3) ----------------
    double skin_wet_fraction = 1.0; // Tracy: the whole of A_s evaporates as free water
    // "saturated" (Tracy: rho_s at 100% RH) or "water_potential" (skin RH from the body water
    // potential, Kelvin equation)
    std::string skin_humidity = "water_potential";
    // below 0 C: skin_temperature (vapour over ice at the skin temperature) or at_zero_C
    // (the skin evaporates as if it were at 0 C, NicheMapR's rule for a living animal)
    std::string skin_below_zero = "skin_temperature";
    // resistance of the skin to vapour, in series with the boundary layer (s/m):
    // 0 for frogs and newts; dry-skinned lizards can use a small wet fraction instead
    double skin_resistance_s_m = 0.0;
    // eyes evaporate as free water while the core is in the open-eye window (NicheMapR's
    // ectotherm model)
    double eyes_area_fraction = 0.0; // of the total area
    double eyes_open_min_C = -100.0; // core temperature at and above which the eyes are open
    double eyes_open_max_C = 100.0;  // and at and below which

    // ---------------- metabolism and respiration (Tracy Eq. 7: M(T_c, W), L V (rho_l - rho_a)) ----------------
    // Tracy neglects both (they nearly cancel): metabolism by Andrews and Pough (1985, as
    // cited in NicheMapR) and the respiration of NicheMapR's ectotherm model; oxygen consumption (ml/h) =
    // metabolic_coefficient x mass_g^metabolic_mass_exponent x 10^(metabolic_temperature_coefficient x T), and
    // respiration from the oxygen demand.
    // the metabolic heat: "auto" (that of the energy budget when it runs, else allometric),
    // "allometric" (Andrews and Pough 1985, below), "deb" (that of the energy budget) or "none"
    std::string metabolism = "auto";
    double metabolic_coefficient = 0.013;             // ml O2 per hour, 1 g at 0 C
    double metabolic_mass_exponent = 0.8;             // exponent of body mass
    double metabolic_temperature_coefficient = 0.038; // log10 per C
    bool respiration = true;
    double oxygen_extraction_percent = 20.0; // oxygen extraction efficiency (NicheMapR's F_O2)
    double respiratory_quotient = 0.8;
    // the exhaled air, saturated at T_ex = T_a + f (T_c - T_a): f = 1 at the core temperature
    // below 1 the nasal passages cool the exhaled air (Welch and Tracy 1977;
    // Tracy 1982, Eq. 14)
    double exhaled_temperature_fraction = 1.0;

    // ---------------- water balance (Tracy Eqs. 1, 2, 4, 19) ----------------
    // water potential vs hydration: "polynomial" (Tracy Eq. 19, coefficients below) or
    // "specific_hydration" (d(psi) = d(mass) / (s mass), so psi = psi_full + ln(hydration) / s;
    // the formulation and defaults of NicheMapR's ectotherm model)
    std::string water_potential = "polynomial";
    double water_potential_full_J_kg = -707.0;     // psi_full, at full hydration
    double specific_hydration_per_J_kg = 0.000304; // s
    // Eq. 19, as printed (p. 305), with Psi_frog the suction (bars, Fig. 15) and theta_frog
    // the hydration level (%):
    //   Psi_frog = -0.000284802 theta^3 + 0.0773427 theta^2 - 7.03223 theta + 0.0214809
    // evaluated with the coefficients c0, c1, c2, c3 below (physiology/water_potential.cpp),
    // in increasing powers, as a negative water potential. The printed c0 = 0.0214809 is a
    // misprint: only 214.809 reproduces Fig. 15 and the values quoted in the text
    // (97% -> 500 mb, 85% -> 1000 mb, 76% -> 2000 mb, 70% -> 4000 mb).
    std::vector<double> water_potential_polynomial = {214.809, -7.03223, 0.0773427, -0.000284802};
    // uptake of liquid water through the skin: Tracy's K_frog at core 12-28 C and at 6 C,
    // linear in between; kg / (m2 s (J/kg)) = Tracy's g / (cm2 min mb) x 1e-3 / (1e-4 x 60 x 0.1)
    double uptake_conductance_warm = 2.16667e-5; // Tracy: 1.3e-5 g / (cm2 min mb)
    double uptake_conductance_cold = 6.66667e-6; // Tracy: 4.0e-6 g / (cm2 min mb)
    double uptake_warm_C = 12.0;                 // core temperature of the warm K_frog and above
    double uptake_cold_C = 6.0;                  // core temperature of the cold K_frog and below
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
    double soil_air_entry_J_kg = -1.5;                   // psi_e, sandy loam
    double soil_campbell_b = 3.1;                        // b, sandy loam
    double soil_saturated_conductivity_kg_s_m3 = 7.2e-4; // K_s, sandy loam
    double soil_bulk_density_Mg_m3 = 1.3;
    double soil_mineral_density_Mg_m3 = 2.56;
    bool urination = true;          // no urination until fully hydrated (Tracy)
    double hydration_lethal = 0.65; // 35% desiccation is lethal (Tracy)

    // ---------------- behaviour (transient runs from a microclimate) ----------------
    // Every hour the animal keeps its body temperature within a target range and its
    // hydration above a voluntary minimum by changing posture, moving into more or less
    // shade, or retreating underground (src/behaviour/behaviour.h).
    // Where the animal is when it has no reason to move (its usual place): "surface" (at
    // shade_percent), the water ("water", at water_depth_fraction) or a retreat,
    // "retreat_open_<d>cm" or "retreat_shade_<d>cm".
    std::string microhabitat = "surface";
    double shade_percent = 0.0;
    double water_depth_fraction = 0.0; // in water: 0 at the surface, 1 at the bottom
    // the places the animal can be in when active: "surface" and/or "water", in the order tried
    std::vector<std::string> active_places = {"surface"};
    // in water, the depths (fractions, 0 surface to 1 bottom) the animal can reach: from
    // the first to the second; a single depth (equal values) = no thermoregulation in water
    std::vector<double> water_depth_range = {0.0, 1.0};
    // behaviour: the setting regulation, any of "temperature" and "water", sets these two
    bool thermoregulation = false;
    // the default temperatures are those of the default lizard of NicheMapR's ectotherm
    // model; set them for others
    double temperature_preferred_C = 30.0;     // T_pref
    double temperature_voluntary_min_C = 24.0; // VT_min
    double temperature_voluntary_max_C = 34.0; // VT_max
    // target range T_pref - (1 - p)(T_pref - VT_min) to T_pref + (1 - p)(VT_max - T_pref):
    // 1 = as close to T_pref as possible, 0 = move only at the voluntary limits
    double temperature_precision = 0.0;
    bool hydroregulation = false;
    double hydration_voluntary_min = 0.85;         // body mass / standard mass
    double hydration_resume = 0.95;                // after falling below the minimum, regulate until this
    std::string regulation_priority = "hydration"; // need satisfied first: hydration or temperature
    // drinking (physiology/drinking.h): "none", "rate" (a flux into the body, Eq. 1) or
    // "refill" (the deficit drunk at once, after NicheMapR); the maximum rate, as a fraction of
    // the standard mass per hour; the thirst threshold (drinks below it, until full)
    std::string drinking = "none";
    double drinking_rate = 0.5;
    double drinking_hydration_start = 0.95;
    // where there is water to drink at the surface (environment; in water always, in
    // retreats never): any of "always", "rain", "dew", "hours", "given"; the rain of the last
    // drinking_rain_hours hours that leaves water (mm); the hours dew stays after the last
    // hour with dew; the hours of the day with water ("hours"); the water available, 0-1,
    // when not given hourly ("given"; -1 = none)
    std::vector<std::string> drinking_water = {"always"};
    // the ground at the surface where there is water (setting): "none" (the soil water
    // potential of the environment) or "water_available" (in the hours with water available
    // at the surface, a > 0 by drinking_water, the skin takes up free water: soil water
    // potential 0; physiology/drinking.h)
    std::string wet_ground = "none";
    double drinking_rain_mm = 1.0;
    double drinking_rain_hours = 24.0;
    double drinking_dew_hours = 2.0;
    std::vector<double> drinking_hours = {5, 6, 7, 8};
    double drinking_water_available = -1.0;
    // the soil depths (cm) of the retreats the animal can use, each a soil node of the
    // microclimate (DEP of the micro output); empty (the default) = every node below the
    // surface, 2.5 to 200 cm with the default nodes of NicheMapR's microclimate model. No
    // retreats: refuges without "soil".
    std::vector<double> retreat_depths_cm;
    // the ground over the retreats: "open" and/or "shaded", in the order tried at each depth
    std::vector<std::string> retreat_ground = {"open"};
    // the refuges the animal can use, in the order it tries them: "soil" (the retreats at
    // retreat_depths_cm) and "water" (needs the water temperature in the microclimate);
    // empty = no refuges
    std::vector<std::string> refuges = {"soil"};
    // in water at the surface: this fraction of the area submerged (deeper: all of it), in
    // water moving at this speed
    double submerged_fraction = 1.0;
    double water_speed_m_s = 0.01;
    // the sunlight on the submerged body (physics/skin_balance.h): "none" (none reaches it) or
    // "attenuated" (the light at the depth of the body, Beer-Lambert with the attenuation
    // coefficient K_d of the water, 1/m, environment; -999 = not given)
    std::string water_light = "none";
    double water_light_attenuation_per_m = -999.0;
    // the properties of liquid water in the heat exchange with the water (physics/convection.h):
    // "polynomials" or "reference" (the reference correlations of Kell 1975, Kestin et al.
    // 1978, Ramires et al. 1995 and Jamieson et al. 1969)
    std::string water_properties = "polynomials";
    // the rules of the hourly choice (behaviour/behaviour.h), split in two:
    // behaviour_active, in the active periods: "target_range" (the predicted body temperature
    // and hydration kept in a target range) or "thresholds" (thresholds on the steady-state
    // body temperature: the thermoregulation of NicheMapR's ectotherm model, Kearney and
    // Porter 2020); it says whether the animal stays at the surface (and how) or shelters
    std::string behaviour_active = "target_range";
    // behaviour_shelter, which refuge when it shelters: "first_in_range" (the first refuge
    // with the predicted temperature and hydration in their targets), "wettest" (the highest
    // soil water potential, the water 0, between CT_min and CT_max) or "thresholds" (NicheMapR's: the
    // shallowest soil between CT_min and CT_max - (CT_max - VT_max) / 2)
    std::string behaviour_shelter = "first_in_range";
    // periods in which the animal can be at the surface; outside them it shelters
    // "day", "twilight" (sun below the horizon, sky still light) and/or "night"; empty = never
    std::vector<std::string> active_periods = {"day", "twilight", "night"};
    // used by the threshold rules (defaults: the default lizard of NicheMapR's ectotherm
    // model); the critical
    // temperatures also by the wettest shelter
    double temperature_basking_min_C = 17.5;   // T_B_min: below it, leave the surface
    double temperature_emergence_min_C = 17.5; // T_RB_min: leave a colder burrow only above it
    double temperature_critical_min_C = 6.0;   // CT_min
    double temperature_critical_max_C = 40.0;  // CT_max
    double shade_step_percent = 3.0;           // steps in which shade is added

    // ---------------- dynamic energy budget (src/deb/) ----------------
    // The standard DEB model (Kooijman 2010): reserve, structure, maturity and reproduction
    // buffer, with an optional stomach and the ageing module. The parameters of the model are
    // named deb_ + their symbol in Add-my-Pet and DEBtool (p_Am, kap, E_Hb, T_A, ...), in the
    // units of Add-my-Pet: cm, J, d and K, rates at the reference temperature T_ref.
    // Defaults: the lizard Eulamprus quoyii of Add-my-Pet (allStat, accepted 2017).
    // the setting deb names the model, "none" (no energy budget), "std" (the standard model)
    // or "romoli" (the standard model with the metamorphosis climax and the
    // temperature-dependent kappa of the tadpole, Romoli et al. 2025; deb_E_Hc, deb_E_Hj,
    // deb_kap_V and deb_b_N), and sets these two
    bool deb = false;
    std::string deb_model = "std";
    // the setting feeding: "direct" (assimilation while foraging) or "stomach" (food passes
    // through a stomach, NicheMapR's gut model) sets this
    bool deb_gut = false;
    // initial state: "egg" (reserve E_0, no structure), "birth", "puberty" (the state
    // reached at constant food f), or "given" (the values below)
    std::string deb_start = "birth";
    double deb_reserve_scaled_initial = 1.0; // e = [E] / [E_m]
    double deb_structure_initial_cm3 = 0.5;  // V
    double deb_maturity_initial_J = 846.1;   // E_H
    double deb_reproduction_initial_J = 0.0; // E_R
    double deb_stomach_initial_J = 0.0;      // E_s
    // the parameters of the model
    // the food: the animal assimilates (or, with a stomach, eats) at the scaled functional
    // response f = deb_f X / (X + K), with X the food density of the place where it forages
    // (an environment condition: deb_X_surface, deb_X_retreat or deb_X_water, or deb_X for
    // a place not given; -1 = not given; constant or, from R, hourly) and K the animal's
    // half-saturation coefficient deb_K, in the units of X; X infinite (the default): f = deb_f
    double deb_f = 1.0;                                     // scaled functional response (a multiplier of X / (X + K))
    double deb_X = std::numeric_limits<double>::infinity(); // food density
    double deb_X_surface = -1.0, deb_X_retreat = -1.0, deb_X_water = -1.0;
    double deb_K = 1.0;         // half-saturation coefficient, in the units of deb_X
    double deb_p_Am = 168.6566; // {p_Am}, maximum surface-specific assimilation rate, J/(cm2 d)
    double deb_v = 0.028335;    // energy conductance, cm/d
    double deb_kap = 0.85208;   // allocation fraction to soma
    double deb_kap_R = 0.95;    // reproduction efficiency
    double deb_kap_X = 0.85;    // digestion efficiency of food to reserve
    double deb_kap_P = 0.1;     // faecation efficiency of food to faeces
    double deb_p_M = 50.3024;   // [p_M], volume-specific somatic maintenance, J/(cm3 d)
    double deb_p_T = 0.0;       // {p_T}, surface-specific somatic maintenance, J/(cm2 d)
    double deb_k_J = 0.002;     // maturity maintenance rate coefficient, 1/d
    double deb_E_G = 7827.881;  // [E_G], specific cost for structure, J/cm3
    double deb_E_Hb = 846.1;    // maturity at birth, J
    double deb_E_Hp = 14380.0;  // maturity at puberty, J
    // maturity at metamorphosis (J; Add-my-Pet E_Hj, abj models); 0 = none. The stage
    // "larva" of a life cycle uses it (birth to E_Hj); with deb = "std" the rates are
    // those of the standard model, with "romoli" it is the end of the climax (Gosner stage 46).
    double deb_E_Hj = 0.0;
    // deb = "romoli" (Romoli et al. 2025): maturity at the start of the metamorphosis
    // climax (Gosner stage 42, their E_H^GS42), J; the efficiency of the conversion of tadpole
    // structure to reserve during the climax, kappa_V (not reported by Romoli et al.; 0.8 is
    // the Add-my-Pet value of the hex model, Llandres et al. 2015); and the strength of the
    // temperature effect on kappa from birth to the end of the climax, b_N (0 = none)
    double deb_E_Hc = 0.0;
    double deb_kap_V = 0.8;
    double deb_b_N = 0.0;
    double deb_h_a = 1.118e-8; // Weibull ageing acceleration, 1/d2
    double deb_s_G = 1.0e-4;   // Gompertz stress coefficient
    double deb_E_0 = 0.0;      // initial reserve of an egg, J; 0 = computed (e at birth = f)
    // the zoom factor of DEB's covariation rules: 1 = the species as its
    // parameters give it; another value, a bigger or smaller version of it (deb/energy_budget.h)
    double deb_zoom = 1.0;
    // the zoom factor of the males (Add-my-Pet z_m, cm; 0 = not given): not used by the model,
    // it is carried to build the males, deb_p_Am = deb_z_m [p_M] / kappa
    double deb_z_m = 0.0;
    double deb_del_M = 0.21957; // shape coefficient: physical length = L / del_M
    double deb_T_ref = 293.15;  // reference temperature, K (20 C)
    double deb_T_A = 8817.0;    // Arrhenius temperature, K
    double deb_T_L = 279.15;    // lower boundary of the tolerance range, K (6 C)
    double deb_T_H = 306.15;    // upper boundary of the tolerance range, K (33 C)
    double deb_T_AL = 20000.0;  // Arrhenius temperature for the decline below T_L, K (0 = none)
    double deb_T_AH = 20000.0;  // Arrhenius temperature for the decline above T_H, K (0 = none)
    // the temperature correction factor c_T: DEBtool's "tempcorr" (Lika and Kooijman 2019; the
    // decline below T_L acts only under T_ref and that above T_H only over it; used for the
    // Add-my-Pet parameters) or "tempcorr_old" (DEBtool's former function: both declines at
    // every temperature, Sharpe and DeMichele 1977)
    std::string deb_c_T = "tempcorr";
    // death from ageing (setting): "none" (the survival S is an output only) or "median" (the
    // animal dies when S falls below 0.5, at the median life span of DEBtool's get_t50,
    // deb/energy_budget.h)
    std::string deb_ageing_death = "none";
    double deb_d_V = 0.3;       // specific density of structure, g dry/cm3
    double deb_d_E = 0.3;       // specific density of reserve (and reproduction buffer), g dry/cm3
    double deb_d_X = 0.3;       // specific density of food, g dry/cm3 (the rest of the food is water)
    double deb_mu_X = 525000.0; // chemical potential of food, J/C-mol
    double deb_mu_E = 550000.0; // chemical potential of reserve, J/C-mol
    double deb_mu_V = 500000.0; // chemical potential of structure, J/C-mol
    double deb_mu_P = 480000.0; // chemical potential of faeces, J/C-mol
    // chemical indices of C, H, O and N of food, reserve, structure, faeces and the
    // nitrogenous waste (as DEBtool's get_N_waste: ammonia 0, 3, 0, 1 (aquatic animals,
    // amphibians in water), urea 1, 4, 1, 2 (amphibians, mammals), uric acid 1, 0.8, 0.6, 0.8
    // (reptiles, birds, insects; the default)), and the molar enthalpy of the nitrogenous
    // waste (0: that of ammonia, urea or uric acid, from the indices)
    std::vector<double> deb_n_X = {1.0, 1.8, 0.5, 0.15};
    std::vector<double> deb_n_E = {1.0, 1.8, 0.5, 0.15};
    std::vector<double> deb_n_V = {1.0, 1.8, 0.5, 0.15};
    std::vector<double> deb_n_P = {1.0, 1.8, 0.5, 0.15};
    std::vector<double> deb_n_N = {1.0, 0.8, 0.6, 0.8};
    double deb_h_N = 0.0; // J/C-mol; 0 = from deb_n_N
    // the H index of food, reserve, structure and faeces set from the chemical potential
    // (as NicheMapR's DEB functions with stoich_mode 0), so that the heat of the mass balance
    // matches the potentials
    bool deb_hydrogen_from_potential = true;
    // stomach (feeding = "stomach", NicheMapR's gut model): {p_Xm}, maximum surface-specific ingestion
    // rate, J/(cm2 d) (the 10 {p_Am} / kap_X of NicheMapR's DEB vignette), and [E_sm], maximum stomach energy per
    // structural volume, J/cm3. A stomach at least deb_stomach_satiation full makes the
    // animal satiated: it does not forage, and with the threshold rules it goes to its burrow
    // unless its body temperature has reached T_pref and T_RB_min (NicheMapR's satiation, gutfill)
    double deb_p_Xm = 1984.195; // 10 x 168.6566 / 0.85
    double deb_E_sm = 350.0;
    double deb_stomach_satiation = 0.75;
    double deb_clutch_size = 5.0; // eggs per clutch
    // how the reproduction buffer is emptied where and when the animal can spawn (adults):
    // "clutches" (of deb_clutch_size eggs, when the buffer holds one; females) or
    // "continuous" (all of it every hour, as reproductive output, not eggs; males)
    std::string deb_reproduction = "clutches";
    // reproduction (deb/reproduction.h). The breeding season opens on a cue and closes on
    // another: deb_breeding_start "always", "day", "summer_solstice", "autumn_equinox",
    // "winter_solstice", "spring_equinox" or "warm"; deb_breeding_end "never", "day", the four
    // events, "cool" or "buffer_empty"; with their days of the year (1-366), their mean body
    // temperatures (C; -999 = not given) and the time scale of that mean (d)
    std::string deb_breeding_start = "always";
    std::string deb_breeding_end = "never";
    double deb_breeding_start_day = 0.0, deb_breeding_end_day = 0.0;
    double deb_breeding_start_C = -999.0, deb_breeding_end_C = -999.0;
    double deb_breeding_temperature_days = 1.0;
    // the batch buffer: "none" (clutches from the reproduction buffer) or "pecquerie"
    // (Pecquerie et al. 2009: in the season a batch is prepared from the buffer); a batch is
    // complete at a clutch of deb_clutch_size eggs ("clutch") or at deb_batch_J_cm3 per
    // structural volume ("structure"); lambda, the fraction of the year in the season of the
    // preparation rate (0 = the length of a calendar season), and how it changes: "none" or
    // "pregnancy" (it falls by the fraction of the year spent pregnant, as in NicheMapR)
    std::string deb_batch = "none";
    std::string deb_batch_size = "clutch";
    double deb_batch_J_cm3 = 0.0;
    double deb_lambda = 0.0;
    std::string deb_lambda_change = "none";
    // "oviparous" (clutches are laid as eggs) or "viviparous" (a litter ready in the season
    // starts a pregnancy; the young develop at the mother's body temperature and are born at
    // the maturity deb_young_birth_maturity_J, 0 = deb_E_Hb, where and when she can spawn)
    std::string deb_reproduction_mode = "oviparous";
    double deb_young_birth_maturity_J = 0.0;
    // where the animal can forage (with the DEB model): at the surface, in its
    // retreats (e.g. amphibians feeding underground), in the water; in each it forages
    // when within its voluntary temperatures and above its voluntary minimum hydration, and
    // not satiated
    std::vector<std::string> foraging_places = {"surface"}; // "surface", "retreat", "water"
    // where the animal lays a clutch (when its buffer holds one and its body temperature is
    // in the voluntary range), e.g. "water" for pond-breeding amphibians
    std::vector<std::string> spawning_places = {"surface", "retreat", "water"};
    // the water of faeces and urine (fractions of their wet mass); with the food water and
    // the metabolic water they enter the water balance
    double deb_faeces_water = 0.73; // the default of NicheMapR's ectotherm model, pct_H_P = 73 (%)
    double deb_urine_water = 0.0;   // its pct_H_N = 0 (%; uric acid: none)

    // ---------------- integrator ----------------
    // the integrator of transient runs (numerics/ode_solver.h): "automatic" (each of the two
    // below by the stiffness of the moment), "dormand_prince" (explicit Runge-Kutta, whose steps
    // stay below about 3 time constants of the body) or "rosenbrock" (implicit, stable at any
    // step: fast for stiff bodies, small, wet, in water or with a shell)
    std::string solver = "automatic";
    // the tolerances of the temperatures, relative and absolute (C)
    double solver_tolerance = 1.0e-3;   // relative tolerance of the temperatures
    double solver_tolerance_C = 1.0e-3; // absolute tolerance of the temperatures
    // the tolerance of the body mass and the water (relative, and absolute as a fraction of
    // the standard mass)
    double solver_tolerance_water = 1.0e-4;
    double solver_step_max_s = 3600.0; // steps are also limited by accuracy and never cross an input time
};

// Reads "key = value" lines ("#" starts a comment) into the parameters; with a kind
// ("parameters", "settings" or "environment"), every key must be of that kind.
void read_parameter_file(const std::string &path, Parameters &parameters, const char *kind = nullptr);
// Sets one parameter from text; throws on unknown keys or bad values.
void set_parameter(Parameters &parameters, const std::string &key, const std::string &value);
// Writes every parameter as "key = value" (used to document a run).
std::string describe_parameters(const Parameters &parameters);
// The kind of a parameter: "parameters" (the modelled animal), "settings" (the modeller's
// choices: mode, processes, formulations, starting state, solver) or "environment"
// (conditions that a microclimate does not give: soil, substrate, water speed, food).
const char *parameter_kind(const std::string &name);
// Tab-separated table: name, kind, type, group, value, description (printed by --defaults).
std::string parameter_table(const Parameters &parameters);

// The first value (by name) that differs between a and b among those for which
// `compared(name)` is true; "" if none does.
std::string first_difference(const Parameters &a, const Parameters &b, bool (*compared)(const std::string &name));

} // namespace ectophys

#endif
