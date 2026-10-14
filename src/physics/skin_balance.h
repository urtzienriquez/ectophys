// Energy balance of the exposed skin (Tracy 1976, Eq. 6, the "exposed dorsal surface"),
// solved for the skin temperature T_s. It puts together the terms of the other physics
// modules: absorbed radiation (radiation.h), conduction from the core (conduction.h),
// convection (convection.h) and evaporation from the skin and the eyes (evaporation.h).

#ifndef ECTOPHYS_PHYSICS_SKIN_BALANCE_H
#define ECTOPHYS_PHYSICS_SKIN_BALANCE_H

#include <limits>

#include "../body/geometry.h"
#include "../core/options.h"
#include "../io/environment.h"
#include "../io/parameters.h"
#include "convection.h"
#include "evaporation.h"
#include "radiation.h"

namespace ectophys {

// Terms of the energy balance of the exposed skin, Tracy Eq. 6, as printed (p. 297):
//   Q_abs + J [2 pi A_c A_s / (A_s - A_c)]^(1/2) k_t (T_c - T_s)
//     = epsilon sigma A_s F T_s^4 + h_c A_s (T_s - T_a) + L h_D A_s (rho_s - rho_a)
// evaluated as printed out of water, with the conduction as a conductance:
//   Q_abs + K_cs (T_c - T_s) = epsilon sigma F A_s T_s^4 + h_c A_s (T_s - T_a)
//                              + L h_D A_s (rho_s - rho_a)
// with K_cs = J [2 pi A_c A_s / (A_s - A_c)]^(1/2) k_t (conduction.h), Q_abs from
// radiation.h and the evaporation of Eq. 3 as evaluated in evaporation.h (wet fraction,
// skin resistance, eyes, skin humidity). In water
// (Conditions::temperature_water_C given), the submerged part of the body
// (submerged_fraction of the total area, A_w) also exchanges heat with the water,
// h_w A_w (T_w - T_s), and the terms with the air above (radiation, convection,
// evaporation) apply to the rest. The submerged part receives sunlight only with
// water_light = attenuated: the light at the depth z of the body, by the Beer-Lambert law,
// I(z) = I(0) exp(-K_d z), K_d the attenuation coefficient of the water (z = 0 at the
// surface, where the submerged part has the full sunlight). Evaluated on the absorbed
// direct, scattered and reflected sunlight of the body, without the reflection at the water
// surface and the refraction of the beam (which changes the silhouette the beam meets).
struct SkinBalance {
  double temperature_skin_C;     // T_s
  double radiation_absorbed_W;   // Q_abs
  double core_to_skin_W;         // K_cs (T_c - T_s), with the blood flow (K_cs + K_b) (T_c - T_s)
  double blood_to_skin_W;        // K_b (T_c - T_s), the blood's part (0 without blood flow)
  double water_to_skin_W;        // h_w A_w (T_w - T_s) (0 out of water)
  double longwave_emitted_W;     // epsilon sigma F A_s T_s^4
  double convection_W;           // h_c A_s (T_s - T_a)
  double evaporation_W;          // L (m_a + eyes)
  double evaporation_kg_s;       // m_a, skin (Eq. 3)
  double eyes_kg_s;              // eyes
  double humidity_skin_percent;  // h_s
  ConvectionCoefficients convection;
  AbsorbedRadiation radiation;
  // d(residual of Eq. 6)/dT_s near the root, W/K (NaN if not known), to start the next solve
  double residual_slope_W_K = std::numeric_limits<double>::quiet_NaN();
};

// Where to start solving Eq. 6 for T_s: a guess of T_s (NaN: none) and the slope of the
// residual of Eq. 6 near it (NaN: not known), for example those of the previous solve.
struct SkinGuess {
  double temperature_C = std::numeric_limits<double>::quiet_NaN();
  double slope_W_K = std::numeric_limits<double>::quiet_NaN();
};
inline SkinGuess guess_from(const SkinBalance& solved) { return {solved.temperature_skin_C, solved.residual_slope_W_K}; }

// The parts of Eq. 6 that do not depend on T_s, for a given environment, core
// temperature and body water potential.
struct SkinBalanceInputs {
  AbsorbedRadiation radiation;
  ConvectionInputs convection;
  double temperature_core_C;
  double temperature_air_C;
  double temperature_substrate_C;
  double core_to_skin_conductance;  // K_cs, W / K
  // blood flow from the inner node (temperature_core_C) to the skin, m_b c_b (W/K), while the
  // skin is warmer than the inner node (heating) and while it is cooler (cooling)
  double blood_heating_W_K = 0.0;
  double blood_cooling_W_K = 0.0;
  double emission_factor;           // epsilon sigma F A_s, W / K4
  double exposed_area;              // A_s, m2 (in air)
  EvaporationInputs evaporation;
  // in water
  bool in_water = false;
  double temperature_water_C = 0.0;
  double submerged_area = 0.0;      // A_w, m2
  double water_length = 0.0;        // convection length for h_w, m
  double water_speed_m_s = 0.0;
  WaterProperties water_properties = WaterProperties::polynomials;  // of liquid water, in h_w
  // the share of the absorbed sunlight (direct, scattered, reflected) that falls on the
  // submerged part (water_light = attenuated; 0 with none)
  double submerged_solar_share = 0.0;
};
SkinBalanceInputs prepare_skin_balance(const Parameters& parameters,
                                       const ModelOptions& options,
                                       const BodyGeometry& geometry,
                                       const Conditions& conditions,
                                       const AirState& air,
                                       double temperature_core_C,
                                       double body_water_potential_J_kg);
SkinBalance evaluate_skin_balance(const SkinBalanceInputs& inputs, double temperature_skin_C);
// Solves Eq. 6 for T_s, from a guess (for example that of the previous solve, which
// takes the fewest evaluations of the balance) or, without one, from the temperature of
// the inner node.
SkinBalance solve_skin_balance(const SkinBalanceInputs& inputs, const SkinGuess& guess = SkinGuess{});

}  // namespace ectophys

#endif
