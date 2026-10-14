// Evaporation from the skin and the eyes (Tracy 1976, Eq. 3), with the options for the
// skin humidity and for the skin below 0 C (all in evaporation.cpp):
//   skin_humidity = saturated          100% at the skin (Tracy)
//                 = water_potential    exp(Psi M_w / (R T)) from the body water (Kelvin equation)
//   skin_below_zero = skin_temperature vapour over ice at the skin temperature
//                   = at_zero_C        evaluated at 0 C
// Skin evaporation has the boundary layer in series with a skin resistance; the open
// eyes evaporate as free water. The skin humidity from the water potential, the skin at
// 0 C below zero and the eyes are those of NicheMapR's ectotherm model (Kearney and Porter
// 2020).
// Respiratory water loss is in physiology/metabolism_respiration.h.

#ifndef ECTOPHYS_PHYSICS_EVAPORATION_H
#define ECTOPHYS_PHYSICS_EVAPORATION_H

#include <algorithm>

#include "../body/geometry.h"
#include "../core/options.h"
#include "../io/environment.h"
#include "../io/parameters.h"
#include "air_properties.h"
#include "constants.h"

namespace ectophys {

// Relative humidity (%) at the skin in equilibrium with the body water potential Psi
// (J/kg), Kelvin equation: h_s = exp(Psi M_w / (R T_s)), at most 100%; for a frog this is
// above 99%.
double humidity_skin_from_potential(double body_water_potential_J_kg, double temperature_skin_C);

// The parts of the evaporation that do not depend on the skin temperature, for a given
// environment, core temperature and body water potential.
struct EvaporationInputs {
  bool saturated_skin;
  bool skin_vapour_at_zero_below_zero;  // skin vapour density at 0 C if T_s < 0
  double body_water_potential_J_kg;
  double air_vapour_density;            // rho_a, kg / m3
  double eyes_area;                     // open eyes, m2
  double wet_area;                      // evaporating skin, f_wet (A_s - eyes), m2
  double skin_resistance_s_m;           // r_skin
};
EvaporationInputs prepare_evaporation(const Parameters& parameters, const ModelOptions& options,
                                      const BodyGeometry& geometry, const AirState& air,
                                      double temperature_core_C, double body_water_potential_J_kg);

struct Evaporation {
  double humidity_skin_percent;  // h_s
  double evaporation_kg_s;       // m_a, skin (Eq. 3)
  double eyes_kg_s;              // eyes
  double evaporation_W;          // latent heat of both, L (m_a + eyes)
};
// Evaporation at skin temperature T_s with the mass transfer coefficient h_D (m/s) of the
// convection. Defined here (inline) because it is evaluated at every step of the
// skin-temperature solver, where a call into another file costs about 2% of the run
// time.
inline Evaporation evaporation(const EvaporationInputs& in, double temperature_skin_C,
                               double mass_transfer_coefficient) {
  Evaporation e;
  // skin humidity: 100% (Tracy), or h_s = exp(Psi M_w / (R T_s)) (Kelvin equation)
  e.humidity_skin_percent =
      in.saturated_skin ? 100.0
                        : humidity_skin_from_potential(in.body_water_potential_J_kg, temperature_skin_C);
  // vapour density at the skin, rho_s = h_s rho_sat(T_s). Below 0 C rho_sat is that over
  // ice at the actual skin temperature by default; skin_below_zero = at_zero_C evaluates
  // it at 0 C (NicheMapR's rule for a living animal), which greatly overestimates the
  // winter water loss of an exposed amphibian.
  const double vapour_temperature_C =
      in.skin_vapour_at_zero_below_zero ? std::max(temperature_skin_C, 0.0) : temperature_skin_C;
  const double skin_vapour_density = vapour_density(vapour_temperature_C, e.humidity_skin_percent);
  const double vapour_density_difference = skin_vapour_density - in.air_vapour_density;  // rho_s - rho_a
  const double mass_transfer = mass_transfer_coefficient;                                // h_D
  // eyes, free water: m_eyes = A_eyes h_D (rho_s - rho_a)
  e.eyes_kg_s = in.eyes_area * mass_transfer * vapour_density_difference;
  // Tracy Eq. 3, as printed (p. 295):
  //   m_a = A_s h_D (rho_s - rho_a),  rho_s at 100% humidity
  // evaluated with a wet fraction and a skin resistance in series with the boundary
  // layer, and the open eyes apart (above):
  //   m_a = f_wet (A_s - A_eyes) (rho_s - rho_a) / (1 / h_D + r_skin),  rho_s = h_s rho_sat(T_s)
  // which is the printed form with f_wet = 1 (default), r_skin = 0 (default), no open eyes
  // (eyes_area_fraction = 0, default) and h_s = 100% (skin_humidity = saturated; the
  // default, water_potential, gives h_s > 99% for a frog)
  const double skin_conductance = 1.0 / (1.0 / mass_transfer + in.skin_resistance_s_m);
  e.evaporation_kg_s = in.wet_area * skin_conductance * vapour_density_difference;
  // latent heat: q_evap = L(T_s) (m_a + m_eyes)
  e.evaporation_W = latent_heat_of_vaporisation(temperature_skin_C) * (e.evaporation_kg_s + e.eyes_kg_s);
  return e;
}

}  // namespace ectophys

#endif
