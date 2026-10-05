// Evaporation from the skin and the eyes (Tracy 1976, Eq. 3), with the options for the
// skin humidity and for the skin below 0 C (all in evaporation.cpp):
//   skin_humidity = saturated        100% at the skin (Tracy)
//                 = water_potential  exp(Psi M_w / (R T)) from the body water (NicheMapR)
//   skin_vapour_below_zero = skin_temperature  vapour over ice at the skin temperature
//                          = at_zero_C         evaluated at 0 C (NicheMapR)
// Skin evaporation has the boundary layer in series with a skin resistance; the open
// eyes evaporate as free water (NicheMapR SEVAP.f). Respiratory water loss is in
// physiology/metabolism_respiration.h.

#ifndef ECTOPHYS_PHYSICS_EVAPORATION_H
#define ECTOPHYS_PHYSICS_EVAPORATION_H

#include <algorithm>

#include "../body/geometry.h"
#include "../core/options.h"
#include "../io/environment.h"
#include "../io/parameters.h"
#include "air_properties.h"
#include "constants.h"

namespace frog {

// Relative humidity (%) at the skin. "saturated": 100% (Tracy). "water_potential":
// exp(Psi M_w / (R T)) (NicheMapR); for a frog this is above 99%.
double skin_relative_humidity(const ModelOptions& options, double body_water_potential_J_kg,
                              double surface_temperature_C);
// exp(Psi M_w / (R T)), at most 100%
double skin_relative_humidity_from_potential(double body_water_potential_J_kg,
                                             double surface_temperature_C);

// The parts of the evaporation that do not depend on the surface temperature, for a
// given environment, core temperature and body water potential.
struct EvaporationInputs {
  bool saturated_skin;
  bool skin_vapour_at_zero_below_zero;  // NicheMapR: skin vapour density at 0 C if T_s < 0
  double body_water_potential_J_kg;
  double air_vapour_density;            // rho_a, kg / m3
  double eye_area;                      // open eyes, m2
  double wet_area;                      // evaporating skin, m2
  double skin_vapour_resistance_s_m;
};
EvaporationInputs prepare_evaporation(const Parameters& parameters, const ModelOptions& options,
                                      const BodyGeometry& geometry, const AirState& air,
                                      double core_temperature_C, double body_water_potential_J_kg);

struct Evaporation {
  double skin_relative_humidity;  // percent
  double cutaneous_water_loss;    // m_a = h_D A_s (rho_s - rho_a), kg / s (Eq. 3)
  double ocular_water_loss;       // eyes (NicheMapR), kg / s
  double evaporative_heat;        // L (m_a + ocular), W
};
// Evaporation at surface temperature T_s with the mass transfer coefficient h_D (m/s)
// of the convection. Defined here (inline) because it is evaluated at every step of
// the surface-temperature solver, where a call into another file costs about 2% of the
// run time.
inline Evaporation evaporation(const EvaporationInputs& in, double surface_temperature_C,
                               double mass_transfer_coefficient) {
  Evaporation e;
  // Eq. 3: m_a = A_s h_D (rho_s - rho_a), here with a wet fraction and a skin
  // resistance. Below 0 C the saturation vapour density is that over ice at the actual
  // surface temperature by default; skin_vapour_below_zero = at_zero_C evaluates it at
  // 0 C as NicheMapR does for a living animal, which greatly overestimates the winter
  // water loss of an exposed amphibian.
  e.skin_relative_humidity =
      in.saturated_skin ? 100.0
                        : skin_relative_humidity_from_potential(in.body_water_potential_J_kg,
                                                                surface_temperature_C);
  const double vapour_temperature_C =
      in.skin_vapour_at_zero_below_zero ? std::max(surface_temperature_C, 0.0) : surface_temperature_C;
  const double surface_vapour_density = vapour_density(vapour_temperature_C, e.skin_relative_humidity);
  const double vapour_density_difference = surface_vapour_density - in.air_vapour_density;
  const double mass_transfer = mass_transfer_coefficient;
  e.ocular_water_loss = in.eye_area * mass_transfer * vapour_density_difference;
  const double skin_conductance = 1.0 / (1.0 / mass_transfer + in.skin_vapour_resistance_s_m);
  e.cutaneous_water_loss = in.wet_area * skin_conductance * vapour_density_difference;
  e.evaporative_heat = latent_heat_of_vaporisation(surface_temperature_C) *
                       (e.cutaneous_water_loss + e.ocular_water_loss);
  return e;
}

}  // namespace frog

#endif
