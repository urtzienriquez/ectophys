#include "evaporation.h"

#include <algorithm>
#include <cmath>

#include "air_properties.h"
#include "constants.h"

namespace frog {

double skin_relative_humidity(const ModelOptions& o, double body_water_potential_J_kg,
                              double surface_temperature_C) {
  if (o.skin_humidity == SkinHumidity::saturated) return 100.0;
  return skin_relative_humidity_from_potential(body_water_potential_J_kg, surface_temperature_C);
}

double skin_relative_humidity_from_potential(double body_water_potential_J_kg,
                                             double surface_temperature_C) {
  const double relative_humidity =
      100.0 * std::exp(body_water_potential_J_kg * molar_mass_water /
                       (universal_gas_constant * celsius_to_kelvin(surface_temperature_C)));
  return std::min(relative_humidity, 100.0);
}

EvaporationInputs prepare_evaporation(const Parameters& p, const ModelOptions& o,
                                      const BodyGeometry& g, const AirState& air,
                                      double core_temperature_C, double body_water_potential_J_kg) {
  EvaporationInputs in;
  in.saturated_skin = o.skin_humidity == SkinHumidity::saturated;
  in.skin_vapour_at_zero_below_zero = o.skin_vapour_below_zero == SkinVapourBelowZero::at_zero_C;
  in.body_water_potential_J_kg = body_water_potential_J_kg;
  in.air_vapour_density = air.vapour_density;
  // eyes (NicheMapR SEVAP.f): free water while the core is in the open-eye window
  const bool eyes_open = core_temperature_C >= p.eyes_open_min_temperature_C &&
                         core_temperature_C <= p.eyes_open_max_temperature_C;
  in.eye_area = eyes_open ? p.eye_area_fraction * g.total_area : 0.0;
  // skin: wet fraction of A_s less the open eyes (as NicheMapR SEVAP.f), boundary layer in
  // series with the skin
  in.wet_area = p.skin_wet_fraction * std::max(g.exposed_area - in.eye_area, 0.0);
  in.skin_vapour_resistance_s_m = p.skin_vapour_resistance_s_m;
  return in;
}

}  // namespace frog
