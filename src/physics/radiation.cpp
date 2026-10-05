#include "radiation.h"

#include <algorithm>
#include <cmath>

#include "air_properties.h"
#include "constants.h"

namespace frog {

double brunt_sky_radiation(double air_temperature_C, double vapour_pressure_Pa) {
  const double vapour_pressure_mb = vapour_pressure_Pa / 100.0;
  const double sky_emissivity = 0.52 + 0.065 * std::sqrt(vapour_pressure_mb);
  return sky_emissivity * stefan_boltzmann_constant *
         std::pow(celsius_to_kelvin(air_temperature_C), 4);
}

AbsorbedRadiation absorbed_radiation(const Parameters& p, const ModelOptions& o,
                                     const BodyGeometry& g, const Conditions& c,
                                     const AirState& air) {
  AbsorbedRadiation q{0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
  if (!std::isnan(c.absorbed_radiation_W_m2)) {
    q.total = c.absorbed_radiation_W_m2 * p.view_factor * g.exposed_area;
    return q;
  }
  const double cover = std::min(std::max(c.cover_fraction, 0.0), 1.0);
  const double sun_reaching = (1.0 - cover) + cover * c.canopy_transmissivity;
  const double direct = std::max(c.direct_solar_W_m2, 0.0);
  const double scattered = std::max(c.scattered_solar_W_m2, 0.0);
  const double zenith = c.zenith_angle_deg;
  const double sun_up = zenith < 90.0 ? 1.0 : 0.0;
  const double cos_zenith = std::cos(std::min(zenith, 90.0) * pi / 180.0);

  q.direct_solar =
      p.solar_absorptivity * silhouette_area(p, o, g, zenith) * direct * sun_up * sun_reaching;
  q.scattered_solar = p.solar_absorptivity * p.view_factor * g.upper_half_area * scattered *
                      sun_reaching;
  q.reflected_solar = p.solar_absorptivity * p.view_factor * g.lower_half_area *
                      c.ground_reflectivity * (direct * cos_zenith * sun_up + scattered) *
                      sun_reaching;

  const double sky = std::isnan(c.sky_longwave_W_m2)
                         ? brunt_sky_radiation(c.air_temperature_C, air.vapour_pressure)
                         : c.sky_longwave_W_m2;
  const double cover_radiation =
      stefan_boltzmann_constant * std::pow(celsius_to_kelvin(c.air_temperature_C), 4);
  const double ground = std::isnan(c.ground_longwave_W_m2)
                            ? stefan_boltzmann_constant *
                                  std::pow(celsius_to_kelvin(c.substrate_temperature_C), 4)
                            : c.ground_longwave_W_m2;
  q.thermal_from_sky = p.longwave_absorptivity * p.view_factor * g.upper_half_area *
                       ((1.0 - cover) * sky + cover * cover_radiation);
  q.thermal_from_ground = p.longwave_absorptivity * p.view_factor * g.lower_half_area * ground;

  q.total = q.direct_solar + q.scattered_solar + q.reflected_solar + q.thermal_from_sky +
            q.thermal_from_ground;
  return q;
}

}  // namespace frog
