#include "metabolism_respiration.h"

#include <algorithm>
#include <cmath>

#include "../physics/air_properties.h"
#include "../physics/constants.h"

namespace frog {

double metabolic_heat(const Parameters& p, double core_temperature_C, double body_mass_g) {
  if (!p.include_metabolism) return 0.0;
  if (core_temperature_C < 0.0) return 0.0001;  // NicheMapR: too cold, minimal metabolism
  const double temperature = std::min(std::max(core_temperature_C, 1.0), 50.0);
  return (20.1 / 3600.0) * std::pow(10.0, p.metabolic_temperature_coefficient * temperature) *
         p.metabolic_coefficient * std::pow(body_mass_g, p.metabolic_mass_exponent);
}

Respiration respiration(const Parameters& p, double metabolic_heat_W, double core_temperature_C,
                        const Conditions& c, const AirState& air) {
  Respiration result{0.0, 0.0};
  if (!p.include_respiration || metabolic_heat_W <= 0.0) return result;

  const double gas_constant_litres = 8314.46;  // Pa L / (mol K)
  const double oxygen_fraction = 0.2095, nitrogen_fraction = 0.7902, carbon_dioxide_fraction = 0.0003;
  const double pressure = c.pressure_Pa;
  double lung_temperature = std::min(std::max(core_temperature_C, 0.01), 50.0);
  const double lung_kelvin = celsius_to_kelvin(lung_temperature);

  const double oxygen_stp = metabolic_heat_W / 20.1 / 1000.0;  // L/s, 20.1 J per ml O2
  const double oxygen_volume = (oxygen_stp * standard_pressure * oxygen_fraction / kelvin_offset) *
                               (lung_kelvin / (pressure * oxygen_fraction));
  const double oxygen_consumed = pressure * oxygen_volume / (gas_constant_litres * lung_kelvin);
  const double oxygen_in = oxygen_consumed / (p.oxygen_extraction_efficiency_percent / 100.0);
  const double nitrogen_in = oxygen_in * nitrogen_fraction / oxygen_fraction;
  const double carbon_dioxide_in = pressure * carbon_dioxide_fraction * oxygen_volume / oxygen_fraction /
                                   (gas_constant_litres * lung_kelvin);
  const double air_in = oxygen_in + nitrogen_in + carbon_dioxide_in;  // mol / s

  const double ambient_vapour_pressure = air.vapour_pressure;
  const double water_in = air_in * ambient_vapour_pressure / (pressure - ambient_vapour_pressure);
  const double air_out = (oxygen_in - oxygen_consumed) + nitrogen_in +
                         (p.respiratory_quotient * oxygen_consumed + carbon_dioxide_in);
  const double lung_vapour_pressure = saturation_vapour_pressure(lung_temperature);
  const double water_out = air_out * lung_vapour_pressure / (pressure - lung_vapour_pressure);

  result.water_loss = (water_out - water_in) * 18.0 * kilograms_per_gram;
  const double air_specific_heat = air.moist_specific_heat;
  const double inhaled_air_warming =
      air_specific_heat * air_in * 0.0289647 * (c.air_temperature_C - lung_temperature);
  result.heat_loss = latent_heat_of_vaporisation(lung_temperature) * result.water_loss - inhaled_air_warming;
  return result;
}

}  // namespace frog
