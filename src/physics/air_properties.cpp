#include "air_properties.h"

#include <cmath>

#include "constants.h"

namespace frog {

DryAirProperties dry_air_properties(double air_temperature, double pressure,
                                    double oxygen_percent,
                                    double nitrogen_percent,
                                    double carbon_dioxide_percent) {
  DryAirProperties air;
  const double temperature_kelvin = celsius_to_kelvin(air_temperature);
  const double molar_mass_air = (0.031998 * oxygen_percent + 0.02802 * nitrogen_percent +
                                 0.04401 * carbon_dioxide_percent) / 100.0;  // kg / mol
  air.density = pressure * (molar_mass_air / universal_gas_constant) / temperature_kelvin;
  // Sutherland's law
  const double reference_viscosity = 1.8325e-5;
  const double reference_temperature = 296.16;
  const double sutherland_constant = 120.0;
  air.dynamic_viscosity = reference_viscosity *
                          ((reference_temperature + sutherland_constant) /
                           (temperature_kelvin + sutherland_constant)) *
                          std::pow(temperature_kelvin / reference_temperature, 1.5);
  air.kinematic_viscosity = air.dynamic_viscosity / air.density;
  air.water_vapour_diffusivity =
      2.26e-5 * std::pow(temperature_kelvin / kelvin_offset, 1.81) * (1.0e5 / pressure);
  air.thermal_conductivity = 0.02425 + 7.038e-5 * air_temperature;
  air.latent_heat_of_vaporisation = latent_heat_of_vaporisation(air_temperature);
  air.thermal_expansion_coefficient = 1.0 / temperature_kelvin;
  return air;
}

namespace {

// 10^x, as exp(x ln 10): a third of the cost of std::pow(10, x)
double power_of_ten(double x) { return std::exp(2.302585092994045684 * x); }

}  // namespace

double saturation_vapour_pressure(double temperature) {
  // Goff-Gratch formulation as coded in NicheMapR VAPPRS (note 273.16 offset)
  const double t = temperature + 273.16;
  double log10_pressure_hpa;
  if (t <= 273.16) {
    log10_pressure_hpa = -9.09718 * (273.16 / t - 1.0) - 3.56654 * std::log10(273.16 / t) +
                         0.876793 * (1.0 - t / 273.16) + std::log10(6.1071);
  } else {
    log10_pressure_hpa = -7.90298 * (373.16 / t - 1.0) + 5.02808 * std::log10(373.16 / t) -
                         1.3816e-07 * (power_of_ten(11.344 * (1.0 - t / 373.16)) - 1.0) +
                         8.1328e-03 * (power_of_ten(-3.49149 * (373.16 / t - 1.0)) - 1.0) +
                         std::log10(1013.246);
  }
  return power_of_ten(log10_pressure_hpa) * 100.0;
}

AirState air_state(double air_temperature, double relative_humidity_percent, double pressure) {
  AirState air;
  air.dry = dry_air_properties(air_temperature, pressure);
  air.saturation_vapour_pressure = saturation_vapour_pressure(air_temperature);
  air.vapour_pressure = air.saturation_vapour_pressure * relative_humidity_percent / 100.0;
  air.vapour_density = vapour_density_from_pressure(air.vapour_pressure, air_temperature);
  air.moist_specific_heat = moist_air_specific_heat(air.vapour_pressure, pressure);
  return air;
}

double vapour_density(double temperature, double relative_humidity_percent) {
  const double vapour_pressure =
      saturation_vapour_pressure(temperature) * relative_humidity_percent / 100.0;
  return vapour_density_from_pressure(vapour_pressure, temperature);
}

double vapour_density_from_pressure(double vapour_pressure, double temperature) {
  return vapour_pressure * molar_mass_water /
         (0.998 * universal_gas_constant * celsius_to_kelvin(temperature));
}

double moist_air_specific_heat(double vapour_pressure, double pressure) {
  const double mixing_ratio =
      (0.6243881628537143 * 1.0053 * vapour_pressure) / (pressure - 1.0053 * vapour_pressure);
  return (1004.84 + mixing_ratio * 1864.40) / (1.0 + mixing_ratio);
}

double latent_heat_of_vaporisation(double temperature) {
  return 2.5012e6 - 2.3787e3 * temperature;
}

double pressure_at_elevation(double elevation) {
  return standard_pressure * std::pow(1.0 - 0.0065 * elevation / 288.0, 5.255785959124322);
}

}  // namespace frog
