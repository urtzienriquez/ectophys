#include "air_properties.h"

#include <cmath>

#include "constants.h"

namespace ectophys {

DryAirProperties dry_air_properties(double air_temperature, double pressure,
                                    double oxygen_percent,
                                    double nitrogen_percent,
                                    double carbon_dioxide_percent) {
  DryAirProperties air;
  const double temperature_kelvin = celsius_to_kelvin(air_temperature);
  // density: printed (Tracy et al. 2016, Fig. 2) rho = P / (287.04 T); evaluated as their
  // DRYAIR, by the ideal gas law with the molar mass of the air from its gas fractions (%):
  //   M_air = (0.031998 x_O2 + 0.02802 x_N2 + 0.04401 x_CO2) / 100   (kg/mol)
  const double molar_mass_air = (0.031998 * oxygen_percent + 0.02802 * nitrogen_percent +
                                 0.04401 * carbon_dioxide_percent) / 100.0;  // kg / mol
  // ideal gas law: rho = P M_air / (R T)
  air.density = pressure * (molar_mass_air / universal_gas_constant) / temperature_kelvin;
  // dynamic viscosity, Sutherland's law, as printed (Tracy et al. 2016, Fig. 5):
  //   mu = mu_0 (T_0 + C) / (T + C) (T / T_0)^(3/2),  mu_0 = 1.8325e-5 kg/(m s),
  //   T_0 = 296.16 K, C = 120 K
  const double reference_viscosity = 1.8325e-5;
  const double reference_temperature = 296.16;
  const double sutherland_constant = 120.0;
  air.dynamic_viscosity = reference_viscosity *
                          ((reference_temperature + sutherland_constant) /
                           (temperature_kelvin + sutherland_constant)) *
                          std::pow(temperature_kelvin / reference_temperature, 1.5);
  // nu = mu / rho
  air.kinematic_viscosity = air.dynamic_viscosity / air.density;
  // diffusivity of water vapour in air (Tracy et al. 2016, Fig. 4, D = D_0 (T / T_0)^n at
  // D_0 = 2.26e-5 m2/s and n = 1.81, scaled with the pressure; the figure's reference
  // "rho_0 = 2.26 x 10^5" is evaluated as their DRYAIR, P_0 = 1e5 Pa):
  //   D_a = 2.26e-5 (T / 273.15)^1.81 (1e5 / P)  (m2/s)
  air.water_vapour_diffusivity =
      2.26e-5 * std::pow(temperature_kelvin / kelvin_offset, 1.81) * (1.0e5 / pressure);
  // thermal conductivity of air (Tracy et al. 2016, Fig. 14, a regression; printed
  // "(2.425 x 10^2) + 7.038 x 10^-5 t", whose first term is 2.425 x 10^-2):
  //   k_a = 0.02425 + 7.038e-5 T_a  (W/(m K), T_a in C)
  air.thermal_conductivity = 0.02425 + 7.038e-5 * air_temperature;
  air.latent_heat_of_vaporisation = latent_heat_of_vaporisation(air_temperature);
  // thermal expansion coefficient of an ideal gas: beta = 1 / T (Tracy et al. 2016, Fig. 13)
  air.thermal_expansion_coefficient = 1.0 / temperature_kelvin;
  return air;
}

namespace {

// 10^x, as exp(x ln 10): a third of the cost of std::pow(10, x)
double power_of_ten(double x) { return std::exp(2.302585092994045684 * x); }

}  // namespace

double saturation_vapour_pressure(double temperature) {
  // the Goff-Gratch equation, evaluated as the VAPPRS of Tracy et al. (2016), e_sat in hPa,
  // T in K (note the 273.16 offset)
  const double t = temperature + 273.16;
  double log10_pressure_hpa;
  if (t <= 273.16) {
    // over ice, T_0 = 273.16 K:
    //   log10 e_sat = -9.09718 (T_0/T - 1) - 3.56654 log10(T_0/T) + 0.876793 (1 - T/T_0)
    //                 + log10(6.1071)
    log10_pressure_hpa = -9.09718 * (273.16 / t - 1.0) - 3.56654 * std::log10(273.16 / t) +
                         0.876793 * (1.0 - t / 273.16) + std::log10(6.1071);
  } else {
    // over water, T_st = 373.16 K (steam point):
    //   log10 e_sat = -7.90298 (T_st/T - 1) + 5.02808 log10(T_st/T)
    //                 - 1.3816e-7 (10^(11.344 (1 - T/T_st)) - 1)
    //                 + 8.1328e-3 (10^(-3.49149 (T_st/T - 1)) - 1) + log10(1013.246)
    log10_pressure_hpa = -7.90298 * (373.16 / t - 1.0) + 5.02808 * std::log10(373.16 / t) -
                         1.3816e-07 * (power_of_ten(11.344 * (1.0 - t / 373.16)) - 1.0) +
                         8.1328e-03 * (power_of_ten(-3.49149 * (373.16 / t - 1.0)) - 1.0) +
                         std::log10(1013.246);
  }
  return power_of_ten(log10_pressure_hpa) * 100.0;  // hPa -> Pa
}

AirState air_state(double air_temperature, double humidity_percent, double pressure) {
  AirState air;
  air.dry = dry_air_properties(air_temperature, pressure);
  air.saturation_vapour_pressure = saturation_vapour_pressure(air_temperature);
  // e_a = e_sat(T_a) RH / 100
  air.vapour_pressure = air.saturation_vapour_pressure * humidity_percent / 100.0;
  air.vapour_density = vapour_density_from_pressure(air.vapour_pressure, air_temperature);
  air.moist_specific_heat = moist_air_specific_heat(air.vapour_pressure, pressure);
  return air;
}

double vapour_density(double temperature, double humidity_percent) {
  // e = e_sat(T) RH / 100
  const double vapour_pressure =
      saturation_vapour_pressure(temperature) * humidity_percent / 100.0;
  return vapour_density_from_pressure(vapour_pressure, temperature);
}

double vapour_density_from_pressure(double vapour_pressure, double temperature) {
  // vapour density: printed (Tracy et al. 2016, Fig. 15) rho_v = e / (461.5 T), i.e. e M_w /
  // (R T); evaluated as their WETAIR, with the compressibility of moist air 0.998:
  //   rho_v = e M_w / (0.998 R T)
  return vapour_pressure * molar_mass_water /
         (0.998 * universal_gas_constant * celsius_to_kelvin(temperature));
}

double moist_air_specific_heat(double vapour_pressure, double pressure) {
  // specific heat of moist air, as printed (Tracy et al. 2016, Fig. 10):
  //   c_p = (1004.84 + 1864.40 r) / (1 + r)   (J/(kg K)),
  // with the mixing ratio printed (Fig. 9) r = 0.62570 e / (p - 1.0060 e) and evaluated as
  // their WETAIR, r = 0.62439 f e / (P - f e), with the ratio of the molar masses of water
  // and air 0.62439 and the enhancement factor f = 1.0053
  const double mixing_ratio =
      (0.6243881628537143 * 1.0053 * vapour_pressure) / (pressure - 1.0053 * vapour_pressure);
  return (1004.84 + mixing_ratio * 1864.40) / (1.0 + mixing_ratio);
}

double latent_heat_of_vaporisation(double temperature) {
  // latent heat of vaporisation, as printed (Tracy et al. 2016, Fig. 8, a regression):
  //   L = 2.5012e6 - 2378.7 T  (J/kg, T in C)
  return 2.5012e6 - 2.3787e3 * temperature;
}

double pressure_at_elevation(double elevation) {
  // standard atmosphere: printed (Tracy et al. 2016, Fig. 11) P = 101325 (1 - 2.2569e-5 z)^5.2553;
  // evaluated as their DRYAIR, P = 101325 (1 - 0.0065 z / 288)^5.2558  (Pa, z in m)
  return standard_pressure * std::pow(1.0 - 0.0065 * elevation / 288.0, 5.255785959124322);
}

}  // namespace ectophys
