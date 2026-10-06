#include "metabolism_respiration.h"

#include <algorithm>
#include <cmath>

#include "../physics/air_properties.h"
#include "../physics/constants.h"

namespace ectophys {

double metabolic_heat(const Parameters& p, double temperature_core_C, double body_mass_g) {
  if (!p.metabolism) return 0.0;
  if (temperature_core_C < 0.0) return 0.0001;  // too cold: minimal metabolism
  const double temperature = std::min(std::max(temperature_core_C, 1.0), 50.0);
  // Andrews and Pough (1985), as in NicheMapR: oxygen consumption
  //   VO2 = a m_g^b 10^(c T)  (ml/h; a = 0.013, b = 0.8, c = 0.038 by default)
  // and M = 20.1 J/ml VO2 / 3600 s/h  (W)
  return (20.1 / 3600.0) * std::pow(10.0, p.metabolic_temperature_coefficient * temperature) *
         p.metabolic_coefficient * std::pow(body_mass_g, p.metabolic_mass_exponent);
}

Respiration respiration(const Parameters& p, double metabolism_W, double temperature_core_C,
                        const Conditions& c, const AirState& air) {
  // The respiratory exchange of NicheMapR's ectotherm model: the ventilation that
  // supplies the oxygen demand, with water vapour in and out.
  Respiration result{0.0, 0.0};
  if (!p.respiration || metabolism_W <= 0.0) return result;

  const double gas_constant_litres = 8314.46;  // R, Pa L / (mol K)
  const double oxygen_fraction = 0.2095, nitrogen_fraction = 0.7902, carbon_dioxide_fraction = 0.0003;
  const double pressure = c.pressure_Pa;  // P
  double lung_temperature = std::min(std::max(temperature_core_C, 0.01), 50.0);
  const double lung_kelvin = celsius_to_kelvin(lung_temperature);

  // oxygen consumed at STP: V_O2 = M / 20.1 J/ml  (L/s)
  const double oxygen_stp = metabolism_W / 20.1 / 1000.0;
  // at lung temperature and pressure: V = V_O2 (P_std / P) (T_lung / 273.15)
  const double oxygen_volume = (oxygen_stp * standard_pressure * oxygen_fraction / kelvin_offset) *
                               (lung_kelvin / (pressure * oxygen_fraction));
  // ideal gas: n_O2 = P V / (R T_lung)  (mol/s)
  const double oxygen_consumed = pressure * oxygen_volume / (gas_constant_litres * lung_kelvin);
  // inhaled O2, N2 and CO2: n_O2,in = n_O2 / extraction; n_N2,in = n_O2,in x_N2 / x_O2;
  // n_CO2,in = P x_CO2 V / x_O2 / (R T_lung)
  const double oxygen_in = oxygen_consumed / (p.oxygen_extraction_percent / 100.0);
  const double nitrogen_in = oxygen_in * nitrogen_fraction / oxygen_fraction;
  const double carbon_dioxide_in = pressure * carbon_dioxide_fraction * oxygen_volume / oxygen_fraction /
                                   (gas_constant_litres * lung_kelvin);
  const double air_in = oxygen_in + nitrogen_in + carbon_dioxide_in;  // n_air, mol / s

  // water inhaled with the air at its vapour pressure e_a: n_w,in = n_air e_a / (P - e_a)
  const double ambient_vapour_pressure = air.vapour_pressure;
  const double water_in = air_in * ambient_vapour_pressure / (pressure - ambient_vapour_pressure);
  // exhaled dry gas, the O2 consumed replaced by CO2 (respiratory quotient RQ):
  //   n_out = (n_O2,in - n_O2) + n_N2,in + (RQ n_O2 + n_CO2,in)
  const double air_out = (oxygen_in - oxygen_consumed) + nitrogen_in +
                         (p.respiratory_quotient * oxygen_consumed + carbon_dioxide_in);
  // exhaled air saturated at the lung temperature: n_w,out = n_out e_sat / (P - e_sat)
  const double lung_vapour_pressure = saturation_vapour_pressure(lung_temperature);
  const double water_out = air_out * lung_vapour_pressure / (pressure - lung_vapour_pressure);

  // m_o = (n_w,out - n_w,in) 18 g/mol
  result.water_kg_s = (water_out - water_in) * 18.0 * kilograms_per_gram;
  // q_resp = L(T_lung) m_o - c_p,air n_air M_air (T_a - T_lung): the latent heat lost
  // less the sensible heat taken to warm the inhaled air (M_air = 0.0289647 kg/mol)
  const double air_specific_heat = air.moist_specific_heat;
  const double inhaled_air_warming =
      air_specific_heat * air_in * 0.0289647 * (c.temperature_air_C - lung_temperature);
  result.heat_W = latent_heat_of_vaporisation(lung_temperature) * result.water_kg_s - inhaled_air_warming;
  return result;
}

}  // namespace ectophys
