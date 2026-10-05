#include "soil_water_uptake.h"

#include <algorithm>
#include <cmath>
#include <limits>

#include "constants.h"

namespace frog {

double hydraulic_conductance(const Parameters& p, double core_temperature_C) {
  const double cold = p.hydraulic_conductance_cold_temperature_C;
  const double warm = p.hydraulic_conductance_warm_temperature_C;
  if (core_temperature_C <= cold) return p.hydraulic_conductance_cold;
  if (core_temperature_C >= warm) return p.hydraulic_conductance_warm;
  const double weight = (core_temperature_C - cold) / (warm - cold);
  return p.hydraulic_conductance_cold +
         weight * (p.hydraulic_conductance_warm - p.hydraulic_conductance_cold);
}

double scaled_erfc(double x) {
  if (x < 5.0) return std::exp(x * x) * std::erfc(x);
  const double inverse = 1.0 / (2.0 * x * x);  // asymptotic series
  double term = 1.0, sum = 1.0;
  for (int n = 1; n <= 6; ++n) {
    term *= -(2.0 * n - 1.0) * inverse;
    sum += term;
  }
  return sum / (x * std::sqrt(pi));
}

SoilHydraulics campbell_soil_hydraulics(const Parameters& p, double soil_water_potential_J_kg) {
  SoilHydraulics soil;
  const double saturated_water_content = 1.0 - p.soil_bulk_density_Mg_m3 / p.soil_mineral_density_Mg_m3;
  const double air_entry = -std::fabs(p.soil_air_entry_potential_J_kg);
  const double b = p.soil_campbell_b;
  // wetter than the air-entry potential the soil is saturated
  const double potential = std::min(soil_water_potential_J_kg, air_entry);
  const double ratio = air_entry / potential;  // <= 1
  soil.water_content = saturated_water_content * std::pow(ratio, 1.0 / b);
  soil.conductivity = p.soil_saturated_conductivity_kg_s_m3 * std::pow(ratio, 2.0 + 3.0 / b);
  // D = k d(psi)/d(theta) / rho_w, with d(psi)/d(theta) = b |psi| / theta
  soil.diffusivity = soil.conductivity * b * std::fabs(potential) / (1000.0 * soil.water_content);
  return soil;
}

SoilUptake soil_water_uptake(const Parameters& p, const ModelOptions& o, const BodyGeometry& geometry,
                             const Conditions& conditions, double time_since_contact_s,
                             double body_water_potential_J_kg, double core_temperature_C) {
  SoilUptake result{0.0, 0.0, 0.0, 0.0, 0.0};
  if (std::isnan(conditions.soil_water_potential_J_kg)) return result;

  double k_soil = conditions.soil_conductivity_kg_s_m3;
  double diffusivity = conditions.soil_diffusivity_m2_s;
  if (std::isnan(k_soil) || std::isnan(diffusivity)) {
    if (o.soil_hydraulics == SoilHydraulicsModel::campbell) {
      const SoilHydraulics soil = campbell_soil_hydraulics(p, conditions.soil_water_potential_J_kg);
      if (std::isnan(k_soil)) k_soil = soil.conductivity;
      if (std::isnan(diffusivity)) diffusivity = soil.diffusivity;
    } else {  // SoilHydraulicsModel::skin_limited
      if (std::isnan(k_soil)) k_soil = std::numeric_limits<double>::infinity();
      if (std::isnan(diffusivity)) diffusivity = 0.0;
    }
  }
  result.soil_conductivity = k_soil;
  result.soil_diffusivity = diffusivity;

  if (o.soil_contact_radius == SoilContactRadius::disk) {
    result.contact_radius = std::sqrt(geometry.contact_area / pi);
  } else {  // SoilContactRadius::printed
    result.contact_radius = std::sqrt(geometry.contact_area / (2.0 * pi));
  }
  const double r0 = result.contact_radius;
  const double k_frog = hydraulic_conductance(p, core_temperature_C);
  const double potential_difference = conditions.soil_water_potential_J_kg - body_water_potential_J_kg;
  const double skin_resistance = 1.0 / (2.0 * pi * r0 * r0 * k_frog);

  if (k_soil <= 0.0) return result;  // soil cannot conduct
  if (std::isinf(k_soil)) {                                // soil never limits
    result.equilibrium = potential_difference / skin_resistance;
    result.uptake = result.equilibrium;
    return result;
  }
  result.equilibrium =
      potential_difference / (skin_resistance + 1.0 / (2.0 * pi * r0 * k_soil));
  const double ratio = k_frog * r0 / k_soil;
  double factor = 1.0;
  if (diffusivity > 0.0 && std::isfinite(time_since_contact_s) && time_since_contact_s >= 0.0) {
    const double s = (1.0 + ratio) * std::sqrt(diffusivity * time_since_contact_s) / r0;
    factor = 1.0 + ratio * scaled_erfc(s);
  }
  result.uptake = result.equilibrium * factor;
  return result;
}

}  // namespace frog
