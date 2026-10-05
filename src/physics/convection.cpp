#include "convection.h"

#include <algorithm>
#include <cmath>

#include "air_properties.h"
#include "constants.h"

namespace frog {

namespace {

const double dry_air_specific_heat = 1005.7;  // J / (kg K), as in NicheMapR

// NicheMapR CONV.f free-convection Nusselt number by shape
double free_convection_nusselt(bool sphere, double grashof, double prandtl,
                               double cube_root_prandtl) {
  if (sphere) {
    // sphere, Bird, Stewart and Lightfoot (1960) p. 413
    return 2.0 + 0.60 * std::sqrt(std::sqrt(grashof)) * cube_root_prandtl;
  }
  // horizontal cylinder, McAdams (1954) via Kreith (1965) p. 334
  const double rayleigh = grashof * prandtl;
  if (rayleigh < 1.0e-5) return 0.4;
  if (rayleigh < 0.1) return 0.976 * std::pow(rayleigh, 0.0784);
  if (rayleigh <= 100.0) return 1.1173 * std::pow(rayleigh, 0.1344);
  if (rayleigh < 1.0e4) return 0.7455 * std::pow(rayleigh, 0.2167);
  return 0.5168 * std::pow(rayleigh, 0.2501);
}

// NicheMapR CONV.f forced-convection Nusselt number by shape
double forced_convection_nusselt(Shape shape, double reynolds) {
  if (shape == Shape::cylinder) {  // McAdams (1954) p. 260
    if (reynolds < 4.0) return 0.891 * std::pow(reynolds, 0.33);
    if (reynolds < 40.0) return 0.821 * std::pow(reynolds, 0.385);
    if (reynolds < 4000.0) return 0.615 * std::pow(reynolds, 0.466);
    if (reynolds < 40000.0) return 0.174 * std::pow(reynolds, 0.618);
    return 0.0239 * std::pow(reynolds, 0.805);
  }
  return 0.35 * std::pow(reynolds, 0.6);  // McAdams (1954) p. 532, all other animal shapes
}

}  // namespace

ConvectionInputs prepare_convection(const Parameters& p, const ModelOptions& o,
                                    const BodyGeometry& g, const Conditions& c,
                                    const AirState& air_now) {
  ConvectionInputs in;
  in.air_temperature_C = c.air_temperature_C;
  const DryAirProperties& air = air_now.dry;
  in.length = g.characteristic_length;
  const double speed = std::max(c.wind_speed_m_s, 1.0e-4);
  in.reynolds = speed * in.length / air.kinematic_viscosity;
  in.prandtl = dry_air_specific_heat * air.dynamic_viscosity / air.thermal_conductivity;
  in.cube_root_prandtl = std::cbrt(in.prandtl);
  const double schmidt = air.kinematic_viscosity / air.water_vapour_diffusivity;
  in.colburn = std::cbrt(schmidt / in.prandtl);
  in.grashof_per_kelvin = gravitational_acceleration * air.thermal_expansion_coefficient *
                          std::pow(in.length, 3) /
                          (air.kinematic_viscosity * air.kinematic_viscosity);
  in.thermal_conductivity = air.thermal_conductivity;
  in.water_vapour_diffusivity = air.water_vapour_diffusivity;

  if (o.convection == Convection::tracy_frog) {
    // Tracy Eqs. 14, 15 (Fig. 10)
    in.mixed = false;
    if (in.reynolds < p.reynolds_transition) {
      in.forced_sherwood = p.sherwood_a_low * std::pow(in.reynolds, p.sherwood_b_low);
      in.forced_nusselt = p.nusselt_c_low * std::pow(in.reynolds, p.nusselt_d_low);
    } else {
      in.forced_sherwood = p.sherwood_a_high * std::pow(in.reynolds, p.sherwood_b_high);
      in.forced_nusselt = p.nusselt_c_high * std::pow(in.reynolds, p.nusselt_d_high);
    }
    in.forced_nusselt *= p.convection_enhancement;
    in.forced_sherwood *= p.convection_enhancement;
    // NicheMapR: free convection from a sphere as a lower bound (still air)
    in.free_convection_floor = p.free_convection_floor;
    in.free_convection_sphere = true;
  } else {  // Convection::nichemapr
    // NicheMapR CONV.f: mixed convection, Bird, Stewart and Lightfoot (2002) p. 445
    in.mixed = true;
    in.forced_nusselt = p.convection_enhancement * forced_convection_nusselt(o.shape, in.reynolds);
    in.forced_sherwood = 0.0;  // from the mixed Nusselt number
    in.free_convection_floor = false;
    in.free_convection_sphere = o.shape == Shape::tracy_frog || o.shape == Shape::ellipsoid;
  }
  return in;
}

ConvectionCoefficients convection_coefficients(const ConvectionInputs& in,
                                               double surface_temperature_C) {
  double temperature_difference = surface_temperature_C - in.air_temperature_C;
  if (temperature_difference == 0.0) temperature_difference = 0.01;
  const double grashof = std::fabs(in.grashof_per_kelvin * temperature_difference);

  double nusselt = in.forced_nusselt, sherwood = in.forced_sherwood;
  if (in.mixed) {
    const double nusselt_free = free_convection_nusselt(in.free_convection_sphere, grashof, in.prandtl, in.cube_root_prandtl);
    nusselt = std::cbrt(nusselt_free * nusselt_free * nusselt_free +
                        in.forced_nusselt * in.forced_nusselt * in.forced_nusselt);
    sherwood = nusselt * in.colburn;
  } else if (in.free_convection_floor) {
    const double nusselt_free = free_convection_nusselt(true, grashof, in.prandtl, in.cube_root_prandtl);
    nusselt = std::max(nusselt, nusselt_free);
    sherwood = std::max(sherwood, nusselt_free * in.colburn);
  }

  ConvectionCoefficients result;
  result.reynolds_number = in.reynolds;
  result.nusselt_number = nusselt;
  result.sherwood_number = sherwood;
  result.heat_transfer_coefficient = nusselt * in.thermal_conductivity / in.length;
  result.mass_transfer_coefficient = sherwood * in.water_vapour_diffusivity / in.length;
  return result;
}

}  // namespace frog
