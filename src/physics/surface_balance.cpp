#include "surface_balance.h"

#include <algorithm>
#include <cmath>
#include <limits>

#include "../numerics/root_finding.h"
#include "constants.h"

namespace frog {

SurfaceBalanceInputs prepare_surface_balance(const Parameters& p, const ModelOptions& o,
                                             const BodyGeometry& g, const Conditions& c,
                                             const AirState& air, double core_temperature_C,
                                             double body_water_potential_J_kg) {
  SurfaceBalanceInputs in;
  in.radiation = absorbed_radiation(p, o, g, c, air);
  in.convection = prepare_convection(p, o, g, c, air);
  in.core_temperature_C = core_temperature_C;
  in.air_temperature_C = c.air_temperature_C;
  in.substrate_temperature_C = c.substrate_temperature_C;
  in.core_to_surface_conductance = g.core_to_surface_conductance;
  in.emission_factor = p.longwave_emissivity * stefan_boltzmann_constant * g.exposed_area * p.view_factor;
  in.exposed_area = g.exposed_area;
  in.evaporation = prepare_evaporation(p, o, g, air, core_temperature_C, body_water_potential_J_kg);
  return in;
}

SurfaceBalance evaluate_surface_balance(const SurfaceBalanceInputs& in, double surface_temperature_C) {
  SurfaceBalance s;
  s.surface_temperature_C = surface_temperature_C;
  s.radiation = in.radiation;
  s.absorbed = in.radiation.total;
  s.conducted_from_core = in.core_to_surface_conductance * (in.core_temperature_C - surface_temperature_C);
  const double surface_kelvin = celsius_to_kelvin(surface_temperature_C);
  const double surface_kelvin_squared = surface_kelvin * surface_kelvin;
  s.emitted = in.emission_factor * surface_kelvin_squared * surface_kelvin_squared;
  s.convection = convection_coefficients(in.convection, surface_temperature_C);
  s.convected = s.convection.heat_transfer_coefficient * in.exposed_area *
                (surface_temperature_C - in.air_temperature_C);
  const Evaporation e =
      evaporation(in.evaporation, surface_temperature_C, s.convection.mass_transfer_coefficient);
  s.skin_relative_humidity = e.skin_relative_humidity;
  s.ocular_water_loss = e.ocular_water_loss;
  s.cutaneous_water_loss = e.cutaneous_water_loss;
  s.evaporative_heat = e.evaporative_heat;
  return s;
}

SurfaceBalance solve_surface_balance(const SurfaceBalanceInputs& in, double surface_temperature_guess_C) {
  // the last three evaluations: Brent's method returns one of them, so the balance at
  // the root does not have to be evaluated again
  SurfaceBalance recent[3];
  for (SurfaceBalance& r : recent) r.surface_temperature_C = std::numeric_limits<double>::quiet_NaN();
  int next = 0;
  auto residual = [&](double surface_temperature) {
    SurfaceBalance& s = recent[next];
    next = (next + 1) % 3;
    s = evaluate_surface_balance(in, surface_temperature);
    return s.absorbed + s.conducted_from_core - s.emitted - s.convected - s.evaporative_heat;
  };
  // T_s lies within 30 C of the core, air and substrate temperatures (the bracket is
  // widened if not)
  const double lower = std::min({in.core_temperature_C, in.air_temperature_C, in.substrate_temperature_C}) - 30.0;
  const double upper = std::max({in.core_temperature_C, in.air_temperature_C, in.substrate_temperature_C}) + 30.0;
  // with a guess, the search starts with steps of 0.1 C, about the change of T_s between
  // two evaluations of the derivatives
  const double guess = surface_temperature_guess_C;
  const double root = guess > lower && guess < upper  // false for NaN
                          ? find_root_near(residual, guess, 0.1, lower, upper)
                          : find_root(residual, lower, upper);
  for (const SurfaceBalance& r : recent) {
    if (r.surface_temperature_C == root) return r;
  }
  return evaluate_surface_balance(in, root);
}

}  // namespace frog
