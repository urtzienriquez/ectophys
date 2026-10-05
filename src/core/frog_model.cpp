#include "frog_model.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "../numerics/root_finding.h"
#include "../physics/air_properties.h"
#include "../physics/constants.h"
#include "../physiology/metabolism_respiration.h"
#include "../physics/conduction.h"
#include "../physics/soil_water_uptake.h"
#include "../physiology/water_potential.h"

namespace frog {

namespace {

int orientation_index(SunPosture orientation) {
  return orientation == SunPosture::normal_to_sun ? 0 : orientation == SunPosture::parallel_to_sun ? 1 : 2;
}

}  // namespace

FrogModel::FrogModel(const Parameters& parameters, double standard_mass_g)
    : parameters_(parameters),
      options_(resolve_options(parameters)),
      default_posture_(frog::default_posture(parameters, options_)),
      standard_mass_kg_(standard_mass_g * kilograms_per_gram) {
  has_water_conserving_ = parameters.water_conserving_posture || parameters.hydroregulation;
  for (SunPosture orientation : {SunPosture::normal_to_sun, SunPosture::parallel_to_sun, SunPosture::average}) {
    for (bool water_conserving : {false, true}) {
      if (water_conserving && !has_water_conserving_) continue;
      for (bool pressed : {false, true}) {
        Posture posture;
        posture.orientation = orientation;
        posture.water_conserving = water_conserving;
        posture.pressed_to_ground = pressed;
        geometries_[orientation_index(orientation)][water_conserving][pressed] =
            compute_body_geometry(parameters, options_, standard_mass_g, posture);
      }
    }
  }
}

const BodyGeometry& FrogModel::geometry(const Posture& posture) const {
  if (posture.water_conserving && !has_water_conserving_) {
    throw std::logic_error("the water-conserving posture is used without water_conserving_posture or hydroregulation");
  }
  return geometries_[orientation_index(posture.orientation)][posture.water_conserving][posture.pressed_to_ground];
}

double FrogModel::substrate_conductance_at(const Conditions& c, const BodyGeometry& g) const {
  // the substrate conductivity of the environment, or the parameter where it is missing
  const double conductivity = std::isnan(c.substrate_conductivity_W_m_K) ? parameters_.substrate_conductivity_W_m_K
                                                                         : c.substrate_conductivity_W_m_K;
  return substrate_to_core_conductance(parameters_, options_, g, conductivity);
}

Fluxes FrogModel::fluxes(const Conditions& c, double time_since_contact_s,
                         double core_temperature_C, double body_mass_kg, const Posture& posture,
                         bool with_time_constant, double surface_temperature_guess_C) const {
  const Parameters& p = parameters_;
  const BodyGeometry& g = geometry(posture);
  Fluxes f;
  f.core_temperature_C = core_temperature_C;
  f.body_mass_g = body_mass_kg / kilograms_per_gram;
  f.hydration_level = body_mass_kg / standard_mass_kg_;
  f.water_potential_J_kg = water_potential(p, options_, f.hydration_level);

  const AirState air = air_state(c.air_temperature_C, c.relative_humidity_percent, c.pressure_Pa);

  // ---- exposed dorsal surface, Eq. 6 ----
  const SurfaceBalanceInputs surface_inputs =
      prepare_surface_balance(p, options_, g, c, air, core_temperature_C, f.water_potential_J_kg);
  f.surface = solve_surface_balance(surface_inputs, surface_temperature_guess_C);
  f.surface_temperature_C = f.surface.surface_temperature_C;

  // ---- core, Eq. 7 ----
  f.metabolic_heat = metabolic_heat(p, core_temperature_C, f.body_mass_g);
  const Respiration breathing = respiration(p, f.metabolic_heat, core_temperature_C, c, air);
  f.respiratory_heat = breathing.heat_loss;
  const double substrate_conductance = substrate_conductance_at(c, g);
  f.substrate_to_core = substrate_conductance * (c.substrate_temperature_C - core_temperature_C);
  f.core_to_surface = g.core_to_surface_conductance * (core_temperature_C - f.surface_temperature_C);
  const double heat_capacity = body_mass_kg * p.specific_heat_J_kg_K;  // W c_p
  f.core_temperature_rate =
      (f.substrate_to_core + f.metabolic_heat - f.core_to_surface - f.respiratory_heat) /
      heat_capacity;

  // ---- water, Eq. 1 ----
  f.evaporation = f.surface.cutaneous_water_loss;  // m_a, Eq. 3
  f.ocular_water = f.surface.ocular_water_loss;
  f.respiratory_water = breathing.water_loss;      // m_o
  const SoilUptake soil = soil_water_uptake(p, options_, g, c, time_since_contact_s, f.water_potential_J_kg,
                                            core_temperature_C);
  f.soil_uptake = soil.uptake;                     // m_s, Eq. 2
  f.soil_uptake_equilibrium = soil.equilibrium;
  f.soil_conductivity = soil.soil_conductivity;
  f.soil_diffusivity = soil.soil_diffusivity;
  const double net_gain = f.soil_uptake - f.evaporation - f.ocular_water - f.respiratory_water;
  // no urination until fully hydrated and uptake exceeds losses (Tracy)
  f.urination = (p.allow_urination && f.hydration_level >= 1.0 && net_gain > 0.0) ? net_gain : 0.0;
  f.storage = net_gain - f.urination;               // m_st

  // ---- time constant (output only) ----
  f.time_constant_s = std::numeric_limits<double>::quiet_NaN();
  if (!with_time_constant) return f;
  const double ts = f.surface_temperature_C;
  const double radiative = 4.0 * p.longwave_emissivity * stefan_boltzmann_constant * p.view_factor *
                           g.exposed_area * std::pow(celsius_to_kelvin(ts), 3);
  const double convective = f.surface.convection.heat_transfer_coefficient * g.exposed_area;
  const double step = 0.01;
  const double evaporative =
      (evaluate_surface_balance(surface_inputs, ts + step).evaporative_heat -
       f.surface.evaporative_heat) / step;
  const double surface_to_air = radiative + convective + std::max(evaporative, 0.0);
  const double core_to_air =
      1.0 / (1.0 / g.core_to_surface_conductance + 1.0 / surface_to_air) +
      substrate_conductance;
  f.time_constant_s = heat_capacity / core_to_air;
  return f;
}

void FrogModel::derivatives(const Conditions& c, double time_since_contact_s,
                            const std::vector<double>& state, const Posture& posture,
                            std::vector<double>& rates, double& surface_temperature_C) const {
  const Fluxes f = fluxes(c, time_since_contact_s, state[core_temperature_state],
                          state[body_mass_state], posture, false, surface_temperature_C);
  surface_temperature_C = f.surface_temperature_C;
  rates.assign(number_of_states, 0.0);
  rates[core_temperature_state] = f.core_temperature_rate;
  rates[body_mass_state] = f.storage;
  rates[cumulative_evaporation_state] = f.evaporation;
  rates[cumulative_ocular_state] = f.ocular_water;
  rates[cumulative_respiratory_state] = f.respiratory_water;
  rates[cumulative_soil_uptake_state] = f.soil_uptake;
  rates[cumulative_urination_state] = f.urination;
}

Fluxes FrogModel::steady_state(const Conditions& c, double hydration_level,
                               double time_since_contact_s, const Posture& posture) const {
  const double mass = hydration_level * standard_mass_kg_;
  auto rate = [&](double core) {
    return fluxes(c, time_since_contact_s, core, mass, posture, false).core_temperature_rate;
  };
  const double core = find_root(rate, c.air_temperature_C - 20.0, c.air_temperature_C + 20.0, 1e-8);
  return fluxes(c, time_since_contact_s, core, mass, posture);
}

double FrogModel::core_from_surface(const Conditions& c, double surface_temperature_C,
                                    double hydration_level, const Posture& posture) const {
  const Parameters& p = parameters_;
  const BodyGeometry& g = geometry(posture);
  const double mass_g = hydration_level * standard_mass_kg_ / kilograms_per_gram;
  const AirState air = air_state(c.air_temperature_C, c.relative_humidity_percent, c.pressure_Pa);
  auto balance = [&](double core) {
    const double metabolism = metabolic_heat(p, core, mass_g);
    const double substrate_conductance = substrate_conductance_at(c, g);
    return substrate_conductance * (c.substrate_temperature_C - core) + metabolism -
           g.core_to_surface_conductance * (core - surface_temperature_C) -
           respiration(p, metabolism, core, c, air).heat_loss;
  };
  return find_root(balance, surface_temperature_C - 20.0, surface_temperature_C + 20.0, 1e-10);
}

}  // namespace frog
