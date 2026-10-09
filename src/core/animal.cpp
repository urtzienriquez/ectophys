#include "animal.h"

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
#include "../physiology/drinking.h"
#include "../physiology/water_potential.h"

namespace ectophys {

namespace {

int orientation_index(Orientation orientation) {
  return orientation == Orientation::normal_to_sun ? 0 : orientation == Orientation::parallel_to_sun ? 1 : 2;
}

}  // namespace

Animal::Animal(const Parameters& parameters, double standard_mass_g)
    : parameters_(parameters),
      options_(resolve_options(parameters)),
      default_posture_(ectophys::default_posture(parameters, options_)),
      standard_mass_kg_(standard_mass_g * kilograms_per_gram) {
  // the parameters of each body state: the physiological values it replaces
  for (const BodyState& state : options_.body_states) {
    Parameters p = parameters;
    if (!std::isnan(state.solar_absorptivity)) p.solar_absorptivity = state.solar_absorptivity;
    if (!std::isnan(state.skin_resistance_s_m)) p.skin_resistance_s_m = state.skin_resistance_s_m;
    if (!std::isnan(state.skin_wet_fraction)) p.skin_wet_fraction = state.skin_wet_fraction;
    state_parameters_.push_back(p);
  }
  geometries_.resize(options_.body_states.size());
  compute_geometries(standard_mass_g);
}

void Animal::set_standard_mass(double standard_mass_g) {
  standard_mass_kg_ = standard_mass_g * kilograms_per_gram;
  compute_geometries(standard_mass_g);
}

void Animal::compute_geometries(double standard_mass_g) {
  for (size_t state = 0; state < geometries_.size(); ++state) {
    for (Orientation orientation : {Orientation::normal_to_sun, Orientation::parallel_to_sun, Orientation::average}) {
      Posture posture;
      posture.orientation = orientation;
      posture.body_state = state;
      geometries_[state][orientation_index(orientation)] =
          compute_body_geometry(state_parameters_[state], options_, standard_mass_g, posture);
    }
  }
}

const BodyGeometry& Animal::geometry(const Posture& posture) const {
  if (posture.body_state >= geometries_.size()) throw std::logic_error("a posture with an unknown body state");
  return geometries_[posture.body_state][orientation_index(posture.orientation)];
}

const Parameters& Animal::parameters(const Posture& posture) const {
  if (posture.body_state >= state_parameters_.size()) throw std::logic_error("a posture with an unknown body state");
  return state_parameters_[posture.body_state];
}

Posture Animal::posture_like(const Posture& posture, const Animal& other) const {
  Posture like = default_posture_;
  like.orientation = posture.orientation;
  const std::string& name = other.options().body_states.at(posture.body_state).name;
  for (size_t i = 0; i < options_.body_states.size(); ++i) {
    if (options_.body_states[i].name == name) like.body_state = i;
  }
  return like;
}

double Animal::substrate_conductance_at(const Conditions& c, const BodyGeometry& g) const {
  // the substrate conductivity of the environment, or the parameter where it is missing
  const double conductivity = std::isnan(c.substrate_conductivity_W_m_K) ? parameters_.substrate_conductivity_W_m_K
                                                                         : c.substrate_conductivity_W_m_K;
  return substrate_to_core_conductance(parameters_, options_, g, conductivity);
}

Fluxes Animal::fluxes(const Conditions& c, double time_since_contact_s,
                      double temperature_core_C, double body_mass_kg, const Posture& posture,
                      bool with_time_constant, double temperature_skin_guess_C) const {
  const Parameters& p = parameters(posture);
  const BodyGeometry& g = geometry(posture);
  Fluxes f;
  f.temperature_core_C = temperature_core_C;
  f.body_mass_g = body_mass_kg / kilograms_per_gram;
  // hydration level: theta = m / W
  f.hydration = body_mass_kg / standard_mass_kg_;
  // body water potential Psi(theta): Eq. 19 or the specific hydration (water_potential.h)
  f.water_potential_J_kg = water_potential(p, options_, f.hydration);

  const AirState air = air_state(c.temperature_air_C, c.humidity_air_percent, c.pressure_Pa);

  // ---- exposed skin: Eq. 6 solved for T_s (physics/skin_balance.h) ----
  const SkinBalanceInputs skin_inputs =
      prepare_skin_balance(p, options_, g, c, air, temperature_core_C, f.water_potential_J_kg);
  f.skin = solve_skin_balance(skin_inputs, temperature_skin_guess_C);
  f.temperature_skin_C = f.skin.temperature_skin_C;

  // ---- core, Eq. 7 ----
  // M(T_c, m) and the respiratory loss L V (rho_l - rho_a) (metabolism_respiration.h);
  // with the DEB model M = heat_ref c_T(T_c) and the oxygen demand oxygen_ref c_T(T_c)
  double oxygen_demand_W;  // the oxygen consumed, as metabolic heat at 20.1 J/ml O2
  double respiratory_quotient = p.respiratory_quotient;
  f.temperature_correction = std::numeric_limits<double>::quiet_NaN();
  f.food_water_kg_s = 0.0;
  if (budget_) {
    f.temperature_correction = budget_->temperature_correction(temperature_core_C);
    f.food_water_kg_s = water_reference_kg_s_ * f.temperature_correction;
    const bool on = options_.metabolism == Metabolism::deb;
    f.metabolism_W = on ? heat_reference_W_ * f.temperature_correction : 0.0;
    oxygen_demand_W = on ? oxygen_reference_W_ * f.temperature_correction : 0.0;
    respiratory_quotient = respiratory_quotient_;
  } else {
    f.metabolism_W = options_.metabolism == Metabolism::allometric ? metabolic_heat(p, temperature_core_C, f.body_mass_g) : 0.0;
    oxygen_demand_W = f.metabolism_W;
  }
  const Respiration breathing = respiration(p, oxygen_demand_W, respiratory_quotient, temperature_core_C, c, air);
  f.respiration_W = breathing.heat_W;
  // ventral conduction from the substrate: K_vc (T_v - T_c)
  const double substrate_conductance = substrate_conductance_at(c, g);
  f.substrate_to_core_W = substrate_conductance * (c.temperature_substrate_C - temperature_core_C);
  // dorsal conduction to the skin: K_cs (T_c - T_s)
  f.core_to_skin_W = g.core_to_skin_conductance * (temperature_core_C - f.temperature_skin_C);
  const double heat_capacity = body_mass_kg * p.specific_heat_J_kg_K;  // m c_p (Tracy: W c_p)
  // Eq. 7, printed (p. 298) as K_vc (T_v - T_c) + M(T_c, W) = K_cs (T_c - T_s)
  // + L V (rho_l - rho_a) + W c_p dT_c/dt; here solved for the storage term, with the
  // current mass m for W (animal.h):
  //   m c_p dT_c/dt = K_vc (T_v - T_c) + M - K_cs (T_c - T_s) - L V (rho_l - rho_a)
  f.temperature_core_rate_K_s =
      (f.substrate_to_core_W + f.metabolism_W - f.core_to_skin_W - f.respiration_W) /
      heat_capacity;

  // ---- water, Eq. 1 ----
  f.evaporation_kg_s = f.skin.evaporation_kg_s;  // m_a, Eq. 3
  f.eyes_kg_s = f.skin.eyes_kg_s;
  f.respiration_kg_s = breathing.water_kg_s;     // m_o
  // m_s, Eq. 2 and Appendix I (soil_water_uptake.h)
  const SoilUptake soil = soil_water_uptake(p, options_, g, c, time_since_contact_s, f.water_potential_J_kg,
                                            temperature_core_C);
  f.uptake_kg_s = soil.uptake_kg_s;
  f.uptake_equilibrium_kg_s = soil.uptake_equilibrium_kg_s;
  f.soil_conductivity_kg_s_m3 = soil.soil_conductivity_kg_s_m3;
  f.soil_diffusivity_m2_s = soil.soil_diffusivity_m2_s;
  // m_d = a r W min(1, (1 - theta) / 0.01) while drinking (physiology/drinking.h)
  f.drinking_kg_s = drinking_ ? drinking_kg_s(p, c.drinking_water_available, f.hydration, standard_mass_kg_) : 0.0;
  // the net gain before urination: m_s - m_a - m_eyes - m_o (m_s with the food water of the
  // DEB model and the water drunk)
  const double net_gain =
      f.uptake_kg_s + f.food_water_kg_s - f.evaporation_kg_s - f.eyes_kg_s - f.respiration_kg_s + f.drinking_kg_s;
  // no urination until fully hydrated and uptake exceeds losses (Tracy):
  //   m_u = max(0, m_s - m_a - m_o) when theta >= 1, else 0
  f.urination_kg_s = (p.urination && f.hydration >= 1.0 && net_gain > 0.0) ? net_gain : 0.0;
  // Eq. 1, printed (p. 294) as m_s = m_a + m_u + m_o + m_st; here solved for the storage,
  // the change of body mass (animal.h):
  //   m_st = dm/dt = m_s - m_a - m_u - m_o (+ m_d)
  f.storage_kg_s = net_gain - f.urination_kg_s;

  // ---- time constant (output only) ----
  //   tau = m c_p / [K_vc + (1/K_cs + 1/G_s)^-1],
  //   G_s = 4 epsilon sigma F A_s T_s^3 + h_c A_s + d(q_evap)/dT_s (+ h_w A_w in water),
  // the conductance from the core to the environment linearised at T_s (the radiation and
  // convection terms only over the part of the skin in air)
  f.time_constant_s = std::numeric_limits<double>::quiet_NaN();
  if (!with_time_constant) return f;
  const double ts = f.temperature_skin_C;
  const double radiative = 4.0 * p.longwave_emissivity * stefan_boltzmann_constant * p.view_factor *
                           g.exposed_area * std::pow(celsius_to_kelvin(ts), 3);
  const double convective = f.skin.convection.heat_transfer_coefficient * g.exposed_area;
  // d(q_evap)/dT_s by a forward difference of 0.01 C
  const double step = 0.01;
  const double evaporative =
      (evaluate_skin_balance(skin_inputs, ts + step).evaporation_W -
       f.skin.evaporation_W) / step;
  const double to_water =
      skin_inputs.in_water
          ? water_heat_transfer_coefficient(skin_inputs.water_length, ts, skin_inputs.temperature_water_C,
                                            skin_inputs.water_speed_m_s) * skin_inputs.submerged_area
          : 0.0;
  const double skin_to_air = (skin_inputs.in_water ? skin_inputs.exposed_area / g.exposed_area : 1.0) *
                                 (radiative + convective) +
                             std::max(evaporative, 0.0) + to_water;
  const double core_to_air =
      1.0 / (1.0 / g.core_to_skin_conductance + 1.0 / skin_to_air) +
      substrate_conductance;
  f.time_constant_s = heat_capacity / core_to_air;
  return f;
}

void Animal::derivatives(const Conditions& c, double time_since_contact_s,
                         const std::vector<double>& state, const Posture& posture,
                         std::vector<double>& rates, double& temperature_skin_C) const {
  const Fluxes f = fluxes(c, time_since_contact_s, state[temperature_core_state],
                          state[body_mass_state], posture, false, temperature_skin_C);
  temperature_skin_C = f.temperature_skin_C;
  // d/dt of the state: dT_c/dt (Eq. 7), dm/dt = m_st (Eq. 1), and every water pathway
  // (and with the DEB model d tau / dt = c_T, in physiological days per second)
  rates.assign(state.size(), 0.0);
  if (budget_) rates[deb_time_state] = f.temperature_correction / seconds_per_day;
  if (drinking_state_ >= 0) rates[drinking_state_] = f.drinking_kg_s;
  rates[temperature_core_state] = f.temperature_core_rate_K_s;
  rates[body_mass_state] = f.storage_kg_s;
  rates[evaporation_state] = f.evaporation_kg_s;
  rates[eyes_state] = f.eyes_kg_s;
  rates[respiration_state] = f.respiration_kg_s;
  rates[uptake_state] = f.uptake_kg_s;
  rates[urination_state] = f.urination_kg_s;
}

Fluxes Animal::steady_state(const Conditions& c, double hydration,
                            double time_since_contact_s, const Posture& posture) const {
  const double mass = hydration * standard_mass_kg_;
  // the T_c at which Eq. 7 gives dT_c/dt = 0, searched within 20 C of the air temperature
  auto rate = [&](double core) {
    return fluxes(c, time_since_contact_s, core, mass, posture, false).temperature_core_rate_K_s;
  };
  const double core = find_root(rate, c.temperature_air_C - 20.0, c.temperature_air_C + 20.0, 1e-8);
  return fluxes(c, time_since_contact_s, core, mass, posture);
}

double Animal::core_from_skin(const Conditions& c, double temperature_skin_C,
                              double hydration, const Posture& posture) const {
  const Parameters& p = parameters(posture);
  const BodyGeometry& g = geometry(posture);
  const double mass_g = hydration * standard_mass_kg_ / kilograms_per_gram;
  const AirState air = air_state(c.temperature_air_C, c.humidity_air_percent, c.pressure_Pa);
  // Eq. 7 at steady state with T_s given, solved for T_c:
  //   K_vc (T_v - T_c) + M(T_c) - K_cs (T_c - T_s) - L V (rho_l - rho_a) = 0
  auto balance = [&](double core) {
    const double metabolism = options_.metabolism == Metabolism::none ? 0.0 : metabolic_heat(p, core, mass_g);
    const double substrate_conductance = substrate_conductance_at(c, g);
    return substrate_conductance * (c.temperature_substrate_C - core) + metabolism -
           g.core_to_skin_conductance * (core - temperature_skin_C) -
           respiration(p, metabolism, p.respiratory_quotient, core, c, air).heat_W;
  };
  return find_root(balance, temperature_skin_C - 20.0, temperature_skin_C + 20.0, 1e-10);
}

}  // namespace ectophys
