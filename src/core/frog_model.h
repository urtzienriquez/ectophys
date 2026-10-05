// The coupled water and energy model of Tracy (1976).
//
// State (integrated in time):
//   core temperature T_c (C)
//   body mass (kg); the hydration level is body mass / standard mass
//   cumulative water exchanged by each pathway (kg)
//
// Core energy balance, Eq. 7:
//   1/2 J [2 pi A_v A_c / (A_c - A_v)]^(1/2) k_t (T_v - T_c) + M(T_c, W)
//     = J [2 pi A_c A_s / (A_s - A_c)]^(1/2) k_t (T_c - T_s) + L V (rho_l - rho_a)
//       + W c_p dT_c/dt
// with T_s from the exposed-surface balance, Eq. 6 (solved at every evaluation).
// W c_p uses the current body mass.
//
// Water balance, Eq. 1: m_st = m_s - m_a - m_u - m_o (storage = change of body mass);
// m_o includes respiratory and ocular water loss
//
// Despite the file name the model handles any of the shapes of body/geometry.h.

#ifndef ECTOPHYS_CORE_FROG_MODEL_H
#define ECTOPHYS_CORE_FROG_MODEL_H

#include <limits>
#include <vector>

#include "../body/geometry.h"
#include "../io/environment.h"
#include "../io/parameters.h"
#include "../physics/surface_balance.h"
#include "options.h"

namespace frog {

enum State {
  core_temperature_state = 0,
  body_mass_state,
  cumulative_evaporation_state,   // m_a (skin)
  cumulative_ocular_state,        // eyes
  cumulative_respiratory_state,   // m_o
  cumulative_soil_uptake_state,   // m_s
  cumulative_urination_state,     // m_u
  number_of_states
};

struct Fluxes {
  double core_temperature_C;
  double surface_temperature_C;
  double body_mass_g;
  double hydration_level;
  double water_potential_J_kg;
  SurfaceBalance surface;            // Eq. 6 terms, h_c, h_D, Q_abs components
  double metabolic_heat;             // M, W
  double respiratory_heat;           // L V (rho_l - rho_a), W
  double substrate_to_core;          // Eq. 7 ventral conduction, W
  double core_to_surface;            // Eq. 7 dorsal conduction, W
  double core_temperature_rate;      // dT_c/dt, K / s
  double evaporation;                // m_a (skin), kg / s
  double ocular_water;               // eyes, kg / s
  double respiratory_water;          // m_o, kg / s
  double soil_uptake;                // m_s, kg / s
  double soil_uptake_equilibrium;    // m_eq, kg / s
  double soil_conductivity;          // k_soil used, kg s / m3
  double soil_diffusivity;           // D used, m2 / s
  double urination;                  // m_u, kg / s
  double storage;                    // m_st, kg / s
  double time_constant_s;            // W c_p / (core-to-environment conductance), NaN if skipped
};

class FrogModel {
 public:
  FrogModel(const Parameters& parameters, double standard_mass_g);
  const ModelOptions& options() const { return options_; }
  double standard_mass_kg() const { return standard_mass_kg_; }
  // the posture of the parameters, and the body geometry in a posture
  const Posture& default_posture() const { return default_posture_; }
  const BodyGeometry& geometry() const { return geometry(default_posture_); }
  const BodyGeometry& geometry(const Posture& posture) const;

  // with_time_constant = false skips the time constant (not needed to integrate)
  // surface_temperature_guess_C: where to start solving Eq. 6 for T_s (NaN: no guess)
  Fluxes fluxes(const Conditions& conditions, double time_since_contact_s,
                double core_temperature_C, double body_mass_kg, const Posture& posture,
                bool with_time_constant = true,
                double surface_temperature_guess_C = std::numeric_limits<double>::quiet_NaN()) const;
  // surface_temperature_C: on entry the guess for T_s (NaN: none), on return the T_s
  // found, to start the next evaluation from
  void derivatives(const Conditions& conditions, double time_since_contact_s,
                   const std::vector<double>& state, const Posture& posture,
                   std::vector<double>& rates, double& surface_temperature_C) const;

  // T_c at which dT_c/dt = 0 for fixed hydration (Tracy's steady-state predictions).
  // The soil uptake is evaluated at the given time since contact (infinite = equilibrium).
  Fluxes steady_state(const Conditions& conditions, double hydration_level,
                      double time_since_contact_s, const Posture& posture) const;
  // T_c from Eq. 7 at steady state with a given (measured) surface temperature
  // (Tracy's Table 3 "dissection" of the core balance).
  double core_from_surface(const Conditions& conditions, double surface_temperature_C,
                           double hydration_level, const Posture& posture) const;

 private:
  double substrate_conductance_at(const Conditions& conditions, const BodyGeometry& geometry) const;  // W/K

  Parameters parameters_;
  ModelOptions options_;  // the formulations chosen by the text parameters
  Posture default_posture_;
  // geometry in every posture: [orientation][water_conserving][pressed_to_ground]; the
  // water-conserving ones only when the posture can be taken (water_conserving_posture or
  // hydroregulation)
  BodyGeometry geometries_[3][2][2];
  bool has_water_conserving_ = false;
  double standard_mass_kg_;
};

}  // namespace frog

#endif
