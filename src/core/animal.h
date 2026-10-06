// The coupled water and energy model of Tracy (1976), for any of the body shapes of
// body/geometry.h.
//
// State (integrated in time):
//   core temperature T_c (C)
//   body mass m (kg); the hydration level is theta = m / W, W the standard mass
//   cumulative water exchanged by each pathway (kg)
//
// Core energy balance, Eq. 7:
//   1/2 J [2 pi A_v A_c / (A_c - A_v)]^(1/2) k_t (T_v - T_c) + M(T_c, W)
//     = J [2 pi A_c A_s / (A_s - A_c)]^(1/2) k_t (T_c - T_s) + L V (rho_l - rho_a)
//       + W c_p dT_c/dt
// with T_s from the energy balance of the exposed skin, Eq. 6 (solved at every
// evaluation, physics/skin_balance.h). W c_p uses the current body mass.
//
// Water balance, Eq. 1: m_st = m_s - m_a - m_u - m_o (storage = change of body mass);
// m_o includes respiratory and ocular water loss.

#ifndef ECTOPHYS_CORE_ANIMAL_H
#define ECTOPHYS_CORE_ANIMAL_H

#include <limits>
#include <vector>

#include "../body/geometry.h"
#include "../io/environment.h"
#include "../io/parameters.h"
#include "../physics/skin_balance.h"
#include "options.h"

namespace ectophys {

enum State {
  temperature_core_state = 0,  // T_c, C
  body_mass_state,             // m, kg
  evaporation_state,           // cumulative m_a (skin), kg
  eyes_state,                  // cumulative eye evaporation, kg
  respiration_state,           // cumulative m_o (respiratory), kg
  uptake_state,                // cumulative m_s, kg
  urination_state,             // cumulative m_u, kg
  number_of_states
};

// Everything the model computes at one moment; the output columns are these quantities
// (water in g/min instead of kg/s).
struct Fluxes {
  double temperature_core_C;         // T_c
  double temperature_skin_C;         // T_s
  double body_mass_g;                // m
  double hydration;                  // theta = m / W
  double water_potential_J_kg;       // Psi
  SkinBalance skin;                  // the terms of Eq. 6, h_c, h_D, Q_abs components
  double metabolism_W;               // M
  double respiration_W;              // L V (rho_l - rho_a)
  double substrate_to_core_W;        // K_vc (T_v - T_c), Eq. 7 ventral conduction
  double core_to_skin_W;             // K_cs (T_c - T_s), Eq. 7 dorsal conduction
  double temperature_core_rate_K_s;  // dT_c/dt
  double evaporation_kg_s;           // m_a (skin)
  double eyes_kg_s;                  // eyes
  double respiration_kg_s;           // m_o (respiratory)
  double uptake_kg_s;                // m_s
  double uptake_equilibrium_kg_s;    // m_eq
  double soil_conductivity_kg_s_m3;  // k_soil used
  double soil_diffusivity_m2_s;      // D used
  double urination_kg_s;             // m_u
  double storage_kg_s;               // m_st = dm/dt
  double time_constant_s;            // tau = m c_p / (core-to-environment conductance), NaN if skipped
};

class Animal {
 public:
  Animal(const Parameters& parameters, double standard_mass_g);
  const ModelOptions& options() const { return options_; }
  double standard_mass_kg() const { return standard_mass_kg_; }
  // the posture of the parameters, and the body geometry in a posture
  const Posture& default_posture() const { return default_posture_; }
  const BodyGeometry& geometry() const { return geometry(default_posture_); }
  const BodyGeometry& geometry(const Posture& posture) const;

  // with_time_constant = false skips the time constant (not needed to integrate)
  // temperature_skin_guess_C: where to start solving Eq. 6 for T_s (NaN: no guess)
  Fluxes fluxes(const Conditions& conditions, double time_since_contact_s,
                double temperature_core_C, double body_mass_kg, const Posture& posture,
                bool with_time_constant = true,
                double temperature_skin_guess_C = std::numeric_limits<double>::quiet_NaN()) const;
  // temperature_skin_C: on entry the guess for T_s (NaN: none), on return the T_s
  // found, to start the next evaluation from
  void derivatives(const Conditions& conditions, double time_since_contact_s,
                   const std::vector<double>& state, const Posture& posture,
                   std::vector<double>& rates, double& temperature_skin_C) const;

  // T_c at which dT_c/dt = 0 for fixed hydration (Tracy's steady-state predictions).
  // The soil uptake is evaluated at the given time since contact (infinite = equilibrium).
  Fluxes steady_state(const Conditions& conditions, double hydration,
                      double time_since_contact_s, const Posture& posture) const;
  // T_c from Eq. 7 at steady state with a given (measured) skin temperature
  // (Tracy's Table 3 "dissection" of the core balance).
  double core_from_skin(const Conditions& conditions, double temperature_skin_C,
                        double hydration, const Posture& posture) const;

 private:
  double substrate_conductance_at(const Conditions& conditions, const BodyGeometry& geometry) const;  // W/K

  Parameters parameters_;
  ModelOptions options_;  // the formulations chosen by the text parameters
  Posture default_posture_;
  // geometry in every posture: [orientation][water_conserving][pressed_to_ground]; the
  // water-conserving ones only when the posture can be taken (water_conserving or
  // hydroregulation)
  BodyGeometry geometries_[3][2][2];
  bool has_water_conserving_ = false;
  double standard_mass_kg_;
};

}  // namespace ectophys

#endif
