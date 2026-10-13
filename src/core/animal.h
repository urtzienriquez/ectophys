// The coupled water and energy model of Tracy (1976), for any of the body shapes of
// body/geometry.h.
//
// State (integrated in time):
//   core temperature T_c (C)
//   body mass m (kg); the hydration level is theta = m / W, W the standard mass
//   cumulative water exchanged by each pathway (kg)
//
// Core energy balance, Tracy Eq. 7, as printed (p. 298):
//   1/2 J [2 pi A_v A_c / (A_c - A_v)]^(1/2) k_t (T_v - T_c) + M(T_c, W)
//     = J [2 pi A_c A_s / (A_s - A_c)]^(1/2) k_t (T_c - T_s) + L V (rho_l - rho_a)
//       + [W c_p (dT_c/dt)]
// evaluated (animal.cpp) solved for the storage term:
//   m c_p dT_c/dt = K_vc (T_v - T_c) + M(T_c, m) - K_cs (T_c - T_s) - L V (rho_l - rho_a)
// with T_s from the energy balance of the exposed skin, Eq. 6 (solved at every
// evaluation, physics/skin_balance.h). Differences from the printed form: the heat
// capacity uses the current body mass m, not the standard mass W; K_cs and K_vc can also
// be those of uniform_heat_generation (physics/conduction.h); Tracy gives no formulation
// of M and L V (rho_l - rho_a) (he neglects both), so those of NicheMapR are used
// (physiology/metabolism_respiration.h); c_p, which Tracy does not give, is NicheMapR's.
//
// With thermal_layers = core_shell the body has a shell, a node with a heat capacity of its
// own between the core and the skin, and with appendages = limbs a node for the limbs
// (Tracy 1982, Figs. 4 and 6; animal.cpp); blood flow carries heat from the core to the
// shell (or to the skin) and to the limbs (Tracy 1982, Eq. 9).
//
// Water balance, Tracy Eq. 1, as printed (p. 294):
//   m_s = m_a + m_u + m_o + m_st
// and the storage, Eq. 4 (p. 295):
//   m_st = W (d theta_frog / d Psi_frog) (d Psi_frog / dt)
// evaluated with Eq. 1 solved for the storage, integrated as the change of body mass:
//   dm/dt = m_st = m_s - m_a - m_u - m_o (+ m_d)
// so Eq. 4 is not needed: the hydration theta = m / W, and the water potential from it
// (Eq. 19), follow from the integrated mass. m_o includes respiratory and ocular water
// loss. With the DEB model m_s also includes the water of food and metabolism less that
// of faeces and urine, and while the animal drinks (drinking = "rate",
// physiology/drinking.h) the water it drinks, m_d.

#ifndef ECTOPHYS_CORE_ANIMAL_H
#define ECTOPHYS_CORE_ANIMAL_H

#include <array>
#include <limits>
#include <vector>

#include "../body/geometry.h"
#include "../deb/energy_budget.h"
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
  number_of_states,
  // with the DEB model (deb), one more state: the physiological time since the last
  // update of the energy budget, d tau / dt = c_T(T_c) (days at T_ref per day)
  deb_time_state = number_of_states
};

// The temperatures of the nodes of the body other than the core (Tracy 1982, Figs. 4 and
// 6): the shell (thermal_layers = core_shell) and the limbs (appendages = limbs). NaN: not
// known, taken at the core temperature (a body of uniform temperature).
struct BodyNodes {
  double shell_C = std::numeric_limits<double>::quiet_NaN();
  double limbs_C = std::numeric_limits<double>::quiet_NaN();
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
  // the rate of the mean temperature of the body, all the heat it gains from the
  // environment over its whole heat capacity (dT_c/dt for a body of one node)
  double temperature_body_rate_K_s;
  double evaporation_kg_s;           // m_a (skin)
  double eyes_kg_s;                  // eyes
  double respiration_kg_s;           // m_o (respiratory)
  double uptake_kg_s;                // m_s
  double food_water_kg_s;            // DEB: food and metabolic water less that of faeces and urine (0 without)
  double drinking_kg_s;              // m_d, the water drunk (0 when not drinking)
  double uptake_equilibrium_kg_s;    // m_eq
  double soil_conductivity_kg_s_m3;  // k_soil used
  double soil_diffusivity_m2_s;      // D used
  double urination_kg_s;             // m_u
  double storage_kg_s;               // m_st = dm/dt
  double time_constant_s;            // tau = m c_p / (core-to-environment conductance), NaN if skipped
  double temperature_correction;     // c_T(T_c) of the DEB model, NaN without it
  // the other nodes (NaN, or 0 for the heat flows, when the body has none)
  double temperature_shell_C;        // T_sh (core_shell)
  double temperature_shell_rate_K_s; // dT_sh/dt
  double core_to_shell_W;            // (K_csh + K_b) (T_c - T_sh), tissue and blood
  double blood_to_shell_W;           // K_b (T_c - T_sh) or, without a shell, K_b (T_c - T_s): the blood's part
  double temperature_limbs_C;        // T_l (limbs)
  double temperature_limbs_rate_K_s; // dT_l/dt
  double core_to_limbs_W;            // (K_t + K_bl) (T_c - T_l)
  double blood_to_limbs_W;           // K_bl (T_c - T_l)
  SkinBalance limbs;                 // the energy balance of the limbs' surface, at T_l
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
  // the parameters in a posture: those of the animal, with the physiological values of
  // its body state (solar_absorptivity, skin_resistance_s_m, skin_wet_fraction)
  const Parameters& parameters(const Posture& posture) const;
  // the posture of this animal closest to one of another animal (of a life cycle): the
  // same orientation, and the body state of the same name, or its usual one
  Posture posture_like(const Posture& posture, const Animal& other) const;

  // with_time_constant = false skips the time constant (not needed to integrate)
  // skin_guess: where to start solving Eq. 6 for T_s (physics/skin_balance.h; none: from
  // the inner node)
  // nodes: the temperatures of the shell and limbs, when the body has them (NaN: at T_c)
  Fluxes fluxes(const Conditions& conditions, double time_since_contact_s,
                double temperature_core_C, double body_mass_kg, const Posture& posture,
                bool with_time_constant = true,
                const SkinGuess& skin_guess = SkinGuess{},
                const BodyNodes& nodes = BodyNodes{}) const;
  // The same with the shell and the limbs at their steady state for this core temperature.
  Fluxes fluxes_nodes_steady(const Conditions& conditions, double time_since_contact_s,
                             double temperature_core_C, double body_mass_kg, const Posture& posture,
                             bool with_time_constant = true) const;
  // Whether the body has a shell or limbs, and the indices of their temperatures in the
  // state of the integration (-1: none), set by the simulation.
  bool has_shell() const { return shell_; }
  bool has_limbs() const { return limbs_; }
  void set_node_states(long shell_state, long limbs_state) {
    shell_state_ = shell_state;
    limbs_state_ = limbs_state;
  }
  BodyNodes nodes_in(const std::vector<double>& state) const;
  // skin_guess: on entry where to start solving Eq. 6, on return the T_s found (and the
  // slope there), to start the next evaluation from
  void derivatives(const Conditions& conditions, double time_since_contact_s,
                   const std::vector<double>& state, const Posture& posture,
                   std::vector<double>& rates, SkinGuess& skin_guess) const;

  // T_c at which dT_c/dt = 0 for fixed hydration (Tracy's steady-state predictions),
  // searched from a guess (NaN: the air temperature), for example the T_c of the moment.
  // The soil uptake is evaluated at the given time since contact (infinite = equilibrium).
  Fluxes steady_state(const Conditions& conditions, double hydration,
                      double time_since_contact_s, const Posture& posture,
                      double temperature_core_guess_C = std::numeric_limits<double>::quiet_NaN()) const;
  // T_c from Eq. 7 at steady state with a given (measured) skin temperature
  // (Tracy's Table 3 "dissection" of the core balance).
  double core_from_skin(const Conditions& conditions, double temperature_skin_C,
                        double hydration, const Posture& posture) const;

  // The DEB model (deb): the body grows (the geometry of every posture is recomputed for
  // the new standard mass), and the metabolic heat and oxygen consumption are those of
  // the energy budget at T_ref, multiplied at each core temperature by its c_T:
  //   M = heat_ref c_T(T_c);  the respiration supplies O2 = oxygen_ref c_T(T_c)
  // (oxygen as the equivalent metabolic heat, 20.1 J/ml O2, which respiration() uses).
  void use_energy_budget(const EnergyBudget* budget) { budget_ = budget; }
  void set_standard_mass(double standard_mass_g);
  // Drinking (drinking = "rate"): whether the animal drinks in the coming hour (it is
  // thirsty, physiology/drinking.h), and the index of the state of the cumulative water
  // drunk (-1: none)
  void set_drinking(bool drinking) { drinking_ = drinking; }
  bool drinking() const { return drinking_; }
  void set_drinking_state(long index) { drinking_state_ = index; }
  // and the water gained with food and metabolism, less that lost with faeces and
  // urine, water_ref c_T(T_c) (kg/s), which enters Eq. 1; the respiration exhales the CO2
  // of the budget (its respiratory quotient, mol CO2 / mol O2)
  void set_energy_budget_metabolism(double heat_reference_W, double oxygen_reference_W,
                                    double water_reference_kg_s, double respiratory_quotient) {
    heat_reference_W_ = heat_reference_W;
    oxygen_reference_W_ = oxygen_reference_W;
    water_reference_kg_s_ = water_reference_kg_s;
    respiratory_quotient_ = respiratory_quotient;
  }

 private:
  double substrate_conductance_at(const Conditions& conditions, const BodyGeometry& geometry) const;  // W/K
  void compute_geometries(double standard_mass_g);

  const EnergyBudget* budget_ = nullptr;
  double heat_reference_W_ = 0.0, oxygen_reference_W_ = 0.0, water_reference_kg_s_ = 0.0;
  double respiratory_quotient_ = 0.8;
  Parameters parameters_;
  ModelOptions options_;  // the formulations chosen by the text parameters
  Posture default_posture_;
  // per body state (options_.body_states): the parameters, and the geometry in each
  // orientation, [state][orientation]
  std::vector<Parameters> state_parameters_;
  std::vector<std::array<BodyGeometry, 3>> geometries_;
  bool drinking_ = false;
  long drinking_state_ = -1;
  bool shell_ = false, limbs_ = false;
  long shell_state_ = -1, limbs_state_ = -1;
  double standard_mass_kg_;
};

}  // namespace ectophys

#endif
