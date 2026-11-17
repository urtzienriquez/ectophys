// The coupled water and energy model of Tracy (1976), for any shape of animal/geometry.h.
//
// Core energy balance, Tracy 1976 Eq. 7, as printed (p. 298):
//   1/2 J [2 pi A_v A_c / (A_c - A_v)]^(1/2) k_t (T_v - T_c) + M(T_c, W)
//     = J [2 pi A_c A_s / (A_s - A_c)]^(1/2) k_t (T_c - T_s) + L V (rho_l - rho_a) + [W c_p (dT_c/dt)]
// as evaluated, solved for the storage, with T_s from Eq. 6 (balance/skin_balance.h):
//   m c_p dT_c/dt = K_vc (T_v - T_c) + M(T_c, m) - K_cs (T_c - T_s) - L V (rho_l - rho_a)
// (heat capacity of the current mass m, not W; M from Andrews and Pough 1985; respiration
// and c_p from NicheMapR's ectotherm, which Tracy does not give)
//
// Shell and limbs nodes: Tracy 1982, Figs. 4 and 6; blood flow, Tracy 1982 Eq. 9.
//
// Water balance, Tracy 1976 Eq. 1 (p. 294) and Eq. 4 (p. 295), as printed:
//   m_s = m_a + m_u + m_o + m_st,   m_st = W (d theta / d Psi) (d Psi / dt)
// as evaluated, Eq. 1 integrated as the change of mass (Eq. 4 not needed; theta = m / W):
//   dm/dt = m_st = m_s - m_a - m_u - m_o (+ m_d)
// (m_o: respiratory and ocular; m_s includes DEB food and metabolic water; m_d: drinking)

#ifndef ECTOPHYS_BALANCE_HEAT_WATER_BALANCE_H
#define ECTOPHYS_BALANCE_HEAT_WATER_BALANCE_H

#include "../base/types.h"

#include <math.h>

#include "../animal/animal.h"
#include "skin_balance.h"
#include "../deb/energy_budget.h"
#include "../environment/conditions.h"
#include "../parameters/parameters.h"

// NaN: taken at the core temperature.
struct NodeTemperatures
{
    f64 shell_C;
    f64 limbs_C;
};

const NodeTemperatures no_node_temperatures = {NAN, NAN};

// Everything at one moment; the output columns (water there in g/min).
struct Fluxes
{
    f64 temperature_core_C;        // T_c
    f64 temperature_skin_C;        // T_s
    f64 body_mass_g;               // m
    f64 hydration;                 // theta = m / W
    f64 water_potential_J_kg;      // Psi
    SkinBalance skin;              // the terms of Eq. 6, h_c, h_D, Q_abs components
    f64 metabolism_W;              // M
    f64 respiration_W;             // L V (rho_l - rho_a)
    f64 substrate_to_core_W;       // K_vc (T_v - T_c), Eq. 7 ventral conduction
    f64 core_to_skin_W;            // K_cs (T_c - T_s), Eq. 7 dorsal conduction
    f64 temperature_core_rate_K_s; // dT_c/dt
    // heat gained from the environment / whole heat capacity (dT_c/dt for one node)
    f64 temperature_body_rate_K_s;
    f64 evaporation_kg_s;              // m_a (skin)
    f64 eyes_kg_s;                     // eyes
    f64 respiration_kg_s;              // m_o (respiratory)
    f64 uptake_kg_s;                   // m_s
    f64 food_water_kg_s;               // DEB: food and metabolic water less that of faeces and urine (0 without)
    f64 drinking_kg_s;                 // m_d, the water drunk (0 when not drinking)
    f64 uptake_equilibrium_kg_s;       // m_eq
    f64 soil_conductivity_kg_s_per_m3; // k_soil used
    f64 soil_diffusivity_m2_s;         // D used
    f64 urination_kg_s;                // m_u
    f64 storage_kg_s;                  // m_st = dm/dt
    f64 time_constant_s;               // tau = m c_p / (core-to-environment conductance), NaN if skipped
    f64 temperature_correction;        // c_T(T_c) of the DEB model, NaN without it
    // NaN, or 0 for the heat flows, when the body has no such node
    f64 temperature_shell_C;        // T_sh (core_shell)
    f64 temperature_shell_rate_K_s; // dT_sh/dt
    f64 core_to_shell_W;            // (K_csh + K_b) (T_c - T_sh), tissue and blood
    f64 blood_to_shell_W;           // K_b (T_c - T_sh) or, without a shell, K_b (T_c - T_s): the blood's part
    f64 temperature_limbs_C;        // T_l (limbs)
    f64 temperature_limbs_rate_K_s; // dT_l/dt
    f64 core_to_limbs_W;            // (K_t + K_bl) (T_c - T_l)
    f64 blood_to_limbs_W;           // K_bl (T_c - T_l)
    SkinBalance limbs_surface;      // the energy balance of the limbs' surface, at T_l
};

// What the body brings to an evaluation besides T_c and m; changes hour to hour.
// DEB, at T_ref, times c_T(T_c): M = heat_ref c_T, O2 = oxygen_ref c_T (as heat, 20.1 J/ml O2),
// food water less faeces and urine = water_ref c_T (kg/s, into Eq. 1).
struct BodyInputs
{
    const EnergyBudget *budget; // none: the metabolism of the parameters
    f64 heat_reference_W;
    f64 oxygen_reference_W;
    f64 water_reference_kg_s;
    f64 respiratory_quotient; // mol CO2 / mol O2
    bool drinking;            // in the coming hour, at a rate
    bool refilling;           // in the coming hour, a refill m -> m + a (W - m) after the choice of place
    // mother of a viviparous embryo: her allometric metabolism, no food water; c_T of the budget
    bool carrying_embryo;
};

static BodyInputs default_body_inputs()
{
    BodyInputs inputs = {};
    inputs.respiratory_quotient = 0.8;
    return inputs;
}
// How a thirsty animal drinks in the coming hour: at a rate (drinking = rate), or by a refill after
// the choice of place (refill) where the body's water is integrated (a transient run, a decision
// explained; with the hydration fixed, steady state and mode given, it does not refill).
static void set_drinking_inputs(BodyInputs *inputs, Drinking how, bool thirsty, bool water_integrated)
{
    inputs->drinking = thirsty && how == Drinking_rate;
    inputs->refilling = water_integrated && thirsty && how == Drinking_refill;
}
// BodyInputs from the budget's rates at T_ref (per physiological day): heat, oxygen as
// heat (20.1 J/ml O2) and the water of food processed, metabolism, faeces and urine. Food
// water becomes body water when processed (as NicheMapR's DEB model); until then it is in
// the stomach, part of the standard mass.
static void set_body_inputs_from_budget(const Parameters *pars, const EnergyBudget *budget, const DebFlows *rates,
                                        BodyInputs *inputs);

// Index of each state in the integration vector (-1: not in this run). T_c, shell, limbs in C;
// mass and water totals in kg; deb_time: d tau / dt = c_T(T_c), days at T_ref.
struct StateLayout
{
    s64 temperature_core, body_mass;
    s64 evaporation, eyes, respiration, uptake, urination; // totals
    s64 deb_time, drinking, shell, limbs;
    u64 size;
};
static StateLayout state_layout(bool energy_budget, bool drinking_at_rate, bool shell, bool limbs);
static NodeTemperatures node_temperatures_in_state(const Animal *animal, const StateLayout *layout, const f64 *state);

// The terms of the conditions for the posture (skin_balance.h ConditionsTerms).
static ConditionsTerms conditions_terms(const Animal *animal, const Conditions *conditions, const Posture *posture);
// terms: of these conditions and posture. skin_guess: start of the Eq. 6 solve for T_s (none:
// from the inner node).
static Fluxes fluxes(const Animal *animal, const BodyInputs *inputs, const Conditions *conditions,
                     const ConditionsTerms *terms, f64 time_since_contact_s, f64 temperature_core_C, f64 body_mass_kg,
                     const Posture *posture, bool with_time_constant, const SkinGuess *skin_guess,
                     const NodeTemperatures *node_temperatures);
// The shell and limbs at their steady state for this T_c.
static Fluxes fluxes_nodes_steady(const Animal *animal, const BodyInputs *inputs, const Conditions *conditions,
                                  const ConditionsTerms *terms, f64 time_since_contact_s, f64 temperature_core_C,
                                  f64 body_mass_kg, const Posture *posture, bool with_time_constant);
// The right-hand side of the integration. skin_guess: in, the start of the Eq. 6 solve; out,
// the T_s found, for the next evaluation.
static void body_derivatives(const Animal *animal, const BodyInputs *inputs, const StateLayout *layout,
                             const Conditions *conditions, const ConditionsTerms *terms, f64 time_since_contact_s,
                             const f64 *state, const Posture *posture, f64 *rates, SkinGuess *skin_guess);

// T_c at which dT_c/dt = 0 for fixed hydration, from a guess (NaN: the air temperature).
// Soil uptake at the given time since contact (infinite: equilibrium).
static Fluxes fluxes_at_steady_state(const Animal *animal, const BodyInputs *inputs, const Conditions *conditions,
                                     f64 hydration, f64 time_since_contact_s, const Posture *posture,
                                     f64 temperature_core_guess_C);
// T_c from Eq. 7 at steady state with a measured T_s (Tracy's Table 3).
static f64 core_from_skin(const Animal *animal, const Conditions *conditions, f64 temperature_skin_C, f64 hydration,
                          const Posture *posture);

#endif
