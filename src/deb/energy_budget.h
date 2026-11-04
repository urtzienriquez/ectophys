// The dynamic energy budget (DEB) models, the setting deb: the standard model ("std"; Kooijman
// 2010, chapter 2; Sousa et al. 2008), with an optional stomach and the ageing module
// (Kooijman 2010, chapter 6), and "romoli", the standard model with the metamorphosis of
// anuran tadpoles of Romoli et al. (2025) (below).
//
// State: reserve E (J), structural length L (cm, structure V = L^3), maturity E_H (J),
// reproduction buffer E_R (J), stomach E_s (J of food), ageing acceleration q, hazard
// rate h and survival S. All rates are at the reference temperature T_ref and every one
// is multiplied by the same temperature correction c_T(T) (below), so the model runs in
// physiological time, d tau = c_T(T(t)) dt: but for ageing, the state after an interval
// depends on the body temperature only through tau. Rates are per physiological day.
//
// With [E_m] = {p_Am} / v, g = [E_G] / (kappa [E_m]), L_m = kappa {p_Am} / [p_M],
// L_T = {p_T} / [p_M] and e = E / ([E_m] L^3). Kooijman (2010) prints most equations for
// densities, [E] = E / V and [p_*] = p_* / V; they are evaluated here for the amounts E
// and V = L^3, which the model integrates:
//   Eq. 2.3, as printed:  p_A = kappa_X p_X = {p_Am} f L^2,  f = X / (K + X)
//     evaluated: p_A = {p_Am} f L^2 while foraging (without stomach; 0 for the embryo),
//     with f = deb_f X / (X + K): deb_f multiplies the functional response (1 by default)
//   Eq. 2.12, as printed:  [p_C] = [E] ([E_G] v / L + [p_S]) / (kappa [E] + [E_G])
//     with Eq. 2.17, [p_S] = [p_M] + {p_T} / L;
//     evaluated: p_C = V [p_C] with [E] = E / L^3, multiplied through by L^3 so that it
//     is finite at L = 0 (the egg, where [E] is infinite):
//       p_C = E L^2 ([E_G] v + [p_M] L + {p_T}) / (kappa E + [E_G] L^3)
//           = E [E_m] v L^2 (g + (L + L_T) / L_m) / (E + g [E_m] L^3)
//   Eq. 2.17 times V:  p_S = [p_M] L^3 + {p_T} L^2
//   Eq. 2.19, as printed:  p_J = k_J E_H;  evaluated: p_J = k_J min(E_H, E_H^p) (the
//     maturity stays at E_H^p after puberty)
//   Eq. 2.6, as printed:  d[E]/dt = [p_A] - [p_C] - [E] r  (r = dV/dt / V);
//     evaluated for E = [E] V:  dE/dt = p_A - p_C
//   Eq. 2.21, as printed:  dV/dt = r V,  r = v (e / L - (1 + L_T / L) / L_m) / (e + g);
//     evaluated as the kappa rule it follows from:
//       dV/dt = (kappa p_C - p_S) / [E_G]   (dL/dt = dV/dt / (3 L^2))
//   Eq. 2.18, as printed:  dE_H/dt = p_R (E_H < E_H^p),  p_R = (1 - kappa) p_C - p_J;
//     evaluated as printed while E_H < E_H^p
//   after puberty (sections 2.5 and 2.7; Eq. 2.56 prints the rate of egg production,
//     R = kappa_R p_R / E_0): evaluated as a buffer, dE_R/dt = kappa_R p_R, emptied into
//     clutches of E_0 per egg (below); the overhead of reproduction, (1 - kappa_R) p_R,
//     is dissipated (only kappa_R of p_R becomes eggs in Eq. 2.56)
// Starvation (kappa p_C < p_S): structure stops growing and the deficit p_S - kappa p_C
// is paid from the reproduction buffer, or, when it is empty, by burning structure
// (dV/dt = -deficit / (mu_V M_V)); a maturity maintenance not covered after puberty is
// paid the same way. The animal dies of starvation when e < 0.1.
// Ageing, after birth, Eq. 6.2, as printed (r = (dV/dt) / V):
//   dq/dt = (q L^3 / L_m^3 s_G + h_a) e (v / L - r) - r q;  dh/dt = q - r h
// and the survival, dS/dt = -h S (section 6.1). Evaluated in real time with h_a c_T^2 and
// the other rates times c_T (as DEBtool), which in physiological time, with
// c the mean c_T of the step, is
//   dq/d tau = (q (L / L_m)^3 s_G + h_a c^2) e (v / L - r) - r q,
//   dh/d tau = q / c - r h,  dS/d tau = -h S / c
// (q in 1/d2 and h in 1/d of real time).
// Stomach (feeding = "stomach", after NicheMapR's gut model): while foraging the animal eats
// {p_Xm} f L^2 into a stomach of capacity [E_sm] L^3, which the gut processes at
// {p_Am} L^2 / kappa_X; then p_A = {p_Am} L^2 while the stomach holds food, and
// kappa_X times the food eaten when it is empty. Over a step the stomach is filled and
// emptied exactly (it is linear in time at fixed L).
// Reproduction (deb/reproduction.h): the breeding season and its cues, the batch buffer,
// the clutches or the live young, and the males' release of the buffer.
//
// deb = "romoli" (Romoli et al. 2025, Ecol. Model. 501: 110936, and its
// supplement): the standard model (p_S = [p_M] L^3 there; {p_T} is kept here) with two
// modules for anuran tadpoles.
// Metamorphosis climax (Gosner stage 42 to 46, E_H^GS42 = deb_E_Hc <= E_H < E_Hj): the
// tadpole does not feed (p_A = 0) and recycles structure into reserve so that the reserve
// density E / V stays constant (their Eqs. 1-4, evaluated as printed), with
// p_G = kappa p_C - p_S:
//   dE/dt = -p_C + kappa_V [E_G] p_L                                   (Eq. 1)
//   dV/dt = -p_L + p_G / [E_G]                                         (Eq. 2)
//   d(E/V)/dt = 0  ->  p_L = (E p_G / [E_G] + V p_C) / (E + [E_G] kappa_V V)  (Eqs. 3-4)
// (p_L in cm3/d; the supplement's table writes dE/dt = p_A - kappa_V p_L [E_G], which
// does not keep E / V constant: Eqs. 1-4 of the paper are used). Maturation and
// maintenance are those of the standard model.
// Temperature and kappa (their Eq. 6), from birth to the end of the climax (E_Hb <= E_H <
// E_Hj; the embryo and the frog have kappa), with T and T_ref in K, evaluated as printed
// with their kappa_Tref, the kappa at T_ref, = deb_kap:
//   kappa(T) = 1 / (1 + (1 - kappa) / kappa exp(-b_N (T_ref - T) / T_ref))
// and g = [E_G] / (kappa(T) [E_m]) and L_m = kappa(T) {p_Am} / [p_M] in p_C. The rates
// follow the Arrhenius correction c_T (their Eq. 5; T_AL = T_AH = 0 for it alone).
//
// Zoom (deb_zoom): the budget is that of the species zoomed by the
// covariation rules, {p_Am} and {p_Xm} times z, the maturity levels times z^3 and a given
// E_0 times z^4; the budget's parameters are the zoomed values.
//
// Temperature correction factor c_T, T in K. Kooijman (2010), as printed: the Arrhenius
// relation, Eq. 1.2,
//   k(T) = k_1 exp(T_A / T_1 - T_A / T)
// times the fraction of active enzyme outside T_L - T_H (Sharpe and DeMichele 1977), Eq. 1.3,
//   s(T) / s(T_1),  s(T) = (1 + exp(T_AL / T - T_AL / T_L) + exp(T_AH / T_H - T_AH / T))^-1
// evaluated as DEBtool's functions, with s' = 1 / s (so s(T) / s(T_ref) = s'(T_ref) / s'(T)):
//   tempcorr_old (DEBtool's former function):  c_T = exp(T_A / T_ref - T_A / T) s'(T_ref) / s'(T),
//                              s'(T) = 1 + exp(T_AL / T - T_AL / T_L) + exp(T_AH / T_H - T_AH / T)
//                              (Eqs. 1.2 and 1.3 as printed)
//   tempcorr (Lika and Kooijman 2019, used for the Add-my-Pet parameters; not in the
//                              book): the same with only the low term at or under T_ref and
//                              only the high term over it

#ifndef ECTOPHYS_DEB_ENERGY_BUDGET_H
#define ECTOPHYS_DEB_ENERGY_BUDGET_H

#include "../core/types.h"

#include <math.h>

#include "../core/options.h"
#include "mass_balance.h"
#include "reproduction.h"
#include "../io/parameters.h"

struct DebState
{
    f64 reserve_J;           // E
    f64 length_cm;           // L, structural length
    f64 maturity_J;          // E_H
    f64 reproduction_J;      // E_R
    f64 stomach_J;           // E_s
    f64 ageing_acceleration; // q (1/d2)
    f64 hazard_per_d;        // h (1/d)
    f64 survival;            // S
    f64 eggs;                // laid since the start
    f64 clutches;
    f64 reproduction_released_J; // released since the start (deb_reproduction continuous)
    bool starved;                // e fell below 0.1
    // reproduction (deb/reproduction.h): the breeding season (set by the first hour's update,
    // and the day a calendar start last opened it, 0 after that day),
    // the mean body temperature of its temperature cues, the batch buffer E_B and its lambda,
    // whether the batch exhausted the buffer in the last step, and a pregnancy: the litter's
    // energy (out of the buffers, carried by the mother), its number of young, and the reserve,
    // structural length and maturity of one of them
    bool in_season, season_set;
    s32 season_opened_day;
    f64 temperature_mean_C;
    f64 batch_J;
    f64 lambda;
    bool buffer_exhausted;
    bool pregnant;
    f64 litter_J;
    f64 litter_young;
    f64 young_reserve_J, young_length_cm, young_maturity_J;
};

// before the budget sets it: alive (survival 1), in season, lambda 1, no mean temperature yet
static DebState default_deb_state()
{
    DebState s = {};
    s.survival = 1.0;
    s.in_season = true;
    s.temperature_mean_C = NAN;
    s.lambda = 1.0;
    return s;
}

// What happened over a step (totals), or the rates at a moment (per physiological day).
struct DebStep
{
    f64 assimilation_J;         // p_A
    f64 food_eaten_J;           // into the stomach (or processed, without one)
    f64 mobilisation_J;         // p_C
    f64 somatic_maintenance_J;  // p_S
    f64 maturity_maintenance_J; // p_J
    f64 growth_J;               // [E_G] dV (when growing)
    f64 allocation_J;           // (1 - kappa) p_C - p_J, to maturation or the buffer
    f64 reserve_change_J;       // d(E + E_R)
    f64 structure_change_cm3;   // dV
    MassFluxes mass;            // food, faeces, minerals, heat
};

// Wet masses (g); reproduction: the reproduction and batch buffers
struct DebMasses
{
    f64 structure_g, reserve_g, reproduction_g, stomach_g, total_g;
};

// The scaled functional response at food density X: f = deb_f X / (X + deb_K) (Holling's
// type II; X infinite: f = deb_f), with the half-saturation coefficient of the animal.
static f64 functional_response(const Parameters *p, f64 food_density)
{
    return isinf(food_density) ? p->deb_f : p->deb_f * food_density / (food_density + p->deb_K);
}

// the option families of the energy budget, as those of core/options.h
#define DEB_MODEL_VALUES(X) X(DebModel, std) X(DebModel, romoli) // deb_model (the setting deb)
enum DebModel : u32
{
    DEB_MODEL_VALUES(OPTION_VALUE) DebModel_count
};
const char *const deb_model_names[] = {DEB_MODEL_VALUES(OPTION_NAME)};
#define AGEING_DEATH_VALUES(X) X(AgeingDeath, none) X(AgeingDeath, median) // deb_ageing_death
enum AgeingDeath : u32
{
    AGEING_DEATH_VALUES(OPTION_VALUE) AgeingDeath_count
};
const char *const ageing_death_names[] = {AGEING_DEATH_VALUES(OPTION_NAME)};
#define TEMPERATURE_CORRECTION_VALUES(X) X(TemperatureCorrection, tempcorr) X(TemperatureCorrection, tempcorr_old)
enum TemperatureCorrection : u32 // deb_c_T
{
    TEMPERATURE_CORRECTION_VALUES(OPTION_VALUE) TemperatureCorrection_count
};
const char *const temperature_correction_names[] = {TEMPERATURE_CORRECTION_VALUES(OPTION_NAME)};
#define DEB_START_VALUES(X) X(DebStart, egg) X(DebStart, birth) X(DebStart, puberty) X(DebStart, given) // deb_start
enum DebStart : u32
{
    DEB_START_VALUES(OPTION_VALUE) DebStart_count
};
const char *const deb_start_names[] = {DEB_START_VALUES(OPTION_NAME)};

// The batch's filling over a step of the integration: whether it fills (an adult in the
// season, not pregnant; reproduction.h), its lambda and the length of the step
// (physiological days).
struct BatchFilling
{
    bool on;
    f64 lambda, step_d;
};

// no batch being filled
const BatchFilling no_batch_filling = {false, 1.0, 0.0};

// kappa and the compound parameters that depend on it over a step, and whether it is the
// climax: those of the parameters for std; for romoli kappa(T) from birth to the end of the
// climax
struct Allocation
{
    f64 kappa, investment_ratio, length_max;
    bool climax;
};

// The energy budget of a species: its parameters and the constants that follow from them,
// built once (make_energy_budget()) and read by the functions below. The state is DebState.
struct EnergyBudget
{
    Parameters parameters; // zoomed (deb_zoom)
    // f of the constant food of the start states (birth, puberty) and of the egg reserve:
    // that of the food density deb_X
    f64 constant_food_f;
    MassBalance mass_balance;
    f64 reserve_density_max;  // [E_m]
    f64 investment_ratio;     // g
    f64 length_max;           // L_m
    f64 length_heating;       // L_T
    f64 egg_reserve_J;        // E_0
    bool tempcorr_old;        // deb_c_T = tempcorr_old
    AgeingDeath ageing_death; // deb_ageing_death
    DebModel model;           // the setting deb
    Allocation standard;      // kappa, g and L_m of the parameters
    ReproductionRules reproduction;
};

static EnergyBudget make_energy_budget(const Parameters *parameters);

static f64 temperature_correction(const EnergyBudget *budget, f64 temperature_C); // c_T
// the initial state of deb_start
static DebState initial_state(const EnergyBudget *budget);
// Advances the state by tau physiological days (d at T_ref), foraging or not at the scaled
// functional response f (food_f, functional_response()), at the mean temperature
// correction c (for ageing; tau over the real duration of the step) and the body
// temperature of the step (for kappa(T) of romoli); the batch fills, and a pregnancy
// begins and goes on, by the reproduction rules. Returns the totals over the step.
static DebStep advance(const EnergyBudget *budget, DebState *state, f64 tau_d, bool foraging, f64 correction,
                       f64 food_f, f64 temperature_C);
// The rates (per physiological day) at the state, foraging or not at f, at the body temperature.
static DebStep rates_at(const EnergyBudget *budget, const DebState *state, bool foraging, f64 food_f,
                        f64 temperature_C);
// Where and when the animal can spawn: a clutch, a birth or the males' release
// (reproduction.h). Returns whether it did.
static bool spawn(const EnergyBudget *budget, DebState *state);
static s32 life_stage_index(const EnergyBudget *budget, const DebState *state); // 0 embryo, 1 juvenile, 2 adult
static DebMasses masses(const EnergyBudget *budget, const DebState *state);

static bool has_batch(const EnergyBudget *b)
{
    return b->reproduction.batch == BatchRule_pecquerie;
}
static bool viviparous(const EnergyBudget *b)
{
    return b->reproduction.mode == ReproductionMode_viviparous;
}
static bool continuous_reproduction(const EnergyBudget *b)
{
    return b->reproduction.continuous;
}
// Death from ageing (deb_ageing_death = median): the survival probability S of Kooijman
// (2010, section 6.1; Eq. 6.2 and dS/dt = -h S, above) below 0.5, the median life span. The
// median is that of DEBtool (get_t50_s, "scaled median age at death": the age at which
// S - 0.5 = 0, theory in the comments on DEB3 section 6.1.1); evaluated as the death of the
// individual at the hour its S falls below 0.5.
static bool died_of_ageing(const EnergyBudget *b, const DebState *s)
{
    return b->ageing_death == AgeingDeath_median && s->survival < 0.5;
}
// A viviparous embryo (a run from an egg of a viviparous species) is carried by its mother:
// the body of the run is the mother's while the embryo develops at her temperature
static bool carried_by_mother(const EnergyBudget *b, const DebState *s)
{
    return viviparous(b) && life_stage_index(b, s) == 0;
}

#endif
