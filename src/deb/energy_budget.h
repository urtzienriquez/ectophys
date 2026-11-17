// Dynamic energy budget (DEB) models, setting deb: "std", the standard model (Kooijman 2010,
// ch. 2; Sousa et al. 2008) with optional stomach and ageing (ch. 6), and "romoli", the
// standard model with anuran metamorphosis (Romoli et al. 2025).
//
// State: reserve E (J), structural length L (cm, V = L^3), maturity E_H (J), reproduction
// buffer E_R (J), stomach E_s (J), ageing acceleration q, hazard h, survival S. Rates are at
// T_ref, all times c_T(T), per physiological day (d tau = c_T dt).
//
// [E_m] = {p_Am} / v, g = [E_G] / (kappa [E_m]), L_m = kappa {p_Am} / [p_M],
// L_T = {p_T} / [p_M], e = E / ([E_m] L^3). Kooijman prints densities; evaluated for E, V:
//   Eq. 2.3:  p_A = {p_Am} f L^2, f = deb_f X / (X + K); 0 for the embryo or not foraging
//   Eq. 2.12 with 2.17, printed [p_C] = [E] ([E_G] v / L + [p_S]) / (kappa [E] + [E_G]);
//     times L^3 (finite at L = 0):
//     p_C = E [E_m] v L^2 (g + (L + L_T) / L_m) / (E + g [E_m] L^3)
//   Eq. 2.17:  p_S = [p_M] L^3 + {p_T} L^2
//   Eq. 2.19:  p_J = k_J E_H, and k_J E_H^p after puberty (evaluated with E_H at least 0)
//   Eq. 2.6:   dE/dt = p_A - p_C
//   Eq. 2.21:  dV/dt = (kappa p_C - p_S) / [E_G]  (the kappa rule behind the printed r)
//   Eq. 2.18:  dE_H/dt = (1 - kappa) p_C - p_J  while E_H < E_H^p
//   after puberty (Eq. 2.56): dE_R/dt = kappa_R p_R, emptied in clutches of E_0 per egg
// Starvation (kappa p_C < p_S, or (1 - kappa) p_C < p_J): an adult pays the deficits from E_R, then from
// the batch buffer E_B, somatic maintenance first; somatic maintenance the buffers cannot pay is paid by
// burning structure (dV/dt = -deficit / (mu_V M_V)), maturity maintenance is not paid (Kooijman 2010,
// sections 2.5.3, 4.1.4); a juvenile burns structure, and its maturity falls; death when e < 0.1.
// Ageing, Eq. 6.2 (r = dV/dt / V), dS/dt = -h S (section 6.1), from fertilisation (q = h = 0, S = 1 at
// age 0, as the book after Eq. 6.2; from L = 1e-4 L_m, as DEBtool's get_tm, whose S_b is below 1):
//   dq/dt = (q L^3 / L_m^3 s_G + h_a) e (v / L - r) - r q;  dh/dt = q - r h
// with h_a c_T^2 and other rates times c_T (as DEBtool); in physiological time, c the mean c_T:
//   dq/d tau = (q (L / L_m)^3 s_G + h_a c^2) e (v / L - r) - r q,
//   dh/d tau = q / c - r h,  dS/d tau = -h S / c   (q in 1/d2, h in 1/d of real time)
// Stomach (feeding = stomach; Kooijman 2010, section 7.3.1, Eq. 7.66), in energy (E_s = mu_X M_s,
// [E_sm] = mu_X [M_sm], mu_X {J_XAm} = {p_Am} / kappa_X), as printed:
//   dM_s/dt = {J_XAm} V^(2/3) (f - M_s / ([M_sm] V))
// evaluated: it empties in proportion to its content, the food that leaves it is assimilated, and
// it is fed while foraging at the meal rate {p_Xm} f L^2:
//   dE_s/dt = {p_Xm} f L^2 - E_s / t_s,  t_s = [E_sm] L kappa_X / {p_Am},  p_A = kappa_X E_s / t_s
// at most up to its capacity [E_sm] L^3, where it takes in only what it empties (p_A = {p_Am} L^2).
// Animals that feed in meals eat faster than the mean maximum {p_Am} / kappa_X, which the mean
// ingestion keeps (section 7.3.1, "not the one during feeding"); the book gives no meal rate:
// {p_Xm} defaults to NicheMapR's 10 {p_Am} / kappa_X. With {p_Xm} = {p_Am} / kappa_X and constant
// food E_s tends to f [E_sm] L^3, where p_A = {p_Am} f L^2, as without a stomach. Exact over a step.
// Feeding in meals: it stops foraging when the stomach holds del_s1 of its capacity and starts again
// below del_s0 (the book's fractions of M_s* = f [M_sm] V, taken at f = 1: the f of the hour depends
// on the place, and in a place without food it is 0).
// NicheMapR's stomach (feeding = stomach_nichemapr), for comparisons with it: the same meal rate,
// capacity and satiation, but it empties at the full rate {p_Am} L^2 / kappa_X while it holds food,
// p_A = {p_Am} L^2 (and, empty, kappa_X times what is eaten). Exact over a step.
//
// romoli (Romoli et al. 2025, Ecol. Model. 501: 110936): {p_T} kept. Climax (deb_E_Hc <= E_H <
// E_Hj): p_A = 0, structure recycled so E / V is constant, p_G = kappa p_C - p_S (Eqs. 1-4):
//   dE/dt = -p_C + kappa_V [E_G] p_L,  dV/dt = -p_L + p_G / [E_G]
//   p_L = (E p_G / [E_G] + V p_C) / (E + [E_G] kappa_V V)   (cm3/d)
// (the supplement's dE/dt = p_A - kappa_V p_L [E_G] does not keep E / V constant).
// Eq. 6, for E_Hb <= E_H < E_Hj, T in K, kappa = deb_kap at T_ref:
//   kappa(T) = 1 / (1 + (1 - kappa) / kappa exp(-b_N (T_ref - T) / T_ref))
// used in g and L_m; c_T is their Eq. 5 (T_AL = T_AH = 0).
//
// Zoom (deb_zoom; Kooijman 2010, section 8.2): {p_Am}, {p_Xm} and K times z (K in
// functional_response), maturity levels times z^3, a given E_0 times z^4; [E_sm] is intensive (the
// stomach's capacity is proportional to the body volume, section 7.3.1).
//
// c_T, T in K (Kooijman 2010, Eqs. 1.2-1.3; Sharpe and DeMichele 1977), s' = 1 / s:
//   tempcorr_old: c_T = exp(T_A / T_ref - T_A / T) s'(T_ref) / s'(T),
//                 s'(T) = 1 + exp(T_AL / T - T_AL / T_L) + exp(T_AH / T_H - T_AH / T)
//   tempcorr (Lika and Kooijman 2019, Add-my-Pet): the same with only the low term at or
//                 below T_ref and only the high term above it

#ifndef ECTOPHYS_DEB_ENERGY_BUDGET_H
#define ECTOPHYS_DEB_ENERGY_BUDGET_H

#include "../base/types.h"

#include <math.h>

#include "mass_balance.h"
#include "reproduction.h"
#include "../parameters/options.h" // IWYU pragma: keep (OPTION_VALUE, OPTION_NAME)
#include "../parameters/parameters.h"

struct DebState
{
    f64 reserve_J;           // E
    f64 length_cm;           // L, structural length
    f64 maturity_J;          // E_H
    f64 maturity_reached_J;  // the highest E_H so far: a stage or phase passed is not left
    f64 reproduction_J;      // E_R
    f64 stomach_J;           // E_s
    f64 ageing_acceleration; // q (1/d2)
    f64 hazard_per_d;        // h (1/d)
    f64 survival;            // S
    f64 eggs_laid;           // laid since the start
    f64 clutches_laid;
    f64 clutches_at_season_open; // clutches_laid when the season last opened
    f64 reproduction_released_J; // released since the start (deb_reproduction continuous)
    bool starved;                // e fell below 0.1
    bool satiated;               // the stomach: not foraging until it holds less than del_s0 of its capacity
    // reproduction.h: season (season_opened_day: the day a calendar start opened it, else 0),
    // mean body temperature of the cues, batch buffer E_B, pregnancy (litter energy, number of
    // young, and one young's E, L, E_H)
    bool in_season, season_initialised;
    s32 season_opened_day;
    f64 temperature_mean_C;
    f64 batch_J;
    f64 season_fraction; // lambda, the fraction of the year in the breeding season (deb_lambda)
    bool buffer_exhausted;
    bool pregnant;
    f64 litter_J;
    f64 litter_young;
    f64 young_reserve_J, young_length_cm, young_maturity_J;
};

static DebState default_deb_state()
{
    DebState state = {}; // the season is set at its first update, its fraction by initial_deb_state
    state.survival = 1.0;
    return state;
}

// The flows of the energy budget: in J over a step (advance_energy_budget), or in J per physiological day at a
// moment (deb_flows_per_day).
struct DebFlows
{
    f64 assimilation_J;         // p_A
    f64 food_eaten_J;           // into the stomach (or processed, without one)
    f64 mobilisation_J;         // p_C
    f64 somatic_maintenance_J;  // p_S
    f64 maturity_maintenance_J; // p_J
    f64 growth_J;               // [E_G] dV (when growing)
    f64 allocation_J;           // (1 - kappa) p_C - p_J, to maturation or the buffer
    f64 recycling_J;            // romoli climax: kappa_V [E_G] p_L, structure recycled into the reserve
    f64 reserve_change_J;       // d(E + E_R + E_B), and over a step the litter's
    f64 structure_change_cm3;   // dV
    MassFluxes mass;            // food, faeces, minerals, heat
};

// Wet masses (g); reproduction: the reproduction and batch buffers and a litter carried
struct DebMasses
{
    f64 structure_g, reserve_g, reproduction_g, stomach_g, total_g;
};

// f = deb_f X / (X + z K) (Holling type II); K of the parameters (each stage and period its own) times
// the zoom factor z, as {p_Am} (Kooijman 2010, section 8.2: K = {J_XAm} / {F_m})
static f64 functional_response(const Parameters *pars, f64 food_density)
{
    return isinf(food_density) ? pars->deb_f
                               : pars->deb_f * food_density / (food_density + pars->deb_zoom * pars->deb_K);
}

// The batch filling over a step (reproduction.h).
struct BatchFilling
{
    bool on;
    f64 season_fraction; // read only when on
};

const BatchFilling no_batch_filling = {}; // off

// kappa, g and L_m over a step (romoli: kappa(T) from birth to the end of the climax)
struct AllocationRule
{
    f64 kappa, investment_ratio, length_max_cm;
    bool climax;
};

// A species' parameters and derived constants, built once by make_energy_budget().
struct EnergyBudget
{
    Parameters parameters; // zoomed (deb_zoom)
    // f at deb_X: for the start states and the egg reserve
    f64 constant_food_f;
    MassBalance mass_balance;
    f64 reserve_density_max;  // [E_m]
    f64 length_heating_cm;    // L_T
    f64 egg_reserve_J;        // E_0
    bool tempcorr_old;        // deb_c_T = tempcorr_old
    AgeingDeath ageing_death; // deb_ageing_death
    DebStart start;           // deb_start
    DebModel model;           // the setting deb (not none: with a budget)
    Feeding feeding;          // the setting feeding
    AllocationRule standard;  // kappa, g and L_m of the parameters
    ReproductionRules reproduction;
};
// kappa, g and L_m at a maturity and a temperature (romoli: kappa(T), and the climax, which does not feed)
static AllocationRule make_allocation_rule(const EnergyBudget *budget, f64 maturity_J, f64 temperature_C);

static f64 temperature_correction(const EnergyBudget *budget, f64 temperature_C);
// Rates per physiological day.
static DebFlows deb_flows_per_day(const EnergyBudget *budget, const DebState *state, bool foraging, f64 food_f,
                                  f64 temperature_C);
// A step of the budget as a run takes it (every run mode): the breeding season of its hours and the
// budget over tau_d physiological days at the body temperature temperature_C, then a clutch
// laid (viviparous: the young born) if it can spawn (the caller's test: its place and
// temperature).
static DebFlows advance_budget_step(const EnergyBudget *budget, DebState *state, f64 day_of_year, f64 temperature_C,
                                    f64 hours, f64 tau_d, bool foraging, f64 correction, f64 food_f, bool can_spawn);
// A clutch, a birth or the males' release (reproduction.h). Returns whether it happened.
static bool spawn(const EnergyBudget *budget, DebState *state);
// the stage of the energy budget by maturity (Stage, animal/life_cycle.h, adds the larva)
enum BudgetPhase : u32
{
    BudgetPhase_embryo,
    BudgetPhase_juvenile,
    BudgetPhase_adult,
    BudgetPhase_count
};
// It feeds: born, and not in the climax of a metamorphosis (romoli).
static bool feeds(BudgetPhase stage, const AllocationRule *rule)
{
    return stage >= BudgetPhase_juvenile && !rule->climax;
}
// the maturity that sets the stage and phase: E_H may fall (maturity maintenance above the
// allocation), but birth, metamorphosis and puberty are not undone
static f64 stage_maturity(const DebState *state)
{
    return maximum(state->maturity_J, state->maturity_reached_J);
}
static BudgetPhase budget_phase(const EnergyBudget *budget, const DebState *state);
static DebMasses deb_masses(const EnergyBudget *budget, const DebState *state);

static bool has_batch(const EnergyBudget *budget)
{
    return budget->reproduction.batch == BatchRule_pecquerie;
}
static bool is_viviparous(const EnergyBudget *budget)
{
    return budget->reproduction.mode == ReproductionMode_viviparous;
}
static bool reproduces_continuously(const EnergyBudget *budget)
{
    return budget->reproduction.continuous;
}
// Why the budget stops a run now: "starvation", "ageing", or 0 (it goes on, or there is no budget).
static const char *budget_stop_reason(const EnergyBudget *budget, const DebState *state)
{
    if (!budget)
    {
        return 0;
    }
    // deb_ageing_death = median: dies when S < 0.5, the median life span (DEBtool get_t50_s; Kooijman
    // 2010, section 6.1)
    const bool aged = budget->ageing_death == AgeingDeath_median && state->survival < 0.5;
    return state->starved ? "starvation" : aged ? "ageing" : 0;
}
// With a stomach, between meals (DebState satiated): a satiated animal does not forage.
static bool is_satiated(const EnergyBudget *budget, const DebState *state)
{
    return budget && budget->feeding != Feeding_direct && state->satiated;
}
// A viviparous embryo develops in its mother, at her body temperature.
static bool carried_by_mother(const EnergyBudget *budget, const DebState *state)
{
    return is_viviparous(budget) && budget_phase(budget, state) == BudgetPhase_embryo;
}

// The budget of a run, in *energy_budget: its address, or 0 without the DEB model (or when its
// parameters fail). The state starts as the budget's (or as the default one, without it).
static EnergyBudget *set_up_budget(const Parameters *pars, const ModelOptions *opts, EnergyBudget *energy_budget,
                                   DebState *state);
// (g) The budget's wet mass, or for a carried embryo the mother's (pars->standard_mass_g).
static f64 body_standard_mass_g(const Parameters *pars, const EnergyBudget *budget, const DebState *state);
// Whether the animal is an egg (an oviparous embryo), which stays at its usual place.
static bool egg_stays_put(const EnergyBudget *budget, const DebState *state);
// The flows of an interval added to those of the intervals before (the outputs' totals).
static void add_deb_flows(DebFlows *sum, const DebFlows *add);
// e = E / ([E_m] L^3), the scaled reserve density.
static f64 scaled_reserve_density(const EnergyBudget *budget, f64 reserve_J, f64 length_cm);

// E / mu w / d rho_w (g): energy of reserve or food as a wet volume at water density.
static f64 wet_mass_g(f64 energy_J, f64 potential_J_mol, f64 molar_mass, f64 dry_fraction);

#endif
