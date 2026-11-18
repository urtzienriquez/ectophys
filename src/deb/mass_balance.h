// Mass and heat balance of the standard DEB model (Kooijman 2010, chapter 4).
//
// Organic fluxes (C-mol; produced > 0, used < 0), section 4.3.1, with the Add-my-Pet
// efficiencies eta_XA = 1 / (kappa_X mu_X) and y_PX = kappa_P mu_X / mu_P:
//   J_X = -p_A / (kappa_X mu_X),  J_P = y_PX (-J_X),  J_E = (dE + dE_R) / mu_E,  J_V = M_V dV
// Minerals (CO2, H2O, O2, N-waste), Eq. 4.35:  J_M = -n_M^-1 n_O J_O  (rows C, H, O, N)
// Heat, Eq. 4.77, 0 = p_T+ + h_M^T J_M + h_O^T J_O; in the combustion frame (h of CO2, H2O, O2
// zero):  p_T+ = -sum(h_O J_O) - h_N J_N,
//   h = 10^5 (4.3284 n_C + 1.0994 n_H - 2.0915 n_O - 0.1510 n_N) J/C-mol (as NicheMapR)
// deb_hydrogen_from_potential (NicheMapR stoich_mode 0) first sets
//   n_H = (mu / 10^5 - 4.3842 n_C + 1.8176 n_O - 0.0593 n_N) / 0.9823

#ifndef ECTOPHYS_DEB_MASS_BALANCE_H
#define ECTOPHYS_DEB_MASS_BALANCE_H

#include "../base/types.h"

#include "../numerics/linear_algebra.h"
#include "../parameters/parameters.h"
#include "../physics/constants.h"

struct MassFluxes
{
    f64 food_mol;           // J_X (< 0: food used)
    f64 structure_mol;      // J_V
    f64 reserve_mol;        // J_E
    f64 faeces_mol;         // J_P
    f64 carbon_dioxide_mol; // J_C
    f64 water_mol;          // J_H, metabolic water
    f64 oxygen_mol;         // J_O (< 0: oxygen used)
    f64 nitrogen_waste_mol; // J_N
    f64 heat_J;
};

struct MassBalance
{
    // molar masses (g/C-mol)
    f64 molar_mass_food, molar_mass_reserve, molar_mass_faeces;
    f64 molar_mass_nitrogen_waste;
    f64 structure_mol_cm3;      // M_V
    f64 structure_energy_J_cm3; // mu_V M_V, released by burning structure
    f64 potential_food_J_mol, potential_reserve_J_mol, kappa_food, faeces_yield;
    f64 mineral_from_organic[4][4]; // -n_M^-1 n_O
    f64 enthalpy_organic[4];        // h of X, V, E, P
    f64 enthalpy_nitrogen_waste;
};
// h_N of ammonia, urea or uric acid (DEBtool get_N_waste; J/C-mol), 0 for another waste.
static f64 nitrogen_waste_enthalpy(const F64Array *n_N);
static MassBalance make_mass_balance(const Parameters *pars);
// Fluxes over an interval (or rates, with all inputs per unit time).
static MassFluxes mass_fluxes(const MassBalance *balance, f64 assimilated_J, f64 reserve_change_J,
                              f64 structure_change_cm3);

// The fluxes in the units of the body, over the same time: the gases in ml at 0 C and 101.325 kPa
// (oxygen consumed, carbon dioxide produced), the dry masses (g) of the food processed, the
// faeces and the nitrogenous waste, and the metabolic water (g).
struct MassAmounts
{
    f64 oxygen_ml, carbon_dioxide_ml;
    f64 food_dry_g, faeces_dry_g, nitrogen_waste_dry_g;
    f64 water_metabolic_g;
};
static MassAmounts mass_amounts(const MassBalance *balance, const MassFluxes *fluxes);

#endif
