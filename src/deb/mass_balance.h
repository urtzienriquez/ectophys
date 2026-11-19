// Mass and heat balance of the standard DEB model (Kooijman 2010, chapter 4); fluxes in C-mol,
// produced > 0, used < 0. Science in docs/processes.md.

#ifndef ECTOPHYS_DEB_MASS_BALANCE_H
#define ECTOPHYS_DEB_MASS_BALANCE_H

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

// Gases in ml at 0 C and 101.325 kPa (oxygen consumed, carbon dioxide produced); masses in g.
struct MassAmounts
{
    f64 oxygen_ml, carbon_dioxide_ml;
    f64 food_dry_g, faeces_dry_g, nitrogen_waste_dry_g;
    f64 water_metabolic_g;
};
static MassAmounts mass_amounts(const MassBalance *balance, const MassFluxes *fluxes);

#endif
