#include "mass_balance.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <math.h>
#include <string.h>

struct Composition
{
    f64 n[4];
};
static Composition composition(const F64Array *indices) // 4 values (prepare_parameters)
{
    Composition result = {};
    memcpy(result.n, indices->values, sizeof(result.n));
    return result;
}

// n_H from mu (NicheMapR stoich_mode 0; mass_balance.h)
static void hydrogen_from_potential(Composition *compound, f64 potential_J_mol)
{
    compound->n[1] =
        (potential_J_mol / 1.0e5 - 4.3842 * compound->n[0] + 1.8176 * compound->n[2] - 0.0593 * compound->n[3]) /
        0.9823;
}

// h = 10^5 (4.3284 n_C + 1.0994 n_H - 2.0915 n_O - 0.1510 n_N) J/C-mol (combustion frame)
static f64 enthalpy(const Composition *compound)
{
    return 1.0e5 *
           (4.3284 * compound->n[0] + 1.0994 * compound->n[1] - 2.0915 * compound->n[2] - 0.1510 * compound->n[3]);
}

// w = 12 n_C + 1 n_H + 16 n_O + 14 n_N (g/C-mol): the whole numbers of DEBtool (and of NicheMapR),
// part of the Add-my-Pet formulation, not IUPAC's atomic weights
static f64 molar_mass(const Composition *compound)
{
    return 12.0 * compound->n[0] + 1.0 * compound->n[1] + 16.0 * compound->n[2] + 14.0 * compound->n[3];
}

static bool is_waste(const Composition *waste, f64 c, f64 h, f64 o, f64 n)
{
    return fabs(waste->n[0] - c) < 1e-9 && fabs(waste->n[1] - h) < 1e-9 && fabs(waste->n[2] - o) < 1e-9 &&
           fabs(waste->n[3] - n) < 1e-9;
}

// (enthalpies as NicheMapR; another waste needs deb_h_N: prepare_parameters)
static f64 nitrogen_waste_enthalpy(const F64Array *n_N)
{
    const Composition waste = composition(n_N);
    if (is_waste(&waste, 0.0, 3.0, 0.0, 1.0))
    {
        return 382805.0; // ammonia, NH3
    }
    if (is_waste(&waste, 1.0, 4.0, 1.0, 2.0))
    {
        return 631890.0; // urea, CH4ON2
    }
    if (is_waste(&waste, 1.0, 0.8, 0.6, 0.8))
    {
        return 384238.0; // uric acid, C5H4O3N4, per C-mol
    }
    return 0.0;
}

static MassBalance make_mass_balance(const Parameters *pars)
{
    MassBalance balance = {};
    Composition food = composition(&pars->deb_n_X);
    Composition structure = composition(&pars->deb_n_V);
    Composition reserve = composition(&pars->deb_n_E);
    Composition faeces = composition(&pars->deb_n_P);
    const Composition waste = composition(&pars->deb_n_N);
    if (pars->deb_hydrogen_from_potential)
    {
        hydrogen_from_potential(&food, pars->deb_mu_X);
        hydrogen_from_potential(&structure, pars->deb_mu_V);
        hydrogen_from_potential(&reserve, pars->deb_mu_E);
        hydrogen_from_potential(&faeces, pars->deb_mu_P);
    }
    balance.molar_mass_food = molar_mass(&food);
    const f64 molar_mass_structure = molar_mass(&structure);
    balance.molar_mass_reserve = molar_mass(&reserve);
    balance.molar_mass_faeces = molar_mass(&faeces);
    balance.molar_mass_nitrogen_waste = molar_mass(&waste);
    balance.structure_mol_cm3 = pars->deb_d_V / molar_mass_structure;
    balance.structure_energy_J_cm3 = pars->deb_mu_V * balance.structure_mol_cm3;

    balance.potential_food_J_mol = pars->deb_mu_X;
    balance.potential_reserve_J_mol = pars->deb_mu_E;
    balance.kappa_food = pars->deb_kap_X;
    balance.faeces_yield = pars->deb_kap_P * pars->deb_mu_X / pars->deb_mu_P; // y_PX

    // Eq. 4.35: -n_M^-1 n_O, solved column by column: n_O columns X, V, E, P; n_M columns CO2, H2O,
    // O2, N-waste (rows C, H, O, N), not singular (prepare_parameters: its determinant is 4 n_N)
    const Composition *organics[4] = {&food, &structure, &reserve, &faeces};
    const f64 minerals[4 * 4] = {1.0, 0.0, 0.0, waste.n[0], //
                                 0.0, 2.0, 0.0, waste.n[1], //
                                 2.0, 1.0, 2.0, waste.n[2], //
                                 0.0, 0.0, 0.0, waste.n[3]};
    LuFactors mineral_factors = {};
    lu_factorise(&mineral_factors, minerals, 4);
    for (u64 j = 0; j < 4; ++j)
    {
        f64 column[4];
        memcpy(column, organics[j]->n, sizeof(column));
        lu_solve(&mineral_factors, column);
        for (u64 i = 0; i < 4; ++i)
        {
            balance.mineral_from_organic[i][j] = -column[i];
        }
    }
    for (u64 j = 0; j < 4; ++j)
    {
        balance.enthalpy_organic[j] = enthalpy(organics[j]);
    }
    // h_N: given, or that of the waste
    balance.enthalpy_nitrogen_waste = pars->deb_h_N > 0.0 ? pars->deb_h_N : nitrogen_waste_enthalpy(&pars->deb_n_N);
    return balance;
}

static MassFluxes mass_fluxes(const MassBalance *balance, f64 assimilated_J, f64 reserve_change_J,
                              f64 structure_change_cm3)
{
    MassFluxes result = {};
    result.food_mol = -assimilated_J / (balance->kappa_food * balance->potential_food_J_mol);
    result.faeces_mol = -balance->faeces_yield * result.food_mol;
    result.reserve_mol = reserve_change_J / balance->potential_reserve_J_mol;
    result.structure_mol = balance->structure_mol_cm3 * structure_change_cm3;
    const f64 organic[4] = {result.food_mol, result.structure_mol, result.reserve_mol, result.faeces_mol};
    // Eq. 4.35: J_M = -n_M^-1 n_O J_O
    f64 mineral[4];
    for (u64 i = 0; i < 4; ++i)
    {
        mineral[i] = 0.0;
        for (u64 j = 0; j < 4; ++j)
        {
            mineral[i] += balance->mineral_from_organic[i][j] * organic[j];
        }
    }
    result.carbon_dioxide_mol = mineral[0];
    result.water_mol = mineral[1];
    result.oxygen_mol = mineral[2];
    result.nitrogen_waste_mol = mineral[3];
    // Eq. 4.77 in the combustion frame: heat = -sum(h_O J_O) - h_N J_N
    f64 heat = -balance->enthalpy_nitrogen_waste * result.nitrogen_waste_mol;
    for (u64 j = 0; j < 4; ++j)
    {
        heat -= balance->enthalpy_organic[j] * organic[j];
    }
    result.heat_J = heat;
    return result;
}

static MassAmounts mass_amounts(const MassBalance *balance, const MassFluxes *fluxes)
{
    MassAmounts amounts = {};
    amounts.oxygen_ml = -fluxes->oxygen_mol * millilitres_per_mol_gas;
    amounts.carbon_dioxide_ml = fluxes->carbon_dioxide_mol * millilitres_per_mol_gas;
    amounts.food_dry_g = -fluxes->food_mol * balance->molar_mass_food;
    amounts.faeces_dry_g = fluxes->faeces_mol * balance->molar_mass_faeces;
    amounts.nitrogen_waste_dry_g = fluxes->nitrogen_waste_mol * balance->molar_mass_nitrogen_waste;
    amounts.water_metabolic_g = fluxes->water_mol * molar_mass_water / kilograms_per_gram;
    return amounts;
}
