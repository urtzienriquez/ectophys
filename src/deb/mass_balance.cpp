#include "mass_balance.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <math.h>
#include <string.h>

struct Composition
{
    f64 n[4];
};
static Composition composition(const Numbers *indices, const char *name)
{
    Composition result = {}; // zero stub, usable by the mass balance
    if (indices->count != 4)
    {
        fail("%s needs 4 values: the indices of C, H, O and N", name);
        return result;
    }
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

// w = 12 n_C + 1 n_H + 16 n_O + 14 n_N (g/C-mol)
static f64 molar_mass(const Composition *compound)
{
    return 12.0 * compound->n[0] + 1.0 * compound->n[1] + 16.0 * compound->n[2] + 14.0 * compound->n[3];
}

// Gauss-Jordan elimination with partial pivoting
static void invert(const f64 a[4][4], f64 inverse[4][4])
{
    f64 m[4][8];
    for (u64 i = 0; i < 4; ++i)
    {
        for (u64 j = 0; j < 4; ++j)
        {
            m[i][j] = a[i][j];
            m[i][j + 4] = i == j ? 1.0 : 0.0;
        }
    }
    for (u64 column = 0; column < 4; ++column)
    {
        s32 pivot = column;
        for (u64 i = column + 1; i < 4; ++i)
        {
            if (fabs(m[i][column]) > fabs(m[pivot][column]))
            {
                pivot = i;
            }
        }
        if (fabs(m[pivot][column]) < 1.0e-12)
        {
            fail("deb_n_N: the mineral composition matrix is singular");
            return;
        }
        for (u64 j = 0; j < 8; ++j)
        {
            swap(&m[column][j], &m[pivot][j]);
        }
        const f64 scale = m[column][column];
        for (u64 j = 0; j < 8; ++j)
        {
            m[column][j] /= scale;
        }
        for (u64 i = 0; i < 4; ++i)
        {
            if (i == column)
            {
                continue;
            }
            const f64 factor = m[i][column];
            for (u64 j = 0; j < 8; ++j)
            {
                m[i][j] -= factor * m[column][j];
            }
        }
    }
    for (u64 i = 0; i < 4; ++i)
    {
        for (u64 j = 0; j < 4; ++j)
        {
            inverse[i][j] = m[i][j + 4];
        }
    }
}

static bool is_waste(const Composition *waste, f64 c, f64 h, f64 o, f64 n)
{
    return fabs(waste->n[0] - c) < 1e-9 && fabs(waste->n[1] - h) < 1e-9 && fabs(waste->n[2] - o) < 1e-9 &&
           fabs(waste->n[3] - n) < 1e-9;
}

static MassBalance make_mass_balance(const Parameters *pars)
{
    MassBalance balance = {};
    Composition food = composition(&pars->deb_n_X, "deb_n_X");
    Composition structure = composition(&pars->deb_n_V, "deb_n_V");
    Composition reserve = composition(&pars->deb_n_E, "deb_n_E");
    Composition faeces = composition(&pars->deb_n_P, "deb_n_P");
    const Composition waste = composition(&pars->deb_n_N, "deb_n_N");
    if (pars->deb_hydrogen_from_potential)
    {
        hydrogen_from_potential(&food, pars->deb_mu_X);
        hydrogen_from_potential(&structure, pars->deb_mu_V);
        hydrogen_from_potential(&reserve, pars->deb_mu_E);
        hydrogen_from_potential(&faeces, pars->deb_mu_P);
    }
    balance.molar_mass_food = molar_mass(&food);
    balance.molar_mass_structure = molar_mass(&structure);
    balance.molar_mass_reserve = molar_mass(&reserve);
    balance.molar_mass_faeces = molar_mass(&faeces);
    balance.molar_mass_nitrogen_waste = molar_mass(&waste);
    balance.structure_mol_cm3 = pars->deb_d_V / balance.molar_mass_structure;
    balance.structure_energy_J_cm3 = pars->deb_mu_V * balance.structure_mol_cm3;

    balance.potential_food_J_mol = pars->deb_mu_X;
    balance.potential_reserve_J_mol = pars->deb_mu_E;
    balance.kappa_food = pars->deb_kap_X;
    balance.faeces_yield = pars->deb_kap_P * pars->deb_mu_X / pars->deb_mu_P; // y_PX

    // n_O: columns X, V, E, P; n_M: columns CO2, H2O, O2, N-waste (rows C, H, O, N)
    f64 organic[4][4] = {}, mineral_inverse[4][4] = {}; // zero after a singular matrix
    const Composition *organics[4] = {&food, &structure, &reserve, &faeces};
    for (u64 i = 0; i < 4; ++i)
    {
        for (u64 j = 0; j < 4; ++j)
        {
            organic[i][j] = organics[j]->n[i];
        }
    }
    const f64 minerals[4][4] = {{1.0, 0.0, 0.0, waste.n[0]},
                                {0.0, 2.0, 0.0, waste.n[1]},
                                {2.0, 1.0, 2.0, waste.n[2]},
                                {0.0, 0.0, 0.0, waste.n[3]}};
    invert(minerals, mineral_inverse);
    for (u64 i = 0; i < 4; ++i)
    {
        for (u64 j = 0; j < 4; ++j)
        {
            f64 sum = 0.0;
            for (u64 k = 0; k < 4; ++k)
            {
                sum += mineral_inverse[i][k] * organic[k][j];
            }
            balance.mineral_from_organic[i][j] = -sum;
        }
    }
    for (u64 j = 0; j < 4; ++j)
    {
        balance.enthalpy_organic[j] = enthalpy(organics[j]);
    }
    // h_N: given, or of the waste of DEBtool get_N_waste (enthalpies as NicheMapR)
    balance.enthalpy_nitrogen_waste = pars->deb_h_N;
    if (balance.enthalpy_nitrogen_waste <= 0.0)
    {
        if (is_waste(&waste, 0.0, 3.0, 0.0, 1.0))
        {
            balance.enthalpy_nitrogen_waste = 382805.0; // ammonia, NH3
        }
        else if (is_waste(&waste, 1.0, 4.0, 1.0, 2.0))
        {
            balance.enthalpy_nitrogen_waste = 631890.0; // urea, CH4ON2
        }
        else if (is_waste(&waste, 1.0, 0.8, 0.6, 0.8))
        {
            balance.enthalpy_nitrogen_waste = 384238.0; // uric acid, C5H4O3N4, per C-mol
        }
        else
        {
            fail("deb_h_N must be given for a nitrogenous waste other than ammonia (0, 3, 0, 1), "
                 "urea (1, 4, 1, 2) or uric acid (1, 0.8, 0.6, 0.8)");
            return {};
        }
    }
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
