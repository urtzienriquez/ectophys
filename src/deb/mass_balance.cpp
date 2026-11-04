#include "mass_balance.h"
#include "../core/types.h"
#include "../core/errors.h"

#include <math.h>
#include <string>
#include <vector>

// C, H, O, N indices of a compound, checked
static std::vector<f64> composition(const std::vector<f64> *indices, const char *name)
{
    if (indices->size() != 4)
    {
        fail("%s needs 4 values: the indices of C, H, O and N", name);
        return std::vector<f64>(4, 0.0); // the zero stub, which the mass balance can use
    }
    return *indices;
}

// n_H from the chemical potential (as NicheMapR's DEB functions with stoich_mode 0):
//   n_H = (mu / 10^5 - 4.3842 n_C + 1.8176 n_O - 0.0593 n_N) / 0.9823
static void hydrogen_from_potential(std::vector<f64> *n, f64 potential_J_mol)
{
    (*n)[1] = (potential_J_mol / 1.0e5 - 4.3842 * (*n)[0] + 1.8176 * (*n)[2] - 0.0593 * (*n)[3]) / 0.9823;
}

// enthalpy of an organic compound, h = 10^5 (4.3284 n_C + 1.0994 n_H - 2.0915 n_O
// - 0.1510 n_N) J/C-mol (combustion frame of reference)
static f64 enthalpy(const std::vector<f64> *n)
{
    return 1.0e5 * (4.3284 * (*n)[0] + 1.0994 * (*n)[1] - 2.0915 * (*n)[2] - 0.1510 * (*n)[3]);
}

// molar mass, w = 12 n_C + 1 n_H + 16 n_O + 14 n_N (g/C-mol)
static f64 molar_mass(const std::vector<f64> *n)
{
    return 12.0 * (*n)[0] + 1.0 * (*n)[1] + 16.0 * (*n)[2] + 14.0 * (*n)[3];
}

// inverse of a 4 x 4 matrix by Gauss-Jordan elimination with partial pivoting
static void invert(const f64 a[4][4], f64 inverse[4][4])
{
    f64 m[4][8];
    for (s32 i = 0; i < 4; ++i)
    {
        for (s32 j = 0; j < 4; ++j)
        {
            m[i][j] = a[i][j];
            m[i][j + 4] = i == j ? 1.0 : 0.0;
        }
    }
    for (s32 column = 0; column < 4; ++column)
    {
        s32 pivot = column;
        for (s32 i = column + 1; i < 4; ++i)
        {
            if (fabs(m[i][column]) > fabs(m[pivot][column]))
                pivot = i;
        }
        if (fabs(m[pivot][column]) < 1.0e-12)
        {
            fail("deb_n_N: the mineral composition matrix is singular");
            return;
        }
        for (s32 j = 0; j < 8; ++j)
            swap(&m[column][j], &m[pivot][j]);
        const f64 scale = m[column][column];
        for (s32 j = 0; j < 8; ++j)
            m[column][j] /= scale;
        for (s32 i = 0; i < 4; ++i)
        {
            if (i == column)
                continue;
            const f64 factor = m[i][column];
            for (s32 j = 0; j < 8; ++j)
                m[i][j] -= factor * m[column][j];
        }
    }
    for (s32 i = 0; i < 4; ++i)
    {
        for (s32 j = 0; j < 4; ++j)
            inverse[i][j] = m[i][j + 4];
    }
}

// whether the composition of the nitrogenous waste (C, H, O, N) is the one given
static bool is_waste(const std::vector<f64> *waste, f64 c, f64 h, f64 o, f64 n)
{
    return fabs((*waste)[0] - c) < 1e-9 && fabs((*waste)[1] - h) < 1e-9 && fabs((*waste)[2] - o) < 1e-9 &&
           fabs((*waste)[3] - n) < 1e-9;
}

static MassBalance make_mass_balance(const Parameters *p)
{
    MassBalance b = {};
    std::vector<f64> food = composition(&p->deb_n_X, "deb_n_X");
    std::vector<f64> structure = composition(&p->deb_n_V, "deb_n_V");
    std::vector<f64> reserve = composition(&p->deb_n_E, "deb_n_E");
    std::vector<f64> faeces = composition(&p->deb_n_P, "deb_n_P");
    const std::vector<f64> waste = composition(&p->deb_n_N, "deb_n_N");
    if (p->deb_hydrogen_from_potential)
    {
        hydrogen_from_potential(&food, p->deb_mu_X);
        hydrogen_from_potential(&structure, p->deb_mu_V);
        hydrogen_from_potential(&reserve, p->deb_mu_E);
        hydrogen_from_potential(&faeces, p->deb_mu_P);
    }
    b.molar_mass_food = molar_mass(&food);
    b.molar_mass_structure = molar_mass(&structure);
    b.molar_mass_reserve = molar_mass(&reserve);
    b.molar_mass_faeces = molar_mass(&faeces);
    b.molar_mass_nitrogen_waste = molar_mass(&waste);
    b.structure_mol_cm3 = p->deb_d_V / b.molar_mass_structure;
    b.structure_energy_J_cm3 = p->deb_mu_V * b.structure_mol_cm3;

    b.potential_food = p->deb_mu_X;
    b.potential_reserve = p->deb_mu_E;
    b.kappa_food = p->deb_kap_X;
    b.faeces_yield = p->deb_kap_P * p->deb_mu_X / p->deb_mu_P; // y_PX

    // n_O: columns X, V, E, P; n_M: columns CO2, H2O, O2, N-waste (rows C, H, O, N)
    f64 organic[4][4] = {}, mineral[4][4] = {}, mineral_inverse[4][4] = {}; // zero after a singular matrix
    const std::vector<f64> *organics[4] = {&food, &structure, &reserve, &faeces};
    for (s32 i = 0; i < 4; ++i)
    {
        for (s32 j = 0; j < 4; ++j)
            organic[i][j] = (*organics[j])[i];
    }
    const f64 minerals[4][4] = {
        {1.0, 0.0, 0.0, waste[0]}, {0.0, 2.0, 0.0, waste[1]}, {2.0, 1.0, 2.0, waste[2]}, {0.0, 0.0, 0.0, waste[3]}};
    for (s32 i = 0; i < 4; ++i)
    {
        for (s32 j = 0; j < 4; ++j)
            mineral[i][j] = minerals[i][j];
    }
    invert(mineral, mineral_inverse);
    for (s32 i = 0; i < 4; ++i)
    {
        for (s32 j = 0; j < 4; ++j)
        {
            f64 sum = 0.0;
            for (s32 k = 0; k < 4; ++k)
                sum += mineral_inverse[i][k] * organic[k][j];
            b.mineral_from_organic[i][j] = -sum;
        }
    }
    for (s32 j = 0; j < 4; ++j)
        b.enthalpy_organic[j] = enthalpy(organics[j]);
    // h_N: given, or that of the waste of DEBtool's get_N_waste (ammonia, urea, uric acid;
    // combustion enthalpies as NicheMapR's DEB functions give them)
    b.enthalpy_nitrogen_waste = p->deb_h_N;
    if (b.enthalpy_nitrogen_waste <= 0.0)
    {
        if (is_waste(&waste, 0.0, 3.0, 0.0, 1.0))
        {
            b.enthalpy_nitrogen_waste = 382805.0; // ammonia, NH3
        }
        else if (is_waste(&waste, 1.0, 4.0, 1.0, 2.0))
        {
            b.enthalpy_nitrogen_waste = 631890.0; // urea, CH4ON2
        }
        else if (is_waste(&waste, 1.0, 0.8, 0.6, 0.8))
        {
            b.enthalpy_nitrogen_waste = 384238.0; // uric acid, C5H4O3N4 per C-mole
        }
        else
        {
            fail("deb_h_N must be given for a nitrogenous waste other than ammonia (0, 3, 0, 1), "
                 "urea (1, 4, 1, 2) or uric acid (1, 0.8, 0.6, 0.8)");
            return {};
        }
    }
    return b;
}

static MassFluxes mass_fluxes(const MassBalance *b, f64 assimilated_J, f64 reserve_change_J, f64 structure_change_cm3)
{
    MassFluxes m = {};
    // the organic fluxes
    m.food_mol = -assimilated_J / (b->kappa_food * b->potential_food);
    m.faeces_mol = -b->faeces_yield * m.food_mol;
    m.reserve_mol = reserve_change_J / b->potential_reserve;
    m.structure_mol = b->structure_mol_cm3 * structure_change_cm3;
    const f64 organic[4] = {m.food_mol, m.structure_mol, m.reserve_mol, m.faeces_mol};
    // the minerals, Eq. 4.35 as printed, J_M = -n_M^-1 n_O J_O
    f64 mineral[4];
    for (s32 i = 0; i < 4; ++i)
    {
        mineral[i] = 0.0;
        for (s32 j = 0; j < 4; ++j)
            mineral[i] += b->mineral_from_organic[i][j] * organic[j];
    }
    m.carbon_dioxide_mol = mineral[0];
    m.water_mol = mineral[1];
    m.oxygen_mol = mineral[2];
    m.nitrogen_waste_mol = mineral[3];
    // Eq. 4.77, printed 0 = p_T+ + h_M^T J_M + h_O^T J_O; in the combustion frame (h of CO2,
    // H2O, O2 zero; mass_balance.h): heat = -sum(h_O J_O) - h_N J_N
    f64 heat = -b->enthalpy_nitrogen_waste * m.nitrogen_waste_mol;
    for (s32 j = 0; j < 4; ++j)
        heat -= b->enthalpy_organic[j] * organic[j];
    m.heat_J = heat;
    return m;
}
