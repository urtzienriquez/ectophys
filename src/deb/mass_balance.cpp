#include "mass_balance.h"

#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace ectophys
{

namespace
{

// C, H, O, N indices of a compound, checked
std::vector<double> composition(const std::vector<double> *indices, const char *name)
{
    if (indices->size() != 4)
    {
        throw std::invalid_argument(std::string(name) + " needs 4 values: the indices of C, H, O and N");
    }
    return *indices;
}

// n_H from the chemical potential (as NicheMapR's DEB functions with stoich_mode 0):
//   n_H = (mu / 10^5 - 4.3842 n_C + 1.8176 n_O - 0.0593 n_N) / 0.9823
void hydrogen_from_potential(std::vector<double> *n, double potential_J_mol)
{
    (*n)[1] = (potential_J_mol / 1.0e5 - 4.3842 * (*n)[0] + 1.8176 * (*n)[2] - 0.0593 * (*n)[3]) / 0.9823;
}

// enthalpy of an organic compound, h = 10^5 (4.3284 n_C + 1.0994 n_H - 2.0915 n_O
// - 0.1510 n_N) J/C-mol (combustion frame of reference)
double enthalpy(const std::vector<double> *n)
{
    return 1.0e5 * (4.3284 * (*n)[0] + 1.0994 * (*n)[1] - 2.0915 * (*n)[2] - 0.1510 * (*n)[3]);
}

// molar mass, w = 12 n_C + 1 n_H + 16 n_O + 14 n_N (g/C-mol)
double molar_mass(const std::vector<double> *n)
{
    return 12.0 * (*n)[0] + 1.0 * (*n)[1] + 16.0 * (*n)[2] + 14.0 * (*n)[3];
}

// inverse of a 4 x 4 matrix by Gauss-Jordan elimination with partial pivoting
void invert(const double a[4][4], double inverse[4][4])
{
    double m[4][8];
    for (int i = 0; i < 4; ++i)
    {
        for (int j = 0; j < 4; ++j)
        {
            m[i][j] = a[i][j];
            m[i][j + 4] = i == j ? 1.0 : 0.0;
        }
    }
    for (int column = 0; column < 4; ++column)
    {
        int pivot = column;
        for (int i = column + 1; i < 4; ++i)
        {
            if (std::fabs(m[i][column]) > std::fabs(m[pivot][column]))
                pivot = i;
        }
        if (std::fabs(m[pivot][column]) < 1.0e-12)
        {
            throw std::invalid_argument("deb_n_N: the mineral composition matrix is singular");
        }
        for (int j = 0; j < 8; ++j)
            std::swap(m[column][j], m[pivot][j]);
        const double scale = m[column][column];
        for (int j = 0; j < 8; ++j)
            m[column][j] /= scale;
        for (int i = 0; i < 4; ++i)
        {
            if (i == column)
                continue;
            const double factor = m[i][column];
            for (int j = 0; j < 8; ++j)
                m[i][j] -= factor * m[column][j];
        }
    }
    for (int i = 0; i < 4; ++i)
    {
        for (int j = 0; j < 4; ++j)
            inverse[i][j] = m[i][j + 4];
    }
}

} // namespace

MassBalance make_mass_balance(const Parameters *p)
{
    MassBalance b = {};
    std::vector<double> food = composition(&p->deb_n_X, "deb_n_X");
    std::vector<double> structure = composition(&p->deb_n_V, "deb_n_V");
    std::vector<double> reserve = composition(&p->deb_n_E, "deb_n_E");
    std::vector<double> faeces = composition(&p->deb_n_P, "deb_n_P");
    const std::vector<double> waste = composition(&p->deb_n_N, "deb_n_N");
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
    double organic[4][4], mineral[4][4], mineral_inverse[4][4];
    const std::vector<double> *organics[4] = {&food, &structure, &reserve, &faeces};
    for (int i = 0; i < 4; ++i)
    {
        for (int j = 0; j < 4; ++j)
            organic[i][j] = (*organics[j])[i];
    }
    const double minerals[4][4] = {
        {1.0, 0.0, 0.0, waste[0]}, {0.0, 2.0, 0.0, waste[1]}, {2.0, 1.0, 2.0, waste[2]}, {0.0, 0.0, 0.0, waste[3]}};
    for (int i = 0; i < 4; ++i)
    {
        for (int j = 0; j < 4; ++j)
            mineral[i][j] = minerals[i][j];
    }
    invert(mineral, mineral_inverse);
    for (int i = 0; i < 4; ++i)
    {
        for (int j = 0; j < 4; ++j)
        {
            double sum = 0.0;
            for (int k = 0; k < 4; ++k)
                sum += mineral_inverse[i][k] * organic[k][j];
            b.mineral_from_organic[i][j] = -sum;
        }
    }
    for (int j = 0; j < 4; ++j)
        b.enthalpy_organic[j] = enthalpy(organics[j]);
    // h_N: given, or that of the waste of DEBtool's get_N_waste (ammonia, urea, uric acid;
    // combustion enthalpies as NicheMapR's DEB functions give them)
    b.enthalpy_nitrogen_waste = p->deb_h_N;
    if (b.enthalpy_nitrogen_waste <= 0.0)
    {
        auto is = [&](double c, double h, double o, double n)
        {
            return std::fabs(waste[0] - c) < 1e-9 && std::fabs(waste[1] - h) < 1e-9 && std::fabs(waste[2] - o) < 1e-9 &&
                   std::fabs(waste[3] - n) < 1e-9;
        };
        if (is(0.0, 3.0, 0.0, 1.0))
        {
            b.enthalpy_nitrogen_waste = 382805.0; // ammonia, NH3
        }
        else if (is(1.0, 4.0, 1.0, 2.0))
        {
            b.enthalpy_nitrogen_waste = 631890.0; // urea, CH4ON2
        }
        else if (is(1.0, 0.8, 0.6, 0.8))
        {
            b.enthalpy_nitrogen_waste = 384238.0; // uric acid, C5H4O3N4 per C-mole
        }
        else
        {
            throw std::invalid_argument(
                "deb_h_N must be given for a nitrogenous waste other than ammonia (0, 3, 0, 1), "
                "urea (1, 4, 1, 2) or uric acid (1, 0.8, 0.6, 0.8)");
        }
    }
    return b;
}

MassFluxes mass_fluxes(const MassBalance *b, double assimilated_J, double reserve_change_J, double structure_change_cm3)
{
    MassFluxes m = {};
    // the organic fluxes
    m.food_mol = -assimilated_J / (b->kappa_food * b->potential_food);
    m.faeces_mol = -b->faeces_yield * m.food_mol;
    m.reserve_mol = reserve_change_J / b->potential_reserve;
    m.structure_mol = b->structure_mol_cm3 * structure_change_cm3;
    const double organic[4] = {m.food_mol, m.structure_mol, m.reserve_mol, m.faeces_mol};
    // the minerals, Eq. 4.35 as printed, J_M = -n_M^-1 n_O J_O
    double mineral[4];
    for (int i = 0; i < 4; ++i)
    {
        mineral[i] = 0.0;
        for (int j = 0; j < 4; ++j)
            mineral[i] += b->mineral_from_organic[i][j] * organic[j];
    }
    m.carbon_dioxide_mol = mineral[0];
    m.water_mol = mineral[1];
    m.oxygen_mol = mineral[2];
    m.nitrogen_waste_mol = mineral[3];
    // Eq. 4.77, printed 0 = p_T+ + h_M^T J_M + h_O^T J_O; in the combustion frame (h of CO2,
    // H2O, O2 zero; mass_balance.h): heat = -sum(h_O J_O) - h_N J_N
    double heat = -b->enthalpy_nitrogen_waste * m.nitrogen_waste_mol;
    for (int j = 0; j < 4; ++j)
        heat -= b->enthalpy_organic[j] * organic[j];
    m.heat_J = heat;
    return m;
}

} // namespace ectophys
