// Mass and heat balance of the standard DEB model (Kooijman 2010, chapter 4).
//
// The organic fluxes (C-mol; produced > 0, used < 0): food X, structure V, reserve E and
// faeces P, J_O = (J_X, J_V, J_E, J_P), follow from the energy assimilated and the
// changes of reserve and structure. As printed (section 4.3.1): J_X = -eta_XA p_A, and
// faeces coupled to food by the yield y_PX = mu_AX / mu_AP; evaluated with the
// efficiencies of Add-my-Pet and NicheMapR, eta_XA = 1 / (kappa_X mu_X) and
// y_PX = kappa_P mu_X / mu_P:
//   J_X = -p_A / (kappa_X mu_X)            food processed
//   J_P = kappa_P mu_X / mu_P (-J_X)       faeces (yield of faeces on food)
//   J_E = (dE + dE_R) / mu_E               reserve, the reproduction buffer included
//   J_V = M_V dV,  M_V = d_V / w_V         structure (C-mol per cm3)
// The mineral fluxes J_M = (CO2, H2O, O2, N-waste) conserve C, H, O and N, Eq. 4.35,
// evaluated as printed:
//   J_M = -n_M^-1 n_O J_O
// with n_O and n_M the composition matrices (rows C, H, O, N). The heat dissipated, Eq.
// 4.77, as printed:
//   0 = p_T+ + h_M^T J_M + h_O^T J_O
// evaluated in the combustion frame of reference, where the enthalpies of CO2, H2O and O2
// are zero, so only that of the nitrogenous waste is left of h_M:
//   heat = p_T+ = -sum(h_O J_O) - h_N J_N
// with h = 10^5 (4.3284 n_C + 1.0994 n_H - 2.0915 n_O - 0.1510 n_N) J/C-mol for the
// organics (from NicheMapR's DEB functions). With deb_hydrogen_from_potential the H index
// of each organic is first set from its chemical potential,
//   n_H = (mu / 10^5 - 4.3842 n_C + 1.8176 n_O - 0.0593 n_N) / 0.9823
// (NicheMapR's stoich_mode 0), so that the heat agrees with the potentials.

#ifndef ECTOPHYS_DEB_MASS_BALANCE_H
#define ECTOPHYS_DEB_MASS_BALANCE_H

#include "../io/parameters.h"

namespace ectophys {

struct MassFluxes {
  double food_mol = 0.0;            // J_X (< 0: food used)
  double structure_mol = 0.0;       // J_V
  double reserve_mol = 0.0;         // J_E
  double faeces_mol = 0.0;          // J_P
  double carbon_dioxide_mol = 0.0;  // J_C
  double water_mol = 0.0;           // J_H, metabolic water
  double oxygen_mol = 0.0;          // J_O (< 0: oxygen used)
  double nitrogen_waste_mol = 0.0;  // J_N
  double heat_J = 0.0;              // heat dissipated
};

class MassBalance {
 public:
  explicit MassBalance(const Parameters& parameters);
  // The fluxes of an interval in which p_A dt = assimilated_J was assimilated, reserve
  // and reproduction buffer changed by reserve_change_J and structure by
  // structure_change_cm3 (or the rates, with all three per unit time).
  MassFluxes fluxes(double assimilated_J, double reserve_change_J, double structure_change_cm3) const;

  // molar masses (g/C-mol) of food, structure, reserve, faeces and nitrogenous waste
  double molar_mass_food, molar_mass_structure, molar_mass_reserve, molar_mass_faeces;
  double molar_mass_nitrogen_waste;
  double structure_mol_cm3;      // M_V
  double structure_energy_J_cm3;  // mu_V M_V, the energy released by burning structure

 private:
  double potential_food_, potential_reserve_, kappa_food_, faeces_yield_;
  double mineral_from_organic_[4][4];  // -n_M^-1 n_O
  double enthalpy_organic_[4];         // h of X, V, E, P
  double enthalpy_nitrogen_waste_;
};

}  // namespace ectophys

#endif
