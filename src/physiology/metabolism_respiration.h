// Metabolic heat M(T_c, W) and respiratory evaporation L V (rho_l - rho_a) of Tracy's
// Eq. 7. Tracy gives no formulation (he notes both are small and nearly cancel): the
// metabolism is the squamate allometry of Andrews and Pough (1985, as cited in NicheMapR),
// and the respiration supplies the oxygen demand as in the respiratory exchange of
// NicheMapR's ectotherm model (Kearney and Porter 2020).

#ifndef ECTOPHYS_PHYSIOLOGY_METABOLISM_RESPIRATION_H
#define ECTOPHYS_PHYSIOLOGY_METABOLISM_RESPIRATION_H

#include "../io/environment.h"
#include "../io/parameters.h"
#include "../physics/air_properties.h"

namespace ectophys {

// M = (20.1 / 3600) a m_g^b 10^(c T) (W): the oxygen consumption a m_g^b 10^(c T) (ml/h)
// at 20.1 J per ml O2; T limited to 1-50 C (metabolism = allometric).
double metabolic_heat(const Parameters& parameters, double temperature_core_C, double body_mass_g);

// oxygen demand -> air flow; inhaled air at ambient humidity, exhaled air saturated at
// core temperature; heat loss is latent heat minus the sensible warming of inhaled air.
// respiratory_quotient: mol CO2 per mol O2 (the parameter, or that of the energy budget).
// Below the water surface (water_depth_fraction > 0) there is no respiratory exchange.
struct Respiration {
  double water_kg_s;  // m_o
  double heat_W;      // L V (rho_l - rho_a)
};
Respiration respiration(const Parameters& parameters, double metabolism_W, double respiratory_quotient,
                        double temperature_core_C, const Conditions& conditions,
                        const AirState& air);

}  // namespace ectophys

#endif
