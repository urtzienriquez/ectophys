// Metabolic heat M and respiratory evaporation L V (rho_l - rho_a) of Tracy's Eq. 7, which he
// does not formulate: metabolism after Andrews and Pough (1985, as in NicheMapR), respiration
// as NicheMapR's ectotherm model (Kearney and Porter 2020).

#ifndef ECTOPHYS_PHYSIOLOGY_METABOLISM_RESPIRATION_H
#define ECTOPHYS_PHYSIOLOGY_METABOLISM_RESPIRATION_H

#include "../base/types.h"

#include "../environment/conditions.h"
#include "../parameters/parameters.h"
#include "../physics/air_properties.h"

// M = (20.1 / 3600) a m_g^b 10^(c T) (W), VO2 in ml/h at 20.1 J/ml; T limited to 1-50 C,
// 1e-4 W below 0 C.
static f64 metabolic_heat(const Parameters *pars, f64 temperature_core_C, f64 body_mass_g);

// Oxygen demand -> air flow; inhaled at ambient humidity, exhaled saturated. Heat: latent heat
// minus the sensible warming of inhaled air. respiratory_quotient: mol CO2 / mol O2. None
// below the water surface.
struct Respiration
{
    f64 water_kg_s; // m_o
    f64 heat_W;     // L V (rho_l - rho_a), less the warming of the air breathed in
};
static Respiration respiration(const Parameters *pars, f64 metabolism_W, f64 respiratory_quotient,
                               f64 temperature_core_C, const Conditions *conditions, const AirState *air);

#endif
