// Metabolic heat M(T_c, W) and respiratory evaporation L V (rho_l - rho_a) of Tracy's
// Eq. 7. Tracy gives no formulation (he notes both are small and nearly cancel): the
// metabolism is the squamate allometry of Andrews and Pough (1985, as cited in NicheMapR),
// and the respiration supplies the oxygen demand as in the respiratory exchange of
// NicheMapR's ectotherm model (Kearney and Porter 2020).

#ifndef ECTOPHYS_PHYSIOLOGY_METABOLISM_RESPIRATION_H
#define ECTOPHYS_PHYSIOLOGY_METABOLISM_RESPIRATION_H

#include "../core/types.h"

#include "../io/environment.h"
#include "../io/parameters.h"
#include "../physics/air_properties.h"

// M = (20.1 / 3600) a m_g^b 10^(c T) (W): the oxygen consumption a m_g^b 10^(c T) (ml/h)
// at 20.1 J per ml O2; T limited to 1-50 C, and below 0 C a minimal 1e-4 W (metabolism =
// allometric).
static f64 metabolic_heat(const Parameters *parameters, f64 temperature_core_C, f64 body_mass_g);

// oxygen demand -> air flow; inhaled air at ambient humidity, exhaled air saturated at
// core temperature; heat loss is latent heat minus the sensible warming of inhaled air.
// respiratory_quotient: mol CO2 per mol O2 (the parameter, or that of the energy budget).
// Below the water surface (water_depth_fraction > 0) there is no respiratory exchange.
struct Respiration
{
    f64 water_kg_s; // m_o
    f64 heat_W;     // L V (rho_l - rho_a)
};
static Respiration respiration(const Parameters *parameters, f64 metabolism_W, f64 respiratory_quotient,
                               f64 temperature_core_C, const Conditions *conditions, const AirState *air);

#endif
