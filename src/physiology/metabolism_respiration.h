// Metabolic heat M and respiratory evaporation L V (rho_l - rho_a) of Tracy's Eq. 7, which he
// does not formulate: metabolism after Andrews and Pough (1985, as in NicheMapR), respiration
// as NicheMapR's ectotherm model (Kearney and Porter 2020).

#ifndef ECTOPHYS_PHYSIOLOGY_METABOLISM_RESPIRATION_H
#define ECTOPHYS_PHYSIOLOGY_METABOLISM_RESPIRATION_H

#include "../base/types.h"

#include "../environment/conditions.h"
#include "../parameters/keywords.h"
#include "../parameters/parameters.h"
#include "../physics/air_properties.h"

// The metabolic heat of a body whose energy budget does not give it (W): none 0, else
// metabolic_heat (no budget, a carried embryo, the core of core_from_skin).
static f64 metabolism_without_budget(const Parameters *pars, Metabolism metabolism, f64 temperature_core_C,
                                     f64 body_mass_g);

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
