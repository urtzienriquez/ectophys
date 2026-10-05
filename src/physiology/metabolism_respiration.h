// Metabolic heat M(T_c, W) and respiratory evaporation L V (rho_l - rho_a) of Tracy's
// Eq. 7. Tracy gives no formulation (he notes both are small and nearly cancel), so
// the NicheMapR ones are used (MET.f and RESP.f).

#ifndef ECTOPHYS_PHYSIOLOGY_METABOLISM_RESPIRATION_H
#define ECTOPHYS_PHYSIOLOGY_METABOLISM_RESPIRATION_H

#include "../io/environment.h"
#include "../io/parameters.h"
#include "../physics/air_properties.h"

namespace frog {

// NicheMapR MET.f: (20.1 / 3600) 10^(M_3 T) M_1 mass_g^M_2 (W); T limited to 1-50 C.
double metabolic_heat(const Parameters& parameters, double core_temperature_C, double body_mass_g);

// NicheMapR RESP.f: oxygen demand -> air flow; inhaled air at ambient humidity,
// exhaled air saturated at core temperature; heat loss is latent heat minus the
// sensible warming of inhaled air.
struct Respiration {
  double water_loss;  // kg / s
  double heat_loss;   // W
};
Respiration respiration(const Parameters& parameters, double metabolic_heat_W,
                        double core_temperature_C, const Conditions& conditions,
                        const AirState& air);

}  // namespace frog

#endif
