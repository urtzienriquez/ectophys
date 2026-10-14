// Body water potential as a function of the hydration level (body mass / standard
// mass). Both formulations, selected by the "water_potential" parameter, are in
// water_potential.cpp:
//   polynomial          Tracy (1976) Eq. 19 (Fig. 15)
//   specific_hydration  psi = psi_full + ln(hydration) / s (NicheMapR's ectotherm model,
//                       Kearney and Porter 2020)
// The water budget itself (Eq. 1) is integrated in core/animal.cpp.

#ifndef ECTOPHYS_PHYSIOLOGY_WATER_POTENTIAL_H
#define ECTOPHYS_PHYSIOLOGY_WATER_POTENTIAL_H

#include "../core/options.h"
#include "../io/parameters.h"

namespace ectophys {

// Body water potential (J/kg, <= 0) at a hydration level (body mass / standard mass).
// water_potential = polynomial: Tracy's Eq. 19 (bars of suction for hydration in
// percent; above 100% the value at 100% is used). specific_hydration:
// psi = psi_full + ln(hydration) / s.
double water_potential(const Parameters& parameters, const ModelOptions& options, double hydration);

}  // namespace ectophys

#endif
