// Body water potential from hydration (body mass / standard mass), setting water_potential:
//   polynomial          Tracy (1976) Eq. 19 (Fig. 15)
//   specific_hydration  psi = psi_full + ln(hydration) / s (NicheMapR, Kearney and Porter 2020)

#ifndef ECTOPHYS_PHYSIOLOGY_WATER_POTENTIAL_H
#define ECTOPHYS_PHYSIOLOGY_WATER_POTENTIAL_H

#include "../core/types.h"

#include "../core/options.h"
#include "../io/parameters.h"

// J/kg, <= 0. polynomial: above 100% the value at 100%.
static f64 water_potential(const Parameters *parameters, const ModelOptions *options, f64 hydration);

#endif
