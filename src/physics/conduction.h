// Conduction core to exposed skin and substrate to body; setting "conduction":
//   tracy_hemisphere         Tracy (1976) Eqs. 6, 7, between hemispherical areas (Fig. 2)
//   uniform_heat_generation  T_core - T_skin = G R^2 / (n k), G = heat / volume (Bird, Stewart
//                            and Lightfoot 1960, as in NicheMapR), NicheMapR's ellipsoid and a
//                            2.5 cm substrate layer (Kearney and Porter 2020)

#ifndef ECTOPHYS_PHYSICS_CONDUCTION_H
#define ECTOPHYS_PHYSICS_CONDUCTION_H

#include "../base/types.h"

#include "../animal/geometry.h"
#include "../parameters/options.h"
#include "../parameters/parameters.h"

// Core to exposed skin, K_cs (W/K): Tracy's J [2 pi A_c A_s / (A_s - A_c)]^(1/2) k_t, or the
// uniform-generation conductance.
static f64 core_to_skin_conductance(const Parameters *parameters, const ModelOptions *options,
                                    const BodyGeometry *geometry);

// Substrate to core, K_vc (W/K), tracy_hemisphere: J/2 [2 pi A_v A_c / (A_c - A_v)]^(1/2) k_t;
// 0 for uniform_heat_generation (see substrate_to_core_conductance).
static f64 substrate_to_core_hemisphere_conductance(const Parameters *parameters, const ModelOptions *options,
                                                    const BodyGeometry *geometry);

// K_vc (W/K) at the current substrate conductivity.
static f64 substrate_to_core_conductance(const Parameters *parameters, const ModelOptions *options,
                                         const BodyGeometry *geometry, f64 substrate_conductivity_W_m_K);

#endif
