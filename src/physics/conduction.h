// Conduction of heat inside the body (core to exposed skin) and between the body and the
// substrate. Both formulations, selected by the "conduction" parameter, are in
// conduction.cpp:
//   tracy_hemisphere         Tracy (1976) Eqs. 6, 7: conduction between hemispherical
//                            areas (Fig. 2), core area A_c from area_core_coefficient
//   uniform_heat_generation  T_core - T_skin = G R^2 / (n k) with G = heat / volume, the
//                            profile of a body with uniform heat generation (Bird,
//                            Stewart and Lightfoot 1960, as cited in NicheMapR), with the
//                            ellipsoid of W. Porter and the substrate conduction through a
//                            layer 2.5 cm deep of NicheMapR's ectotherm model (Kearney and
//                            Porter 2020).
// The fluxes are conductance * temperature difference (skin_balance.cpp and
// core/animal.cpp).

#ifndef ECTOPHYS_PHYSICS_CONDUCTION_H
#define ECTOPHYS_PHYSICS_CONDUCTION_H

#include "../body/geometry.h"
#include "../core/options.h"
#include "../io/parameters.h"

namespace ectophys {

// Core to exposed skin, K_cs (W/K): Tracy's J [2 pi A_c A_s / (A_s - A_c)]^(1/2) k_t, or
// the uniform-generation conductance. Needs the areas and conduction_radius of the
// geometry.
double core_to_skin_conductance(const Parameters& parameters, const ModelOptions& options,
                                const BodyGeometry& geometry);

// Substrate to core, K_vc (W/K), for tracy_hemisphere:
// J/2 [2 pi A_v A_c / (A_c - A_v)]^(1/2) k_t; 0 for uniform_heat_generation, where it
// depends on the substrate conductivity of the moment (substrate_to_core_conductance).
double substrate_to_core_hemisphere_conductance(const Parameters& parameters,
                                                const ModelOptions& options,
                                                const BodyGeometry& geometry);

// Substrate-to-core conductance K_vc (W/K) for the current substrate conductivity.
double substrate_to_core_conductance(const Parameters& parameters, const ModelOptions& options,
                                     const BodyGeometry& geometry,
                                     double substrate_conductivity_W_m_K);

}  // namespace ectophys

#endif
