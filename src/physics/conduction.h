// Conduction core to exposed skin and substrate to body; setting "conduction": tracy_hemisphere
// (Tracy 1976) or uniform_heat_generation (NicheMapR, Kearney and Porter 2020).

#ifndef ECTOPHYS_PHYSICS_CONDUCTION_H
#define ECTOPHYS_PHYSICS_CONDUCTION_H

// Core to exposed skin, K_cs (W/K).
static f64 core_to_skin_conductance(const Parameters *pars, const BodyGeometry *geometry);

// Substrate to core, K_vc (W/K), for tracy_hemisphere; 0 otherwise.
static f64 substrate_to_core_hemisphere_conductance(const Parameters *pars, const BodyGeometry *geometry);

// K_vc (W/K) at the current substrate conductivity.
static f64 substrate_to_core_conductance(const Parameters *pars, const BodyGeometry *geometry,
                                         f64 substrate_conductivity_W_m_K);

#endif
