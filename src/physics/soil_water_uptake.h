// Liquid water uptake through the contact area from soil or water (Tracy 1976, Eq. 2 and
// Appendix I; m_s):
//   soil_hydraulics = campbell      k_soil and D from Campbell (1985) when not given
//                   = skin_limited  the soil never limits the uptake
//   uptake_radius   = disk          r0 = sqrt(A_v / pi) (reproduces Table 6, Fig. 18)
//                   = printed       r0 = sqrt(A_v / (2 pi)), Eq. 2 as printed

#ifndef ECTOPHYS_PHYSICS_SOIL_WATER_UPTAKE_H
#define ECTOPHYS_PHYSICS_SOIL_WATER_UPTAKE_H

#include "../base/types.h"

#include "../animal/geometry.h"
#include "../environment/conditions.h"
#include "../parameters/options.h"
#include "../parameters/parameters.h"

// Skin hydraulic conductance K_frog (kg / (m2 s (J/kg))): Tracy's 1.3e-5 g/(cm2 min mb) at
// 12-28 C and 4e-6 at 6 C, linear in between (Fig. 13), constant outside.
static f64 uptake_conductance(const Parameters *pars, f64 temperature_core_C);

// m_s (kg / s, negative = loss), Eq. 2 and Eq. I-13 as evaluated (soil_water_uptake.cpp):
//   m_eq = (Psi_soil - Psi) / [1 / (2 pi r0^2 K_frog) + 1 / (2 pi r0 k_soil)]
//   m_s  = m_eq [1 + (K_frog r0 / k_soil) exp(s^2) erfc(s)],  s = (1 + K_frog r0 / k_soil) (D t / r0^2)^(1/2)
// t: time since the animal sat on this soil. Zero when Psi_soil is missing.
struct SoilUptake
{
    f64 uptake_kg_s;                   // m_s
    f64 uptake_equilibrium_kg_s;       // m_eq
    f64 soil_conductivity_kg_s_per_m3; // k_soil used
    f64 soil_diffusivity_m2_s;         // D used
};

// Soil conductivity (kg s / m3) and diffusivity (m2 / s) at the potential of the conditions,
// Campbell's relations, with the soil of the place (the conditions) or else the parameters.
struct SoilProperties
{
    f64 conductivity_kg_s_per_m3; // k_soil
    f64 diffusivity_m2_s;         // D
    f64 water_content;            // theta_soil, m3 / m3
};
// soil_water_potential_J_kg: of the conditions, or 0 in free water (in water, on wet ground)
static SoilProperties campbell_soil_hydraulics(const Parameters *pars, const Conditions *conditions,
                                               f64 soil_water_potential_J_kg);
static SoilUptake soil_water_uptake(const Parameters *pars, const ModelOptions *opts, const BodyGeometry *geometry,
                                    const Conditions *conditions, f64 time_since_contact_s,
                                    f64 water_potential_body_J_kg, f64 temperature_core_C);

// exp(x^2) erfc(x), stable for large x.
static f64 scaled_erfc(f64 x);

#endif
