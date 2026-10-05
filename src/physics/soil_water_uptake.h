// Liquid water uptake from the soil through the contact area (Tracy 1976, Eq. 2 and
// Appendix I; Tracy's m_s). The options, all in soil_water_uptake.cpp:
//   soil_hydraulics = campbell      soil conductivity and diffusivity from Campbell's
//                                   relations (NicheMapR), when the environment does
//                                   not give them
//                   = skin_limited  the soil never limits the uptake
//   soil_contact_radius = disk      r0 = sqrt(A_v / pi), which reproduces Tracy's
//                                   Table 6 and Fig. 18
//                       = printed   r0 = sqrt(A_v / (2 pi)), Eq. 2 as printed

#ifndef ECTOPHYS_PHYSICS_SOIL_WATER_UPTAKE_H
#define ECTOPHYS_PHYSICS_SOIL_WATER_UPTAKE_H

#include "../body/geometry.h"
#include "../core/options.h"
#include "../io/environment.h"
#include "../io/parameters.h"

namespace frog {

// K_frog (kg / (m2 s (J/kg))): Tracy's 1.3e-5 g/(cm2 min mb) at 12-28 C and 4e-6 at
// 6 C; linear in between (Fig. 13), constant outside.
double hydraulic_conductance(const Parameters& parameters, double core_temperature_C);

// Liquid water uptake from the soil, m_s (kg / s, negative = loss to dry soil), Eq. 2
// and Appendix I:
//   m_eq = (Psi_soil - Psi_frog) / [1 / (2 pi r0^2 K_frog) + 1 / (2 pi r0 k_soil)]
//   m_s  = m_eq [1 + (K_frog r0 / k_soil) exp(s^2) erfc(s)]
//   s    = (1 + K_frog r0 / k_soil) (D t / r0^2)^(1/2)
// t is the time since the frog sat on this soil. Zero when Psi_soil is missing.
// k_soil and D come from the environment when given, otherwise from soil_hydraulics.
struct SoilUptake {
  double uptake;              // kg / s
  double equilibrium;         // m_eq, kg / s
  double contact_radius;      // r0, m
  double soil_conductivity;   // k_soil used, kg s / m3
  double soil_diffusivity;    // D used, m2 / s
};

// Soil capillary conductivity (kg s / m3) and water diffusivity (m2 / s) at a soil water
// potential, from Campbell's relations as in NicheMapR (see Parameters::soil_hydraulics).
struct SoilHydraulics {
  double conductivity;
  double diffusivity;
  double water_content;  // m3 / m3
};
SoilHydraulics campbell_soil_hydraulics(const Parameters& parameters, double soil_water_potential_J_kg);
SoilUptake soil_water_uptake(const Parameters& parameters, const ModelOptions& options,
                             const BodyGeometry& geometry,
                             const Conditions& conditions, double time_since_contact_s,
                             double body_water_potential_J_kg, double core_temperature_C);

// exp(x^2) erfc(x), stable for large x.
double scaled_erfc(double x);

}  // namespace frog

#endif
