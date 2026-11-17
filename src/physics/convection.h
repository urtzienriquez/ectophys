// Convection of heat and vapour between skin and air; setting "convection":
//   tracy_frog  Tracy's correlations (Eqs. 14, 15; Fig. 10), floored by free convection from a sphere
//   mixed       free and forced Nusselt numbers by shape, mixed; Sherwood by the Colburn analogy
//               (NicheMapR, Kearney and Porter 2020; McAdams 1954, Bird, Stewart and Lightfoot 1960,
//               2002), cylinders (limbs, cylindrical bodies) by Churchill and Chu (1975, free) and
//               Churchill and Bernstein (1977, forced): continuous over Ra and Re, where NicheMapR's
//               tables (McAdams 1954; Kreith 1965) jump between their ranges
// and convection between skin and water (water microhabitat).

#ifndef ECTOPHYS_PHYSICS_CONVECTION_H
#define ECTOPHYS_PHYSICS_CONVECTION_H

#include "../base/types.h"

#include "../animal/geometry.h"
#include "../environment/conditions.h"
#include "../parameters/options.h"
#include "../parameters/parameters.h"
#include "air_properties.h"

// tracy_frog: Sh = h_D L / D_a = a Re^b, Nu = h_c L / k_a = c Re^d, Re = v L / nu (Tracy Eqs.
// 14, 15). L is the shape's convection length (L_sv for allometric with Tracy's correlations).
struct ConvectionCoefficients
{
    f64 heat_transfer_coefficient_W_m2_K; // h_c, W / (m2 K)
    f64 mass_transfer_coefficient_m_s;    // h_D, m / s
    f64 reynolds;                         // Re
};
// The parts independent of skin temperature, so solving Eq. 6 for T_s only recomputes free
// convection.
struct ConvectionInputs
{
    f64 temperature_air_C;
    f64 length_m;                      // convection length L, m
    f64 reynolds;                      // Re
    f64 prandtl;                       // Pr
    f64 cube_root_prandtl;             // Pr^(1/3)
    f64 colburn;                       // (Sc / Pr)^(1/3)
    f64 grashof_per_K;                 // Gr / |T_s - T_a|
    f64 thermal_conductivity_W_m_K;    // of air, k_a, W / (m K)
    f64 water_vapour_diffusivity_m2_s; // D_a, m2 / s
    f64 forced_nusselt;
    f64 forced_sherwood;
    bool mixed;                  // mixed free and forced convection
    bool convection_floor;       // Tracy's correlations floored by free convection
    bool free_convection_sphere; // sphere (else horizontal cylinder) free convection
};
static ConvectionInputs prepare_convection(const Parameters *pars, const ModelOptions *opts,
                                           const BodyGeometry *geometry, const Conditions *conditions,
                                           const AirState *air);
// A limb: a cylinder of diameter_m in cross flow.
static ConvectionInputs prepare_limb_convection(const Parameters *pars, const ModelOptions *opts, f64 diameter_m,
                                                const Conditions *conditions, const AirState *air);
// Natural turbulence factor on forced convection (1 for none).
static f64 turbulence_factor(const Parameters *pars, const ModelOptions *opts, f64 length_m);
static ConvectionCoefficients convection_coefficients(const ConvectionInputs *inputs, f64 temperature_skin_C);

// h_w (W / (m2 K)) between a body of convection length L and water: free (Churchill 1983) and
// forced (Whitaker 1972) convection from a sphere, Nu^3 = Nu_free^3 + (Nu_forced - 2)^3; water
// properties at the film temperature (water_properties.h).
static f64 water_heat_transfer_coefficient(WaterProperties properties, f64 length_m, f64 temperature_skin_C,
                                           f64 temperature_water_C, f64 water_speed_m_s);

#endif
