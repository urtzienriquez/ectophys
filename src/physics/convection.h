// Convection of heat and water vapour between the skin and the air. Both formulations,
// selected by the "convection" parameter, are in convection.cpp:
//   tracy_frog  Tracy's measured correlations (Eqs. 14, 15; Fig. 10), with free
//               convection from a sphere as a lower bound in still air
//   mixed       free and forced Nusselt numbers by shape, combined as mixed convection,
//               Sherwood number from the Colburn analogy (the formulation of NicheMapR's
//               ectotherm model, Kearney and Porter 2020, with correlations of McAdams
//               1954, Kreith 1965 and Bird, Stewart and Lightfoot 1960, 2002, as cited
//               there)
// and convection between the skin and the water around it (water microhabitat).

#ifndef ECTOPHYS_PHYSICS_CONVECTION_H
#define ECTOPHYS_PHYSICS_CONVECTION_H

#include "../core/types.h"

#include "../body/geometry.h"
#include "../core/options.h"
#include "../io/environment.h"
#include "../io/parameters.h"
#include "air_properties.h"

// Convection coefficients. convection = tracy_frog: Tracy's measured correlations
// (Eqs. 14, 15; Fig. 10), Sh = h_D L / D_a = a Re^b, Nu = h_c L / k_a = c Re^d,
// Re = v L / nu. convection = mixed: by shape (see parameters.h).
// L is the convection length of the shape (L_sv for allometric with Tracy's correlations).
struct ConvectionCoefficients
{
    f64 heat_transfer_coefficient; // h_c, W / (m2 K)
    f64 mass_transfer_coefficient; // h_D, m / s
    f64 reynolds;                  // Re
    f64 nusselt;                   // Nu
    f64 sherwood;                  // Sh
};
// The parts of the convection coefficients that do not depend on the skin temperature
// (air properties, Re, Pr, Sc, forced convection), computed once so that solving Eq. 6
// for T_s only recomputes free convection.
struct ConvectionInputs
{
    f64 temperature_air_C;
    f64 length;                   // convection length L, m
    f64 reynolds;                 // Re
    f64 prandtl;                  // Pr
    f64 cube_root_prandtl;        // Pr^(1/3)
    f64 colburn;                  // (Sc / Pr)^(1/3)
    f64 grashof_per_kelvin;       // Gr / |T_s - T_a|
    f64 thermal_conductivity;     // of air, k_a, W / (m K)
    f64 water_vapour_diffusivity; // D_a, m2 / s
    f64 forced_nusselt;
    f64 forced_sherwood;
    bool mixed;                  // mixed free and forced convection
    bool convection_floor;       // Tracy's correlations bounded by free convection
    bool free_convection_sphere; // sphere (else horizontal cylinder) free convection
};
static ConvectionInputs prepare_convection(const Parameters *parameters, const ModelOptions *options,
                                           const BodyGeometry *geometry, const Conditions *conditions,
                                           const AirState *air);
// The same for a limb, a cylinder of diameter_m in cross flow (appendages = limbs).
static ConvectionInputs prepare_limb_convection(const Parameters *parameters, const ModelOptions *options,
                                                f64 diameter_m, const Conditions *conditions, const AirState *air);
// The factor of natural turbulence on forced convection (turbulence; 1 for none).
static f64 turbulence_factor(const Parameters *parameters, const ModelOptions *options, f64 length_m);
static ConvectionCoefficients convection_coefficients(const ConvectionInputs *inputs, f64 temperature_skin_C);

// Heat transfer coefficient h_w (W / (m2 K)) between a body of convection length L and
// the water around it: free convection from a sphere (Churchill 1983) and forced
// convection past a sphere (Whitaker 1972) combined as mixed convection (Nu^3 = Nu_free^3
// + Nu_forced^3), with the properties of liquid water at the mean of the skin and water
// temperatures, by the setting water_properties (water_properties.h).
static f64 water_heat_transfer_coefficient(WaterProperties properties, f64 length_m, f64 temperature_skin_C,
                                           f64 temperature_water_C, f64 water_speed_m_s);

#endif
