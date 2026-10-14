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

#include "../body/geometry.h"
#include "../core/options.h"
#include "../io/environment.h"
#include "../io/parameters.h"
#include "air_properties.h"

namespace ectophys {

// Convection coefficients. convection = tracy_frog: Tracy's measured correlations
// (Eqs. 14, 15; Fig. 10), Sh = h_D L / D_a = a Re^b, Nu = h_c L / k_a = c Re^d,
// Re = v L / nu. convection = mixed: by shape (see parameters.h).
// L is the convection length of the shape (L_sv for allometric with Tracy's correlations).
struct ConvectionCoefficients {
  double heat_transfer_coefficient;  // h_c, W / (m2 K)
  double mass_transfer_coefficient;  // h_D, m / s
  double reynolds;                   // Re
  double nusselt;                    // Nu
  double sherwood;                   // Sh
};
// The parts of the convection coefficients that do not depend on the skin temperature
// (air properties, Re, Pr, Sc, forced convection), computed once so that solving Eq. 6
// for T_s only recomputes free convection.
struct ConvectionInputs {
  double temperature_air_C;
  double length;                    // convection length L, m
  double reynolds;                  // Re
  double prandtl;                   // Pr
  double cube_root_prandtl;         // Pr^(1/3)
  double colburn;                   // (Sc / Pr)^(1/3)
  double grashof_per_kelvin;        // Gr / |T_s - T_a|
  double thermal_conductivity;      // of air, k_a, W / (m K)
  double water_vapour_diffusivity;  // D_a, m2 / s
  double forced_nusselt;
  double forced_sherwood;
  bool mixed;                       // mixed free and forced convection
  bool convection_floor;            // Tracy's correlations bounded by free convection
  bool free_convection_sphere;      // sphere (else horizontal cylinder) free convection
};
ConvectionInputs prepare_convection(const Parameters& parameters, const ModelOptions& options,
                                    const BodyGeometry& geometry, const Conditions& conditions,
                                    const AirState& air);
// The same for a limb, a cylinder of diameter_m in cross flow (appendages = limbs).
ConvectionInputs prepare_limb_convection(const Parameters& parameters, const ModelOptions& options,
                                         double diameter_m, const Conditions& conditions, const AirState& air);
// The factor of natural turbulence on forced convection (turbulence; 1 for none).
double turbulence_factor(const Parameters& parameters, const ModelOptions& options, double length_m);
ConvectionCoefficients convection_coefficients(const ConvectionInputs& inputs,
                                               double temperature_skin_C);

// Heat transfer coefficient h_w (W / (m2 K)) between a body of convection length L and
// the water around it: free convection from a sphere (Churchill 1983) and forced
// convection past a sphere (Whitaker 1972) combined as mixed convection (Nu^3 = Nu_free^3
// + Nu_forced^3), with the properties of liquid water at the mean of the skin and water
// temperatures, by the setting water_properties (water_properties.h).
double water_heat_transfer_coefficient(WaterProperties properties, double length_m, double temperature_skin_C,
                                       double temperature_water_C, double water_speed_m_s);

}  // namespace ectophys

#endif
