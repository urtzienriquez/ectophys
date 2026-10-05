// Convection of heat and water vapour between the body surface and the air. Both
// formulations, selected by the "convection" parameter, are in convection.cpp:
//   tracy_frog  Tracy's measured correlations (Eqs. 14, 15; Fig. 10), with free
//               convection from a sphere as a lower bound in still air
//   nichemapr   NicheMapR CONV.f: free and forced Nusselt numbers by shape, mixed
//               convection, Sherwood number from the Colburn analogy

#ifndef ECTOPHYS_PHYSICS_CONVECTION_H
#define ECTOPHYS_PHYSICS_CONVECTION_H

#include "../body/geometry.h"
#include "../core/options.h"
#include "../io/environment.h"
#include "../io/parameters.h"
#include "air_properties.h"

namespace frog {

// Convection coefficients. convection = tracy_frog: Tracy's measured correlations
// (Eqs. 14, 15; Fig. 10), Sh = h_D L / D_a = a Re^b, Nu = h_c L / k_a = c Re^d,
// Re = v L / nu. convection = nichemapr: NicheMapR CONV.f by shape (see parameters.h).
// L is the characteristic length of the shape (L_sv for tracy_frog).
struct ConvectionCoefficients {
  double heat_transfer_coefficient;  // h_c, W / (m2 K)
  double mass_transfer_coefficient;  // h_D, m / s
  double reynolds_number;
  double nusselt_number;
  double sherwood_number;
};
// The parts of the convection coefficients that do not depend on the surface
// temperature (air properties, Re, Pr, Sc, forced convection), computed once so that
// solving Eq. 6 for T_s only recomputes free convection.
struct ConvectionInputs {
  double air_temperature_C;
  double length;                    // characteristic length, m
  double reynolds;
  double prandtl;
  double cube_root_prandtl;
  double colburn;                   // (Sc / Pr)^(1/3)
  double grashof_per_kelvin;        // Gr / |T_s - T_a|
  double thermal_conductivity;      // of air, W / (m K)
  double water_vapour_diffusivity;  // m2 / s
  double forced_nusselt;
  double forced_sherwood;
  bool mixed;                       // NicheMapR mixed convection
  bool free_convection_floor;       // Tracy's correlations bounded by free convection
  bool free_convection_sphere;      // sphere (else horizontal cylinder) free convection
};
ConvectionInputs prepare_convection(const Parameters& parameters, const ModelOptions& options,
                                    const BodyGeometry& geometry, const Conditions& conditions,
                                    const AirState& air);
ConvectionCoefficients convection_coefficients(const ConvectionInputs& inputs,
                                               double surface_temperature_C);

}  // namespace frog

#endif
