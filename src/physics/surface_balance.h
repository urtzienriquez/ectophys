// Energy balance of the exposed body surface (Tracy 1976, Eq. 6), solved for the surface
// temperature. It puts together the terms of the other physics modules: absorbed
// radiation (radiation.h), conduction from the core (conduction.h), convection
// (convection.h) and evaporation from the skin and the eyes (evaporation.h).

#ifndef ECTOPHYS_PHYSICS_SURFACE_BALANCE_H
#define ECTOPHYS_PHYSICS_SURFACE_BALANCE_H

#include <limits>

#include "../body/geometry.h"
#include "../core/options.h"
#include "../io/environment.h"
#include "../io/parameters.h"
#include "convection.h"
#include "evaporation.h"
#include "radiation.h"

namespace frog {

// Terms of the exposed-surface energy balance, Eq. 6:
//   Q_abs + J [2 pi A_c A_s / (A_s - A_c)]^(1/2) k_t (T_c - T_s)
//     = epsilon sigma A_s F T_s^4 + h_c A_s (T_s - T_a) + L h_D A_s (rho_s - rho_a)
struct SurfaceBalance {
  double surface_temperature_C;       // T_s
  double absorbed;                    // Q_abs, W
  double conducted_from_core;         // W
  double emitted;                     // epsilon sigma A_s F T_s^4, W
  double convected;                   // h_c A_s (T_s - T_a), W
  double evaporative_heat;            // L h_D A_s (rho_s - rho_a), W
  double cutaneous_water_loss;        // m_a = h_D A_s (rho_s - rho_a), kg / s (Eq. 3)
  double ocular_water_loss;           // eyes (NicheMapR), kg / s
  double skin_relative_humidity;      // percent
  ConvectionCoefficients convection;
  AbsorbedRadiation radiation;
};

// The parts of Eq. 6 that do not depend on T_s, for a given environment, core
// temperature and body water potential.
struct SurfaceBalanceInputs {
  AbsorbedRadiation radiation;
  ConvectionInputs convection;
  double core_temperature_C;
  double air_temperature_C;
  double substrate_temperature_C;
  double core_to_surface_conductance;  // W / K
  double emission_factor;              // epsilon sigma A_s F, W / K4
  double exposed_area;                 // A_s, m2
  EvaporationInputs evaporation;
};
SurfaceBalanceInputs prepare_surface_balance(const Parameters& parameters,
                                             const ModelOptions& options,
                                             const BodyGeometry& geometry,
                                             const Conditions& conditions,
                                             const AirState& air,
                                             double core_temperature_C,
                                             double body_water_potential_J_kg);
SurfaceBalance evaluate_surface_balance(const SurfaceBalanceInputs& inputs,
                                        double surface_temperature_C);
// Solves Eq. 6 for T_s. With a guess (for example the T_s of the previous solve) the
// root is searched near it, which takes about half the evaluations; with none (NaN) it
// is searched in a wide bracket around the core, air and substrate temperatures.
SurfaceBalance solve_surface_balance(const SurfaceBalanceInputs& inputs,
                                     double surface_temperature_guess_C =
                                         std::numeric_limits<double>::quiet_NaN());

}  // namespace frog

#endif
