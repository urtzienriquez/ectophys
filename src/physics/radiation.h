// Radiation absorbed by the body (Tracy 1976, Eq. 5) and clear-sky thermal radiation.

#ifndef ECTOPHYS_PHYSICS_RADIATION_H
#define ECTOPHYS_PHYSICS_RADIATION_H

#include "../body/geometry.h"
#include "../core/options.h"
#include "../io/environment.h"
#include "../io/parameters.h"
#include "air_properties.h"

namespace ectophys {

// Q_abs, total radiation absorbed by the animal (W).
//
// If the environment gives radiation_absorbed_W_m2 (Tracy's Q_abs per unit area, as
// in his Tables 4, 5 and 7), Q_abs = value * F * A_s. With Q_abs equal to black-body
// radiation at air temperature this is the convention Tracy used to reduce his
// convection data (net radiation = epsilon sigma F A_s (T_a^4 - T_s^4)).
//
// Otherwise Eq. 5, as printed
//   Q_abs = a1 A1 S + a2 A2 s + a3 r A3 (S + s) + a4 t A4 (S + s) + alpha (A5 R_g + A6 R_s),
// is evaluated term by term (radiation.cpp):
//   a S A_silhouette                         direct beam (Eq. 11 silhouette)
//   a s F A_upper                            scattered skylight on the upper half
//   a r (S cos z + s) F A_lower              sunlight reflected by the ground
//   alpha F [A_upper R_sky + A_lower R_g]    thermal radiation from sky and ground
// The cover fraction c hides the sky: its solar terms are multiplied by
// (1 - c + c t) and its thermal term is replaced, for the covered part, by a black
// body at air temperature. The view factor F is applied to every diffuse source so
// that an animal inside a uniform black-body enclosure absorbs what it emits
// (Eq. 6 emits epsilon sigma F A_s T_s^4).
struct AbsorbedRadiation {
  double solar_direct;     // a S A_silhouette, W
  double solar_scattered;  // a s F A_upper, W
  double solar_reflected;  // a r (S cos z + s) F A_lower, W
  double longwave_sky;     // alpha F A_upper R_sky, W
  double longwave_ground;  // alpha F A_lower R_g, W
  double total;            // Q_abs, W
};
AbsorbedRadiation absorbed_radiation(const Parameters& parameters, const ModelOptions& options,
                                     const BodyGeometry& geometry, const Conditions& conditions,
                                     const AirState& air);

// Brunt (1932) clear-sky thermal radiation, sigma T_a^4 (0.52 + 0.065 sqrt(e_mb)), W/m2,
// for the air vapour pressure e (Pa).
double brunt_sky_radiation(double temperature_air_C, double vapour_pressure_Pa);

}  // namespace ectophys

#endif
