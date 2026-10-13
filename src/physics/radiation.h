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
// Otherwise Eq. 5 is computed from the components of the radiation.
// Tracy (1976) Eq. 5, as printed (p. 297, after Porter and Gates 1969):
//   Q_abs = sum_i a_i A_i R_i
//         = a1 A1 S + a2 A2 s + a3 r A3 (S + s) + a4 t A4 (S + s) + alpha sigma (A5 R_g + A6 R_s)
// with A_i "the areas of incidence for radiant fluxes", a_i "the mean frog surface
// absorptivities", r the reflectivity of the substrate and t "the transmissivity of the
// vegetational canopy to direct and scattered sunlight" (Symbols, pp. 324-325); the areas
// are described in "Other areas" (p. 300): the sky (scattered, transmitted and thermal)
// on the upper half of the total area, the ground (thermal and reflected) on the lower
// half less the contact area.
// Evaluated here, term by term (radiation.cpp):
//   a A_sil S f_sun                                 direct beam, A1 = the silhouette (Eq. 11)
//   a F A_upper s f_sun                             scattered skylight, A2 = A_upper
//   a F A_lower r (S cos z + s) f_sun               reflected by the ground, A3 = A_lower
//   alpha F {A_upper [(1 - c) R_sky + c sigma T_a^4] + A_lower R_g}   thermal, A6 = A_upper, A5 = A_lower
// with f_sun = 1 - c + c t, c the fraction of the sky hidden by the cover and t its
// transmissivity. Differences from the printed form:
//   - one solar absorptivity a (Tracy measured one, 0.86, Fig. 9) for a1 to a4;
//   - the transmitted term a4 t A4 (S + s) is not a separate term: every solar term is
//     multiplied by f_sun, and the covered part of the sky radiates as a black body at air
//     temperature (Tracy, p. 318);
//   - the ground reflects S cos z + s, the sunlight on level ground (S is the beam normal
//     to the sun), where Tracy writes S + s;
//   - the view factor F multiplies every diffuse source (Tracy uses F only in the emission
//     of Eq. 6, epsilon sigma F A_s T_s^4), so that an animal inside a uniform black-body
//     enclosure absorbs what it emits;
//   - no sigma in the thermal term: R_g and R_s are fluxes (Symbols: cal / (cm2 min)), and
//     Tracy's own R_s (Brunt) already contains sigma T_a^4, so the printed sigma is taken as
//     a misprint.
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

// Brunt (1932) clear-sky thermal radiation, as Tracy used it:
//   R_s = sigma T_a^4 (0.52 + 0.065 sqrt(e_a)),  e_a in mb
// evaluated as printed, in W/m2, for the air vapour pressure given in Pa (/ 100 -> mb).
double brunt_sky_radiation(double temperature_air_C, double vapour_pressure_Pa);
// Brutsaert's (1975) clear sky as printed by Tracy (1982, Eq. D8), W/m2.
double brutsaert_sky_radiation(double temperature_air_C, double vapour_pressure_Pa);

}  // namespace ectophys

#endif
