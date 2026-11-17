// Radiation absorbed by the body (Tracy 1976, Eq. 5) and clear-sky thermal radiation.

#ifndef ECTOPHYS_PHYSICS_RADIATION_H
#define ECTOPHYS_PHYSICS_RADIATION_H

#include "../base/types.h"

#include "../animal/geometry.h"
#include "../environment/conditions.h"
#include "../parameters/options.h"
#include "../parameters/parameters.h"
#include "air_properties.h"

// Q_abs, total radiation absorbed (W).
// Given radiation_absorbed_W_m2 (Tracy's Q_abs per area, Tables 4, 5, 7): Q_abs = value F A_s.
// Otherwise Tracy (1976) Eq. 5 (p. 297, after Porter and Gates 1969), as printed:
//   Q_abs = a1 A1 S + a2 A2 s + a3 r A3 (S + s) + a4 t A4 (S + s) + alpha sigma (A5 R_g + A6 R_s)
// sky terms on the upper half of the area, ground terms on the lower half less contact (p. 300).
// Evaluated (radiation.cpp), f_sun = 1 - c + c t (cover fraction c, transmissivity t):
//   a A_sil S f_sun + a F A_upper s f_sun + a F A_lower r (S cos z + s) f_sun
//   + alpha F {A_upper [(1 - c) R_sky + c sigma T_a^4] + A_lower R_g}
// Differences: one solar absorptivity a (Tracy's 0.86, Fig. 9); the t term folded into f_sun,
// the cover radiating at T_a (p. 318); ground reflects S cos z + s (level ground); F on every
// diffuse source (so a black-body enclosure balances); no sigma in the thermal term (R_g, R_s
// are fluxes: a misprint).
struct AbsorbedRadiation
{
    f64 solar_direct_W;    // a S A_silhouette, W
    f64 solar_scattered_W; // a s F A_upper, W
    f64 solar_reflected_W; // a r (S cos z + s) F A_lower, W
    f64 longwave_sky_W;    // alpha F A_upper R_sky, W
    f64 longwave_ground_W; // alpha F A_lower R_g, W
    f64 total_W;           // Q_abs, W
};
// The longwave radiation emitted at a temperature, epsilon sigma T^4 (Stefan-Boltzmann), W/m2:
// a surface of emissivity epsilon, the clear sky with its effective emissivity (Brunt,
// Brutsaert), a black body with epsilon 1.
static f64 emitted_longwave_W_m2(f64 emissivity, f64 temperature_C);
static AbsorbedRadiation absorbed_radiation(const Parameters *pars, const ModelOptions *opts,
                                            const BodyGeometry *geometry, Orientation orientation,
                                            const Conditions *conditions, const AirState *air);
// Every term times share (the part of the body it reaches).
static void scale_radiation(AbsorbedRadiation *radiation, f64 share);
// A body a share `submerged` under water, depth_m deep (water_light = attenuated, Beer-Lambert):
// the solar terms times (1 - f_sub) + f_sub exp(-K_d z), the long-wave times 1 - f_sub (water is
// opaque to it); in *submerged_solar_share the share of the solar terms absorbed under water.
static AbsorbedRadiation radiation_under_water(const AbsorbedRadiation *above, f64 submerged, f64 depth_m,
                                               f64 attenuation_per_m, f64 *submerged_solar_share);
// The share of the solar terms moved from radiation into the radiation returned (the skin under
// water, skin_regions = by_medium), and added back.
static AbsorbedRadiation split_off_solar(AbsorbedRadiation *radiation, f64 share);
static void add_solar(AbsorbedRadiation *sum, const AbsorbedRadiation *add);

#endif
