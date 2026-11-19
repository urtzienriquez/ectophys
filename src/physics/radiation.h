// Radiation absorbed by the body (Tracy 1976, Eq. 5) and clear-sky thermal radiation.

#ifndef ECTOPHYS_PHYSICS_RADIATION_H
#define ECTOPHYS_PHYSICS_RADIATION_H

// Q_abs (W): given per area (Tracy's Tables 4, 5, 7), or Tracy (1976) Eq. 5 term by term.
struct AbsorbedRadiation
{
    f64 solar_direct_W;    // a S A_silhouette
    f64 solar_scattered_W; // a s F A_upper
    f64 solar_reflected_W; // a r (S cos z + s) F A_lower
    f64 longwave_sky_W;    // alpha F A_upper R_sky
    f64 longwave_ground_W; // alpha F A_lower R_g
    f64 total_W;           // Q_abs
};
// epsilon sigma T^4 (Stefan-Boltzmann), W/m2: for a surface, the clear sky (its effective
// emissivity, Brunt or Brutsaert) or a black body (epsilon 1).
static f64 emitted_longwave_W_m2(f64 emissivity, f64 temperature_C);
static AbsorbedRadiation absorbed_radiation(const Parameters *pars, const BodyGeometry *geometry,
                                            Orientation orientation, const Conditions *conditions, const AirState *air);
// Every term times share, the part of the body it reaches.
static void scale_radiation(AbsorbedRadiation *radiation, f64 share);
// A share f_sub under water z deep: solar terms times (1 - f_sub) + f_sub exp(-K_d z) (Beer-Lambert),
// long-wave times 1 - f_sub; *submerged_solar_share is the solar share absorbed under water.
static AbsorbedRadiation radiation_under_water(const AbsorbedRadiation *above, f64 submerged, f64 depth_m,
                                               f64 attenuation_per_m, f64 *submerged_solar_share);
// Moves a share of the solar terms from radiation into the result (skin under water,
// skin_regions = by_medium); add_solar adds it back.
static AbsorbedRadiation split_off_solar(AbsorbedRadiation *radiation, f64 share);
static void add_solar(AbsorbedRadiation *sum, const AbsorbedRadiation *add);

#endif
