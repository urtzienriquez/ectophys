// Body geometry: areas, lengths and silhouettes for the "shape" parameter, from the standard
// (fully hydrated) mass, as in Tracy, for each posture.
//   allometric   power functions of the standard mass W (defaults Tracy 1976 Eqs. 8-11)
//   cylinder     from mass, density and the length/radius ratio
//   ellipsoid    from mass, density and the axis ratios
// (cylinder, ellipsoid and presets/lizard.txt: NicheMapR's ectotherm, Kearney and Porter 2020)

#ifndef ECTOPHYS_ANIMAL_GEOMETRY_H
#define ECTOPHYS_ANIMAL_GEOMETRY_H

#include "../base/types.h"

#include "../parameters/options.h"
#include "../parameters/parameters.h"

// body_state: index into options.body_states (0: usual).
struct Posture
{
    Orientation orientation;
    u64 body_state;
};
static Posture default_posture(const Parameters *parameters, const ModelOptions *options);

struct BodyGeometry
{
    Posture posture;
    f64 volume;                // m3 (standard mass / body density)
    f64 total_area;            // A_s + A_v, m2
    f64 contact_area;          // A_v, touching the substrate, m2
    f64 exposed_area;          // A_s, exchanging heat and vapour with the air, m2
    f64 core_area;             // A_c, Tracy's imaginary plane in the core, m2
    f64 characteristic_length; // convection length, m (L_sv for allometric with Tracy's convection)
    f64 silhouette_normal;     // largest silhouette (body normal to the beam), m2
    f64 silhouette_parallel;   // smallest silhouette (body pointing at the sun), m2
    f64 silhouette_scale;      // of every silhouette in the posture (1 normally)
    f64 upper_half_area;       // (A_s + A_v) / 2: receives sky radiation, m2
    f64 lower_half_area;       // (A_s + A_v) / 2 - A_v: receives ground radiation, m2
    f64 conduction_radius;     // R of the uniform-heat-generation profile, m
    f64 ellipsoid_shape_term;  // a2 b2 c2 / (a2 b2 + a2 c2 + b2 c2), m2 (ellipsoid only)
    // W/K, from physics/conduction.cpp (the second for tracy_hemisphere)
    f64 core_to_skin_conductance;
    f64 substrate_to_core_hemisphere;
};

// Fails when a body state does not fit the body: exposed area > 0, exposed + contact <= total,
// silhouette <= half the visible area (a line of sight crosses the surface at least twice).
static BodyGeometry compute_body_geometry(const Parameters *parameters, const ModelOptions *options,
                                          f64 standard_mass_g);
static BodyGeometry compute_body_geometry(const Parameters *parameters, const ModelOptions *options,
                                          f64 standard_mass_g, const Posture *posture);

// Silhouette receiving the direct beam, m2 (Tracy Eq. 11 at the zenith for silhouette = zenith).
static f64 silhouette_area(const Parameters *parameters, const ModelOptions *options, const BodyGeometry *geometry,
                           f64 zenith_deg);

#endif
