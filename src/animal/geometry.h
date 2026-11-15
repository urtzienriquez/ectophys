// Body geometry: areas, lengths and silhouettes for the "shape" parameter, from the standard
// (fully hydrated) mass, as in Tracy, for each posture.
//   allometric   power functions of the standard mass W (defaults Tracy 1976 Eqs. 8-11)
//   cylinder     from mass, density and the length/radius ratio
//   ellipsoid    from mass, density and the axis ratios
// (cylinder, ellipsoid and presets/lizard.txt: NicheMapR's ectotherm, Kearney and Porter 2020)

#ifndef ECTOPHYS_ANIMAL_GEOMETRY_H
#define ECTOPHYS_ANIMAL_GEOMETRY_H

#include "../base/types.h"

#include <assert.h>

#include "../parameters/options.h"
#include "../parameters/parameters.h"

// body_state: index into options.body_states (0: usual).
struct Posture
{
    Orientation orientation;
    u64 body_state;
};
static Posture default_posture(const ModelOptions *opts);
// the orientation in the output, as NicheMapR's POSTURE: 1 normal to the sun, 2 parallel, 0 in between
static f64 posture_code(Orientation orientation)
{
    switch (orientation)
    {
        case Orientation_average:
        {
            return 0.0;
        }
        case Orientation_normal_to_sun:
        {
            return 1.0;
        }
        case Orientation_parallel_to_sun:
        {
            return 2.0;
        }
        case Orientation_count:
        {
            assert(false && "not an orientation");
            break;
        }
    }
    return 0.0;
}

struct BodyGeometry
{
    Posture posture;
    f64 volume_m3;               // m3 (standard mass / body density)
    f64 total_area_m2;           // A_s + A_v, m2
    f64 contact_area_m2;         // A_v, touching the substrate, m2
    f64 exposed_area_m2;         // A_s, exchanging heat and vapour with the air, m2
    f64 core_area_m2;            // A_c, Tracy's imaginary plane in the core, m2
    f64 characteristic_length_m; // convection length, m (L_sv for allometric with Tracy's convection)
    f64 silhouette_normal_m2;    // largest silhouette (body normal to the beam), m2
    f64 silhouette_parallel_m2;  // smallest silhouette (body pointing at the sun), m2
    f64 silhouette_scale;        // of every silhouette in the posture (1 normally)
    f64 upper_half_area_m2;      // (A_s + A_v) / 2: receives sky radiation, m2
    f64 lower_half_area_m2;      // (A_s + A_v) / 2 - A_v: receives ground radiation, m2
    f64 conduction_radius_m;     // R of the uniform-heat-generation profile, m
    f64 ellipsoid_shape_term_m2; // a2 b2 c2 / (a2 b2 + a2 c2 + b2 c2), m2 (ellipsoid only)
    // W/K, from physics/conduction.cpp (the second for tracy_hemisphere)
    f64 core_to_skin_conductance_W_K;
    f64 substrate_to_core_hemisphere_conductance_W_K;
};

// Fails when a body state does not fit the body: exposed area > 0, exposed + contact <= total,
// silhouette <= half the visible area (a line of sight crosses the surface at least twice).
static BodyGeometry compute_body_geometry(const Parameters *pars, const ModelOptions *opts, f64 standard_mass_g);
static BodyGeometry compute_body_geometry(const Parameters *pars, const ModelOptions *opts, f64 standard_mass_g,
                                          const Posture *posture);

// Silhouette receiving the direct beam, m2 (Tracy Eq. 11 at the zenith for silhouette = zenith).
static f64 silhouette_area(const Parameters *pars, const ModelOptions *opts, const BodyGeometry *geometry,
                           f64 zenith_deg);

#endif
