// Body geometry: areas, lengths and silhouettes for the shape selected by the "shape"
// parameter (all shapes in geometry.cpp). The internal conductances stored here are
// computed by physics/conduction.cpp.
//   allometric   power functions of the standard weight W (coefficients as parameters;
//                defaults Tracy's 1976 Eqs. 8-11, the leopard frog; presets give other
//                species), silhouettes by Eq. 11 or as power functions of W
//   cylinder     from mass, density and the length/radius ratio
//   ellipsoid    from mass, density and the axis ratios
// (the cylinder and ellipsoid, and the allometric lizard of presets/lizard.txt, are those
// of NicheMapR's ectotherm model, Kearney and Porter 2020)
// Areas are computed once from the standard (fully hydrated) mass, as in Tracy, for each
// posture the animal can take (Posture: an orientation to the sun and a body state).

#ifndef ECTOPHYS_BODY_GEOMETRY_H
#define ECTOPHYS_BODY_GEOMETRY_H

#include "../core/types.h"

#include "../core/options.h"
#include "../io/parameters.h"

// A posture: the orientation to the sun (which silhouette receives the direct beam) and a
// body state, the index of one of options.body_states (0: usual; core/options.h).
struct Posture
{
    Orientation orientation;
    u64 body_state;
};
// The posture of the parameters (orientation, body_state).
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
    // internal conductances (W/K), from physics/conduction.h: core to exposed skin, and
    // substrate to core for tracy_hemisphere (see substrate_to_core_conductance())
    f64 core_to_skin_conductance;
    f64 substrate_to_core_hemisphere;
};

// In the posture of the parameters, or in a given posture. A body state multiplies the
// exposed and contact areas and the silhouettes (BodyState); the areas that receive
// radiation follow the visible area (exposed plus contact), and the internal conductances
// the new areas. Fails (core/errors.h) when a body state does not fit the body: the
// exposed area must stay positive, exposed plus contact at most the total area, and a
// silhouette at most half the visible area (every line of sight through the body crosses
// its surface at least twice).
static BodyGeometry compute_body_geometry(const Parameters *parameters, const ModelOptions *options,
                                          f64 standard_mass_g);
static BodyGeometry compute_body_geometry(const Parameters *parameters, const ModelOptions *options,
                                          f64 standard_mass_g, const Posture *posture);

// Silhouette area receiving the direct beam, m2: Tracy's Eq. 11 at the zenith angle for
// allometric with silhouette = zenith, otherwise the area for the orientation of the posture.
static f64 silhouette_area(const Parameters *parameters, const ModelOptions *options, const BodyGeometry *geometry,
                           f64 zenith_deg);

#endif
