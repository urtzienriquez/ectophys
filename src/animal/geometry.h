// Body geometry (areas, lengths, silhouettes) from the standard (fully hydrated) mass: allometric
// (Tracy 1976 Eqs. 8-11), or a cylinder or ellipsoid (NicheMapR's ectotherm, Kearney and Porter 2020).

#ifndef ECTOPHYS_ANIMAL_GEOMETRY_H
#define ECTOPHYS_ANIMAL_GEOMETRY_H

struct BodyGeometry
{
    f64 volume_m3;               // standard mass / body density
    f64 total_area_m2;           // A_s + A_v
    f64 contact_area_m2;         // A_v, touching the substrate
    f64 exposed_area_m2;         // A_s, exchanging heat and vapour with the air
    f64 core_area_m2;            // A_c, Tracy's imaginary plane in the core
    f64 characteristic_length_m; // convection length (L_sv for allometric with Tracy's convection)
    f64 silhouette_normal_m2;    // largest silhouette (body normal to the beam)
    f64 silhouette_parallel_m2;  // smallest silhouette (body pointing at the sun)
    f64 silhouette_scale;        // body state factor on every silhouette (1: usual)
    f64 upper_half_area_m2;      // (A_s + A_v) / 2: receives sky radiation
    f64 lower_half_area_m2;      // (A_s + A_v) / 2 - A_v: receives ground radiation
    f64 conduction_radius_m;     // R of the uniform-heat-generation profile
    f64 ellipsoid_shape_term_m2; // a2 b2 c2 / (a2 b2 + a2 c2 + b2 c2) (ellipsoid only)
    // physics/conduction.cpp (the second for tracy_hemisphere)
    f64 core_to_skin_conductance_W_K;
    f64 substrate_to_core_hemisphere_conductance_W_K;
};

static bool allometric_sphere(const Parameters *pars)
{
    return pars->shape == Shape_allometric && pars->shape_solid == ShapeSolid_sphere;
}
static bool orientation_matters(const Parameters *pars)
{
    return pars->shape != Shape_allometric || pars->silhouette != Silhouette_zenith;
}
// Fails when a body state does not fit the body: exposed area > 0, exposed + contact <= total,
// silhouette <= half the visible area (a line of sight crosses the surface at least twice).
static BodyGeometry compute_body_geometry(const Parameters *pars, f64 standard_mass_g, const BodyState *state);

// Silhouette receiving the direct beam (Tracy Eq. 11 at the zenith for silhouette = zenith).
static f64 silhouette_area(const Parameters *pars, const BodyGeometry *geometry, Orientation orientation,
                           f64 zenith_deg);

#endif
