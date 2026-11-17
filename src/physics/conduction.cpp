#include "conduction.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <math.h>

#include "constants.h"

// Tracy's shape factor (m), hollow hemisphere (Fig. 2): S = [2 pi A_in A_out / (A_out - A_in)]^(1/2)
static f64 hemisphere_shape_factor(f64 inner_area, f64 outer_area)
{
    if (!(inner_area > 0.0 && outer_area > inner_area))
    {
        fail("tracy_hemisphere conduction needs 0 < A_v < A_c < A_s; check area_core_coefficient_cm2 "
             "or use conduction = uniform_heat_generation");
        return {};
    }
    return sqrt(2.0 * pi * inner_area * outer_area / (outer_area - inner_area));
}

static f64 core_to_skin_conductance(const Parameters *pars, const ModelOptions *opts, const BodyGeometry *geometry)
{
    const f64 k = pars->tissue_conductivity_W_m_K;
    if (opts->conduction == Conduction_tracy_hemisphere)
    {
        // Tracy Eqs. 6-7: K_cs = J [2 pi A_c A_s / (A_s - A_c)]^(1/2) k_t, J = 2.4 (Eqs. 12-13),
        // A_c fitted (geometry.cpp)
        const f64 J = pars->conduction_correction;
        return J * hemisphere_shape_factor(geometry->core_area_m2, geometry->exposed_area_m2) * k;
    }
    // uniform heat generation G (Bird, Stewart and Lightfoot 1960): T_c - T_s = G R^2 / (n k_t),
    // n = 4 cylinder, 6 sphere, so K_cs = G V / (T_c - T_s) = n k_t V / R^2; ellipsoid (NicheMapR):
    // K_cs = 2 k_t V / S2,  S2 = a2 b2 c2 / (a2 b2 + a2 c2 + b2 c2)
    const f64 R = geometry->conduction_radius_m;
    if (opts->shape == Shape_ellipsoid)
    {
        return 2.0 * k * geometry->volume_m3 / geometry->ellipsoid_shape_term_m2;
    }
    const bool sphere = opts->shape == Shape_allometric && opts->shape_solid == ShapeSolid_sphere;
    if (sphere)
    {
        return 6.0 * k * geometry->volume_m3 / (R * R); // sphere
    }
    return 4.0 * k * geometry->volume_m3 / (R * R); // cylinder
}

static f64 substrate_to_core_hemisphere_conductance(const Parameters *pars, const ModelOptions *opts,
                                                    const BodyGeometry *geometry)
{
    if (opts->conduction != Conduction_tracy_hemisphere || geometry->contact_area_m2 == 0.0)
    {
        return 0.0; // (no contact: no conduction, K_vc -> 0 as A_v -> 0)
    }
    const f64 k = pars->tissue_conductivity_W_m_K;
    const f64 J = pars->conduction_correction;
    // Tracy Eq. 7: K_vc = (J / 2) [2 pi A_v A_c / (A_c - A_v)]^(1/2) k_t; half the contact area at
    // the substrate temperature, half at the core (p. 298)
    return 0.5 * J * hemisphere_shape_factor(geometry->contact_area_m2, geometry->core_area_m2) * k;
}

static f64 substrate_to_core_conductance(const Parameters *pars, const ModelOptions *opts, const BodyGeometry *geometry,
                                         f64 substrate_conductivity_W_m_K)
{
    if (opts->conduction == Conduction_tracy_hemisphere)
    {
        return geometry->substrate_to_core_hemisphere_conductance_W_K;
    }
    // a substrate layer of depth d (NicheMapR): K_vc = A_v k_sub / d
    return geometry->contact_area_m2 * substrate_conductivity_W_m_K / pars->substrate_depth_m;
}
