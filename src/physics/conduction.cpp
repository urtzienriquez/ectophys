#include "conduction.h"
#include "../core/types.h"
#include "../core/errors.h"

#include <math.h>

#include "constants.h"

// Tracy's shape factor (m) for conduction between two areas, a hollow hemisphere (Fig. 2):
//   S = [2 pi A_inner A_outer / (A_outer - A_inner)]^(1/2)
static f64 hemisphere_shape_factor(f64 inner_area, f64 outer_area)
{
    if (!(inner_area > 0.0 && outer_area > inner_area))
    {
        fail("tracy_hemisphere conduction needs 0 < A_v < A_c < A_s; check area_core_coefficient "
             "or use conduction = uniform_heat_generation");
        return {};
    }
    return sqrt(2.0 * pi * inner_area * outer_area / (outer_area - inner_area));
}

static f64 core_to_skin_conductance(const Parameters *p, const ModelOptions *o, const BodyGeometry *g)
{
    const f64 k = p->tissue_conductivity_W_m_K;
    if (o->conduction == Conduction_tracy_hemisphere)
    {
        // Tracy Eqs. 6 and 7, as printed: the conduction from the core to the exposed skin is
        //   J [2 pi A_c A_s / (A_s - A_c)]^(1/2) k_t (T_c - T_s)
        // evaluated as printed, as a conductance: K_cs = J [2 pi A_c A_s / (A_s - A_c)]^(1/2) k_t,
        // with J = 2.4 (Eqs. 12 and 13) and A_c fitted (geometry.cpp)
        const f64 j = p->conduction_correction;
        return j * hemisphere_shape_factor(g->core_area, g->exposed_area) * k;
    }
    // Conduction_uniform_heat_generation (Bird, Stewart and Lightfoot 1960, as cited in
    // NicheMapR; the ellipsoid of NicheMapR's ectotherm model):
    // with uniform heat generation G (W/m3) the profile is parabolic,
    //   T_c - T_s = G R^2 / (n k_t),  n = 4 (cylinder), 6 (sphere),
    // and all the heat, G V, crosses the skin, so K_cs = G V / (T_c - T_s) = n k_t V / R^2;
    // for the ellipsoid T_c - T_s = G S2 / (2 k_t), so K_cs = 2 k_t V / S2,
    //   S2 = a2 b2 c2 / (a2 b2 + a2 c2 + b2 c2)
    const f64 r = g->conduction_radius;
    if (o->shape == Shape_ellipsoid)
        return 2.0 * k * g->volume / g->ellipsoid_shape_term;
    const bool sphere = o->shape == Shape_allometric && o->shape_solid == ShapeSolid_sphere;
    if (sphere)
        return 6.0 * k * g->volume / (r * r); // as a sphere
    return 4.0 * k * g->volume / (r * r);     // as a cylinder
}

static f64 substrate_to_core_hemisphere_conductance(const Parameters *p, const ModelOptions *o, const BodyGeometry *g)
{
    if (o->conduction != Conduction_tracy_hemisphere)
        return 0.0;
    const f64 k = p->tissue_conductivity_W_m_K;
    const f64 j = p->conduction_correction;
    // Tracy Eq. 7, as printed: the conduction from the substrate to the core is
    //   1/2 J [2 pi A_v A_c / (A_c - A_v)]^(1/2) k_t (T_v - T_c)
    // evaluated as printed, as a conductance: K_vc = (J / 2) [2 pi A_v A_c / (A_c - A_v)]^(1/2) k_t;
    // the 1/2 because half of the contact area is taken at the substrate temperature and
    // half at the core (p. 298)
    return 0.5 * j * hemisphere_shape_factor(g->contact_area, g->core_area) * k;
}

static f64 substrate_to_core_conductance(const Parameters *p, const ModelOptions *o, const BodyGeometry *g,
                                         f64 substrate_conductivity_W_m_K)
{
    if (o->conduction == Conduction_tracy_hemisphere)
        return g->substrate_to_core_hemisphere;
    // conduction through the contact area into a layer of substrate of depth d (NicheMapR's
    // ectotherm model):
    //   K_vc = A_v k_sub / d
    return g->contact_area * substrate_conductivity_W_m_K / p->substrate_depth_m;
}
