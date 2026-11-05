#include "geometry.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <math.h>

#include "../physics/conduction.h"
#include "../physics/constants.h"

// Tracy 1976 Eq. 11 (p. 300), z = angle (deg) between the beam and the frontal-plane normal:
//   [A_silo / (A_s + A_v)] 100 = 1.38171e-6 z^4 - 1.93335e-4 z^3 + 4.75761e-3 z^2 - 0.167912 z + 45.8228
// coefficients from silhouette_polynomial in increasing powers, z limited to 0-90.
static f64 tracy_silhouette_percent(const Parameters *p, f64 zenith_deg)
{
    const f64 z = minimum(maximum(zenith_deg, 0.0), 90.0);
    f64 percent = 0.0, power = 1.0;
    for (u64 coefficient_index = 0; coefficient_index < p->silhouette_polynomial.count; ++coefficient_index)
    {
        f64 coefficient = p->silhouette_polynomial.values[coefficient_index];
        percent += coefficient * power;
        power *= z;
    }
    return percent;
}

static Posture default_posture(const Parameters *p, const ModelOptions *o)
{
    Posture posture = {};
    (void)*p;
    posture.orientation = o->orientation;
    posture.body_state = o->body_state;
    return posture;
}

static BodyGeometry compute_body_geometry(const Parameters *p, const ModelOptions *o, f64 standard_mass_g)
{
    const Posture posture = default_posture(p, o);
    return compute_body_geometry(p, o, standard_mass_g, &posture);
}

static BodyGeometry compute_body_geometry(const Parameters *p, const ModelOptions *o, f64 standard_mass_g,
                                          const Posture *posture)
{
    if (!(standard_mass_g > 0.0 && isfinite(standard_mass_g)))
    {
        fail("the body mass must be positive and finite: %g g", standard_mass_g);
        return {};
    }
    BodyGeometry g = {};
    g.posture = *posture;
    g.silhouette_scale = 1.0;
    const f64 w = standard_mass_g;
    const f64 cm2 = square_metres_per_square_centimetre;
    g.volume = w * kilograms_per_gram / p->body_density_kg_m3;
    const f64 cube_root_volume = cbrt(g.volume);
    const f64 sphere_radius = cbrt(0.75 * g.volume / pi); // V = 4/3 pi R^3

    if (o->shape == Shape_allometric)
    {
        // W in g, areas in cm2; defaults Tracy 1976:
        //   Eq. 9:  (A_s + A_v) = 12.39 W^0.559 (Fig. 5 gives 12.79 W^0.606, excised skins)
        //   Eq. 8:  A_v = 0.425 W^0.85
        //   Eq. 10: L_sv = 2.68 W^0.288 (cm)
        g.total_area = p->area_total_coefficient * pow(w, p->area_total_exponent) * cm2;
        g.contact_area = p->area_contact_coefficient * pow(w, p->area_contact_exponent) * cm2;
        // the length each convection correlation was fitted with
        g.characteristic_length =
            o->convection == Convection_tracy_frog
                ? p->snout_vent_coefficient * pow(w, p->snout_vent_exponent) * metres_per_centimetre
                : cube_root_volume;
        if (o->silhouette == Silhouette_allometric)
        {
            // A_normal = a W^b, A_parallel = c W^d (lizard: 3.798 W^0.683, 0.694 W^0.743;
            // Porter and Tracy 1984, via NicheMapR)
            if (!(p->silhouette_normal_coefficient > 0.0 && p->silhouette_parallel_coefficient > 0.0))
            {
                fail("silhouette = allometric needs silhouette_normal_coefficient and "
                     "silhouette_parallel_coefficient (> 0)");
                return {};
            }
            g.silhouette_normal = p->silhouette_normal_coefficient * pow(w, p->silhouette_normal_exponent) * cm2;
            g.silhouette_parallel = p->silhouette_parallel_coefficient * pow(w, p->silhouette_parallel_exponent) * cm2;
        }
        else
        {
            // Eq. 11 at z = 0 (normal to the beam) and z = 90 (parallel)
            g.silhouette_normal = tracy_silhouette_percent(p, 0.0) / 100.0 * g.total_area;
            g.silhouette_parallel = tracy_silhouette_percent(p, 90.0) / 100.0 * g.total_area;
        }
        // sphere, V = 4/3 pi R^3, or cylinder of length 4 R, V = 4 pi R^3 (NicheMapR's lizard)
        g.conduction_radius = o->shape_solid == ShapeSolid_sphere ? sphere_radius : cbrt(g.volume / (4.0 * pi));
    }
    else if (o->shape == Shape_cylinder)
    {
        // V = pi R^2 L, L = 2 R b: A = 2 pi R^2 + 2 pi R L, A_normal = 2 R L, A_parallel = pi R^2
        const f64 radius = cbrt(g.volume / (pi * p->shape_ratio_b * 2.0));
        const f64 length = 2.0 * radius * p->shape_ratio_b;
        g.total_area = 2.0 * pi * radius * radius + 2.0 * pi * radius * length;
        g.contact_area = p->area_contact_fraction * g.total_area;
        g.characteristic_length = length;
        g.silhouette_normal = 2.0 * radius * length;
        g.silhouette_parallel = pi * radius * radius;
        g.conduction_radius = radius;
    }
    else
    { // Shape_ellipsoid
        // V = 4/3 pi a b c; surface area (Thomsen's approximation, via NicheMapR):
        //   A = 4 pi [((a b)^p + (a c)^p + (b c)^p) / 3]^(1/p), p = 1.6075
        const f64 a = cbrt(0.75 * g.volume / (pi * p->shape_ratio_b * p->shape_ratio_c));
        const f64 b = a * p->shape_ratio_b;
        const f64 c = a * p->shape_ratio_c;
        const f64 power = 1.6075;
        g.total_area = 4.0 * pi * pow((pow(a * b, power) + pow(a * c, power) + pow(b * c, power)) / 3.0, 1.0 / power);
        g.contact_area = p->area_contact_fraction * g.total_area;
        // semi-axes s1 >= s2 >= s3: silhouettes pi s1 s2 (normal) and pi s2 s3 (parallel)
        f64 axes[3] = {a, b, c};
        sort_increasing(axes, 3);
        swap(&axes[0], &axes[2]);
        g.silhouette_normal = pi * axes[0] * axes[1];
        g.silhouette_parallel = pi * axes[1] * axes[2];
        g.characteristic_length = minimum(axes[2], cube_root_volume);
        const f64 a2 = a * a, b2 = b * b, c2 = c * c;
        g.ellipsoid_shape_term = a2 * b2 * c2 / (a2 * b2 + a2 * c2 + b2 * c2);
        g.conduction_radius = axes[2];
    }
    if (p->convection_length_m > 0.0)
        g.characteristic_length = p->convection_length_m;

    g.exposed_area = g.total_area - g.contact_area;
    if (!(g.exposed_area > 0.0))
    {
        fail("contact area must be smaller than total area");
        return {};
    }
    // A_c, Tracy's "imaginary plane in the frog's core": no equation in Tracy; default
    // 3.1 W^(2/3) cm2, fitted to his Table 3
    g.core_area = p->area_core_coefficient * pow(w, p->area_core_exponent) * cm2;
    // Tracy p. 300, sky to the upper half, ground to the lower half less contact. As printed:
    //   A_upper = (A_s + A_v)/0.5,  A_lower = [(A_s + A_v)/0.5] - A_v
    // evaluated as the halves the text says: (A_s + A_v) / 2 and (A_s + A_v) / 2 - A_v
    g.upper_half_area = 0.5 * g.total_area;
    g.lower_half_area = maximum(0.5 * g.total_area - g.contact_area, 0.0);

    // body state factors: A_v' = f_contact A_v; A_s' = f_exposed A_s, or (A_s + A_v) - A_v' if
    // not given; A_vis = A_s' + A_v'; silhouettes x f_silhouette, or x A_vis / (A_s + A_v)
    if (posture->body_state >= o->body_state_count)
    {
        fail("a posture with an unknown body state");
        return {};
    }
    const BodyState *state = &o->body_states[posture->body_state];
    if (!body_state_unchanged(state))
    {
        const bool exposed_given = !isnan(state->exposed);
        const f64 normal_visible = exposed_given ? g.exposed_area + g.contact_area : g.total_area;
        g.contact_area *= state->contact;
        g.exposed_area = exposed_given ? state->exposed * g.exposed_area : g.total_area - g.contact_area;
        const f64 visible = exposed_given ? g.exposed_area + g.contact_area : g.total_area;
        if (!(g.exposed_area > 0.0 && g.contact_area >= 0.0 && visible <= g.total_area * (1.0 + 1e-12)))
        {
            fail("body state %s: the exposed area must stay positive and the exposed plus contact area at most the "
                 "total area",
                 state->name);
            return {};
        }
        g.silhouette_scale = isnan(state->silhouette) ? visible / normal_visible : state->silhouette;
        g.upper_half_area = 0.5 * visible;
        g.lower_half_area = maximum(0.5 * visible - g.contact_area, 0.0);
        const f64 largest =
            (orientation_matters(o) ? g.silhouette_normal : tracy_silhouette_percent(p, 0.0) / 100.0 * g.total_area) *
            g.silhouette_scale;
        if (largest > 0.5 * visible * (1.0 + 1e-12))
        {
            fail("body state %s: the silhouette would be more than half the visible area of the body (a smaller "
                 "silhouette factor)",
                 state->name);
            return {};
        }
    }

    g.core_to_skin_conductance = core_to_skin_conductance(p, o, &g);
    g.substrate_to_core_hemisphere = substrate_to_core_hemisphere_conductance(p, o, &g);
    return g;
}

static f64 silhouette_area(const Parameters *p, const ModelOptions *o, const BodyGeometry *g, f64 zenith_deg)
{
    f64 area;
    if (!orientation_matters(o))
    { // silhouette = zenith
        area = tracy_silhouette_percent(p, zenith_deg) / 100.0 * g->total_area;
    }
    else if (g->posture.orientation == Orientation_normal_to_sun)
    {
        area = g->silhouette_normal;
    }
    else if (g->posture.orientation == Orientation_parallel_to_sun)
    {
        area = g->silhouette_parallel;
    }
    else
    { // Orientation_average
        area = 0.5 * (g->silhouette_normal + g->silhouette_parallel);
    }
    return area * g->silhouette_scale;
}
