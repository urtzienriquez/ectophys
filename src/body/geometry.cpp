#include "geometry.h"
#include "../core/types.h"
#include "../core/errors.h"

#include <math.h>
#include <string>

#include "../physics/conduction.h"
#include "../physics/constants.h"

// Tracy Eq. 11, the silhouette receiving the direct beam as a percent of A_s + A_v, at the
// angle z (deg) between the beam and the normal to the frog's frontal plane. As printed
// (p. 300):
//   [A_silo / (A_s + A_v)] 100 = 1.38171e-6 z^4 - 1.93335e-4 z^3 + 4.75761e-3 z^2
//                                - 0.167912 z + 45.8228
// evaluated as printed, in increasing powers, with the coefficients of
// silhouette_polynomial and z limited to 0-90 deg:
//   100 A_sil / (A_s + A_v) = c0 + c1 z + c2 z^2 + c3 z^3 + c4 z^4
static f64 tracy_silhouette_percent(const Parameters *p, f64 zenith_deg)
{
    const f64 z = minimum(maximum(zenith_deg, 0.0), 90.0);
    f64 percent = 0.0, power = 1.0;
    for (f64 coefficient : p->silhouette_polynomial)
    {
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
    BodyGeometry g = {};
    g.posture = *posture;
    g.silhouette_scale = 1.0;
    const f64 w = standard_mass_g;
    const f64 cm2 = square_metres_per_square_centimetre;
    // volume from the standard mass and the body density: V = W / rho
    g.volume = w * kilograms_per_gram / p->body_density_kg_m3;
    const f64 cube_root_volume = cbrt(g.volume);
    const f64 sphere_radius = cbrt(0.75 * g.volume / pi); // V = 4/3 pi R^3

    if (o->shape == Shape_allometric)
    {
        // power functions of the standard mass W (g), in cm2 and cm, then in m2 and m. The
        // defaults are Tracy's Eqs. 8-10, evaluated as printed:
        //   Eq. 9:  (A_s + A_v) = 12.39 W^0.559, castings in the sitting posture (Tracy's Fig. 5
        //           gives instead 12.79 W^0.606, the excised skins of four ranid frogs)
        //   Eq. 8:  A_v = 0.425 W^0.85
        //   Eq. 10: L_sv = 2.68 W^0.288 (cm), the convection length of Tracy's correlations
        // (presets/lizard.txt gives the desert iguana of NicheMapR's ectotherm model)
        g.total_area = p->area_total_coefficient * pow(w, p->area_total_exponent) * cm2;
        g.contact_area = p->area_contact_coefficient * pow(w, p->area_contact_exponent) * cm2;
        // the length the convection correlations were fitted with: L_sv for Tracy's, V^(1/3) for
        // the mixed convection
        g.characteristic_length =
            o->convection == Convection_tracy_frog
                ? p->snout_vent_coefficient * pow(w, p->snout_vent_exponent) * metres_per_centimetre
                : cube_root_volume;
        if (o->silhouette == Silhouette_allometric)
        {
            // A_normal = a W^b, A_parallel = c W^d (the lizard: 3.798 W^0.683 and 0.694 W^0.743,
            // Porter and Tracy 1984, as cited in NicheMapR)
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
            // Eq. 11 at z = 0 (body normal to the beam) and z = 90 (parallel to it); with
            // silhouette = zenith, silhouette_area() evaluates it at the zenith angle instead
            g.silhouette_normal = tracy_silhouette_percent(p, 0.0) / 100.0 * g.total_area;
            g.silhouette_parallel = tracy_silhouette_percent(p, 90.0) / 100.0 * g.total_area;
        }
        // the radius of the solid in conduction = uniform_heat_generation: a sphere,
        // V = 4/3 pi R^3, or a cylinder of length 4 R, V = 4 pi R^3 (the lizard of NicheMapR's
        // ectotherm model)
        g.conduction_radius = o->shape_solid == ShapeSolid_sphere ? sphere_radius : cbrt(g.volume / (4.0 * pi));
    }
    else if (o->shape == Shape_cylinder)
    {
        // V = pi R^2 L with L = 2 R b (b = shape_ratio_b): R = (V / (2 pi b))^(1/3);
        //   A = 2 pi R^2 + 2 pi R L,  A_normal = 2 R L,  A_parallel = pi R^2;  A_v = f_contact A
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
        // semi-axes a, b = a shape_ratio_b, c = a shape_ratio_c with V = 4/3 pi a b c;
        // Knud Thomsen's approximation of the surface area, p = 1.6075 (as cited in NicheMapR):
        //   A = 4 pi [((a b)^p + (a c)^p + (b c)^p) / 3]^(1/p)
        // and the term of the conduction (conduction.cpp) S2 = a2 b2 c2 / (a2 b2 + a2 c2 + b2 c2)
        const f64 a = cbrt(0.75 * g.volume / (pi * p->shape_ratio_b * p->shape_ratio_c));
        const f64 b = a * p->shape_ratio_b;
        const f64 c = a * p->shape_ratio_c;
        const f64 power = 1.6075; // Knud Thomsen's approximation of the surface area
        g.total_area = 4.0 * pi * pow((pow(a * b, power) + pow(a * c, power) + pow(b * c, power)) / 3.0, 1.0 / power);
        g.contact_area = p->area_contact_fraction * g.total_area;
        // The view along an axis is pi times the other two semi-axes. With the semi-axes sorted,
        // s1 >= s2 >= s3, the largest silhouette (the body normal to the beam) is pi s1 s2 and
        // the smallest (pointing at the sun) pi s2 s3: a cold animal turns normal to the sun to
        // warm up, which shows it its largest view. The convection length is the smallest
        // semi-axis, at most V^(1/3).
        f64 axes[3] = {a, b, c};
        sort_increasing(axes, 3);
        swap(&axes[0], &axes[2]); // largest first
        g.silhouette_normal = pi * axes[0] * axes[1];
        g.silhouette_parallel = pi * axes[1] * axes[2];
        g.characteristic_length = minimum(axes[2], cube_root_volume);
        const f64 a2 = a * a, b2 = b * b, c2 = c * c;
        g.ellipsoid_shape_term = a2 * b2 * c2 / (a2 * b2 + a2 * c2 + b2 * c2);
        g.conduction_radius = axes[2];
    }
    if (p->convection_length_m > 0.0)
        g.characteristic_length = p->convection_length_m;

    // A_s = (A_s + A_v) - A_v
    g.exposed_area = g.total_area - g.contact_area;
    if (g.exposed_area <= 0.0)
    {
        fail("contact area must be smaller than total area");
        return {};
    }
    // A_c, "the surface area of an imaginary plane in the frog's core": no equation in
    // Tracy; A_c = 3.1 W^(2/3) cm2, fitted to his Table 3 (parameters.h)
    g.core_area = p->area_core_coefficient * pow(w, p->area_core_exponent) * cm2;
    // Tracy's "other areas" (p. 300): diffuse sky sources radiate to the upper half of the
    // body, the ground to the lower half less the contact area. As printed:
    //   "the upper one-half of the animal's total area, (A_s + A_v)/0.5", and
    //   "the lower one-half ... less the surface that comes in contact with the substrate,
    //   [(A_s + A_v)/0.5] - A_v"
    // Dividing by 0.5 doubles the area, which contradicts "one-half"; evaluated as halves:
    //   A_upper = (A_s + A_v) / 2,  A_lower = (A_s + A_v) / 2 - A_v
    g.upper_half_area = 0.5 * g.total_area;
    g.lower_half_area = maximum(0.5 * g.total_area - g.contact_area, 0.0);

    // the body state (core/options.h, BodyState), as factors on the usual body:
    //   A_v' = f_contact A_v
    //   A_s' = f_exposed A_s, or, when exposed is not given, the skin not in contact,
    //          A_s' = (A_s + A_v) - A_v' (the belly pressed down comes from the exposed skin)
    //   A_vis = A_s' + A_v' (the rest, A - A_vis, is folded against the body itself)
    //   silhouettes x f_silhouette, or, when silhouette is not given, x A_vis / (A_s + A_v)
    //   A_upper = A_vis / 2,  A_lower = A_vis / 2 - A_v'
    if (posture->body_state >= o->body_states.size())
    {
        fail("a posture with an unknown body state");
        return {};
    }
    const BodyState &state = o->body_states[posture->body_state];
    if (!body_state_unchanged(&state))
    {
        const bool exposed_given = !isnan(state.exposed);
        const f64 normal_visible = exposed_given ? g.exposed_area + g.contact_area : g.total_area;
        g.contact_area *= state.contact;
        g.exposed_area = exposed_given ? state.exposed * g.exposed_area : g.total_area - g.contact_area;
        const f64 visible = exposed_given ? g.exposed_area + g.contact_area : g.total_area;
        if (!(g.exposed_area > 0.0 && g.contact_area >= 0.0 && visible <= g.total_area * (1.0 + 1e-12)))
        {
            fail("body state %s: the exposed area must stay positive and the exposed plus contact area at most the "
                 "total area",
                 state.name.c_str());
            return {};
        }
        g.silhouette_scale = isnan(state.silhouette) ? visible / normal_visible : state.silhouette;
        g.upper_half_area = 0.5 * visible;
        g.lower_half_area = maximum(0.5 * visible - g.contact_area, 0.0);
        // the largest silhouette (Eq. 11 at z = 0 for silhouette = zenith) at most half the
        // visible area
        const f64 largest =
            (orientation_matters(o) ? g.silhouette_normal : tracy_silhouette_percent(p, 0.0) / 100.0 * g.total_area) *
            g.silhouette_scale;
        if (largest > 0.5 * visible * (1.0 + 1e-12))
        {
            fail("body state %s: the silhouette would be more than half the visible area of the body (a smaller "
                 "silhouette factor)",
                 state.name.c_str());
            return {};
        }
    }

    // internal conductances, physics/conduction.cpp
    g.core_to_skin_conductance = core_to_skin_conductance(p, o, &g);
    g.substrate_to_core_hemisphere = substrate_to_core_hemisphere_conductance(p, o, &g);
    return g;
}

static f64 silhouette_area(const Parameters *p, const ModelOptions *o, const BodyGeometry *g, f64 zenith_deg)
{
    f64 area;
    if (!orientation_matters(o))
    { // allometric with silhouette = zenith: Eq. 11 at the zenith angle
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
