#include "geometry.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <math.h>

#include "../physics/conduction.h"
#include "../physics/constants.h"

// Tracy 1976 Eq. 11 (p. 300), z = angle (deg) between the beam and the frontal-plane normal:
//   [A_silo / (A_s + A_v)] 100 = 1.38171e-6 z^4 - 1.93335e-4 z^3 + 4.75761e-3 z^2 - 0.167912 z + 45.8228
// coefficients from silhouette_polynomial in increasing powers, z limited to 0-90.
static f64 tracy_silhouette_percent(const Parameters *pars, f64 zenith_deg)
{
    const f64 zenith = minimum(maximum(zenith_deg, 0.0), 90.0);
    f64 percent = 0.0, power = 1.0;
    for (u64 coefficient_index = 0; coefficient_index < pars->silhouette_polynomial.count; ++coefficient_index)
    {
        f64 coefficient = pars->silhouette_polynomial.values[coefficient_index];
        percent += coefficient * power;
        power *= zenith;
    }
    return percent;
}

static Posture default_posture(const ModelOptions *opts)
{
    Posture posture = {};
    posture.orientation = opts->orientation;
    posture.body_state = opts->body_state;
    return posture;
}

static BodyGeometry compute_body_geometry(const Parameters *pars, const ModelOptions *opts, f64 standard_mass_g)
{
    const Posture posture = default_posture(opts);
    return compute_body_geometry(pars, opts, standard_mass_g, &posture);
}

static BodyGeometry compute_body_geometry(const Parameters *pars, const ModelOptions *opts, f64 standard_mass_g,
                                          const Posture *posture)
{
    if (!(standard_mass_g > 0.0 && isfinite(standard_mass_g)))
    {
        fail("the body mass must be positive and finite: %g g", standard_mass_g);
        return {};
    }
    BodyGeometry geometry = {};
    geometry.posture = *posture;
    geometry.silhouette_scale = 1.0;
    const f64 w = standard_mass_g;
    const f64 cm2 = square_metres_per_square_centimetre;
    geometry.volume_m3 = w * kilograms_per_gram / pars->body_density_kg_m3;
    const f64 cube_root_volume = cbrt(geometry.volume_m3);
    const f64 sphere_radius = cbrt(0.75 * geometry.volume_m3 / pi); // V = 4/3 pi R^3

    switch (opts->shape)
    {
        case Shape_allometric:
        {
            // W in g, areas in cm2; defaults Tracy 1976:
            //   Eq. 9:  (A_s + A_v) = 12.39 W^0.559 (Fig. 5 gives 12.79 W^0.606, excised skins)
            //   Eq. 8:  A_v = 0.425 W^0.85
            //   Eq. 10: L_sv = 2.68 W^0.288 (cm)
            geometry.total_area_m2 = pars->area_total_coefficient * pow(w, pars->area_total_exponent) * cm2;
            geometry.contact_area_m2 = pars->area_contact_coefficient * pow(w, pars->area_contact_exponent) * cm2;
            // the length each convection correlation was fitted with
            geometry.characteristic_length_m =
                opts->convection == Convection_tracy_frog
                    ? pars->snout_vent_coefficient * pow(w, pars->snout_vent_exponent) * metres_per_centimetre
                    : cube_root_volume;
            switch (opts->silhouette)
            {
                case Silhouette_zenith:
                case Silhouette_normal_parallel:
                {
                    // Eq. 11 at z = 0 (normal to the beam) and z = 90 (parallel)
                    geometry.silhouette_normal_m2 =
                        tracy_silhouette_percent(pars, 0.0) / 100.0 * geometry.total_area_m2;
                    geometry.silhouette_parallel_m2 =
                        tracy_silhouette_percent(pars, 90.0) / 100.0 * geometry.total_area_m2;
                    break;
                }
                case Silhouette_allometric:
                {
                    // A_normal = a W^b, A_parallel = c W^d (lizard: 3.798 W^0.683, 0.694 W^0.743;
                    // Porter and Tracy 1984, via NicheMapR)
                    if (!(pars->silhouette_normal_coefficient > 0.0 && pars->silhouette_parallel_coefficient > 0.0))
                    {
                        fail("silhouette = allometric needs silhouette_normal_coefficient and "
                             "silhouette_parallel_coefficient (> 0)");
                        return {};
                    }
                    geometry.silhouette_normal_m2 =
                        pars->silhouette_normal_coefficient * pow(w, pars->silhouette_normal_exponent) * cm2;
                    geometry.silhouette_parallel_m2 =
                        pars->silhouette_parallel_coefficient * pow(w, pars->silhouette_parallel_exponent) * cm2;
                    break;
                }
                case Silhouette_count:
                {
                    assert(false && "not a silhouette");
                    break;
                }
            }
            // sphere, V = 4/3 pi R^3, or cylinder of length 4 R, V = 4 pi R^3 (NicheMapR's lizard)
            geometry.conduction_radius_m =
                opts->shape_solid == ShapeSolid_sphere ? sphere_radius : cbrt(geometry.volume_m3 / (4.0 * pi));
            break;
        }
        case Shape_cylinder:
        {
            // V = pi R^2 L, L = 2 R b: A = 2 pi R^2 + 2 pi R L, A_normal = 2 R L, A_parallel = pi R^2
            const f64 radius = cbrt(geometry.volume_m3 / (pi * pars->shape_ratio_b * 2.0));
            const f64 length = 2.0 * radius * pars->shape_ratio_b;
            geometry.total_area_m2 = 2.0 * pi * radius * radius + 2.0 * pi * radius * length;
            geometry.contact_area_m2 = pars->area_contact_fraction * geometry.total_area_m2;
            geometry.characteristic_length_m = length;
            geometry.silhouette_normal_m2 = 2.0 * radius * length;
            geometry.silhouette_parallel_m2 = pi * radius * radius;
            geometry.conduction_radius_m = radius;
            break;
        }
        case Shape_ellipsoid:
        {
            // V = 4/3 pi a b c; surface area (Thomsen's approximation, via NicheMapR):
            //   A = 4 pi [((a b)^p + (a c)^p + (b c)^p) / 3]^(1/p), p = 1.6075
            const f64 a = cbrt(0.75 * geometry.volume_m3 / (pi * pars->shape_ratio_b * pars->shape_ratio_c));
            const f64 b = a * pars->shape_ratio_b;
            const f64 c = a * pars->shape_ratio_c;
            const f64 power = 1.6075;
            geometry.total_area_m2 =
                4.0 * pi * pow((pow(a * b, power) + pow(a * c, power) + pow(b * c, power)) / 3.0, 1.0 / power);
            geometry.contact_area_m2 = pars->area_contact_fraction * geometry.total_area_m2;
            // semi-axes s1 >= s2 >= s3: silhouettes pi s1 s2 (normal) and pi s2 s3 (parallel)
            f64 axes[3] = {a, b, c};
            sort_increasing(axes, 3);
            swap(&axes[0], &axes[2]);
            geometry.silhouette_normal_m2 = pi * axes[0] * axes[1];
            geometry.silhouette_parallel_m2 = pi * axes[1] * axes[2];
            geometry.characteristic_length_m = minimum(axes[2], cube_root_volume);
            const f64 a2 = a * a, b2 = b * b, c2 = c * c;
            geometry.ellipsoid_shape_term_m2 = a2 * b2 * c2 / (a2 * b2 + a2 * c2 + b2 * c2);
            geometry.conduction_radius_m = axes[2];
            break;
        }
        case Shape_count:
        {
            assert(false && "not a shape");
            break;
        }
    }
    if (pars->convection_length_m > 0.0)
    {
        geometry.characteristic_length_m = pars->convection_length_m;
    }

    geometry.exposed_area_m2 = geometry.total_area_m2 - geometry.contact_area_m2;
    if (!(geometry.exposed_area_m2 > 0.0))
    {
        fail("contact area must be smaller than total area");
        return {};
    }
    // A_c, Tracy's "imaginary plane in the frog's core": no equation in Tracy; default
    // 3.1 W^(2/3) cm2, fitted to his Table 3
    geometry.core_area_m2 = pars->area_core_coefficient * pow(w, pars->area_core_exponent) * cm2;
    // Tracy p. 300, sky to the upper half, ground to the lower half less contact. As printed:
    //   A_upper = (A_s + A_v)/0.5,  A_lower = [(A_s + A_v)/0.5] - A_v
    // evaluated as the halves the text says: (A_s + A_v) / 2 and (A_s + A_v) / 2 - A_v
    geometry.upper_half_area_m2 = 0.5 * geometry.total_area_m2;
    geometry.lower_half_area_m2 = maximum(0.5 * geometry.total_area_m2 - geometry.contact_area_m2, 0.0);

    // body state factors: A_v' = f_contact A_v; A_s' = f_exposed A_s, or (A_s + A_v) - A_v' if
    // not given; A_vis = A_s' + A_v'; silhouettes x f_silhouette, or x A_vis / (A_s + A_v)
    if (posture->body_state >= opts->body_state_count)
    {
        fail("a posture with an unknown body state");
        return {};
    }
    const BodyState *state = &opts->body_states[posture->body_state];
    if (!body_state_unchanged(state))
    {
        const bool exposed_given = !isnan(state->exposed);
        const f64 normal_visible =
            exposed_given ? geometry.exposed_area_m2 + geometry.contact_area_m2 : geometry.total_area_m2;
        geometry.contact_area_m2 *= state->contact;
        geometry.exposed_area_m2 = exposed_given ? state->exposed * geometry.exposed_area_m2
                                                 : geometry.total_area_m2 - geometry.contact_area_m2;
        const f64 visible =
            exposed_given ? geometry.exposed_area_m2 + geometry.contact_area_m2 : geometry.total_area_m2;
        if (!(geometry.exposed_area_m2 > 0.0 && geometry.contact_area_m2 >= 0.0 &&
              visible <= geometry.total_area_m2 * (1.0 + 1e-12)))
        {
            fail("body state %s: the exposed area must stay positive and the exposed plus contact area at most the "
                 "total area",
                 state->name);
            return {};
        }
        geometry.silhouette_scale = isnan(state->silhouette) ? visible / normal_visible : state->silhouette;
        geometry.upper_half_area_m2 = 0.5 * visible;
        geometry.lower_half_area_m2 = maximum(0.5 * visible - geometry.contact_area_m2, 0.0);
        const f64 largest =
            (orientation_matters(opts) ? geometry.silhouette_normal_m2
                                       : tracy_silhouette_percent(pars, 0.0) / 100.0 * geometry.total_area_m2) *
            geometry.silhouette_scale;
        if (largest > 0.5 * visible * (1.0 + 1e-12))
        {
            fail("body state %s: the silhouette would be more than half the visible area of the body (a smaller "
                 "silhouette factor)",
                 state->name);
            return {};
        }
    }

    geometry.core_to_skin_conductance_W_K = core_to_skin_conductance(pars, opts, &geometry);
    geometry.substrate_to_core_hemisphere_conductance_W_K =
        substrate_to_core_hemisphere_conductance(pars, opts, &geometry);
    return geometry;
}

static f64 silhouette_area(const Parameters *pars, const ModelOptions *opts, const BodyGeometry *geometry,
                           f64 zenith_deg)
{
    f64 area = 0.0;
    if (!orientation_matters(opts))
    { // silhouette = zenith
        area = tracy_silhouette_percent(pars, zenith_deg) / 100.0 * geometry->total_area_m2;
    }
    else
    {
        switch (geometry->posture.orientation)
        {
            case Orientation_average:
            {
                area = 0.5 * (geometry->silhouette_normal_m2 + geometry->silhouette_parallel_m2);
                break;
            }
            case Orientation_normal_to_sun:
            {
                area = geometry->silhouette_normal_m2;
                break;
            }
            case Orientation_parallel_to_sun:
            {
                area = geometry->silhouette_parallel_m2;
                break;
            }
            case Orientation_count:
            {
                assert(false && "not an orientation");
                break;
            }
        }
    }
    return area * geometry->silhouette_scale;
}
