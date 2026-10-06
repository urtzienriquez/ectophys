#include "geometry.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "../physics/conduction.h"
#include "../physics/constants.h"

namespace ectophys {

namespace {

const double pressed_contact_factor = 1.2;  // the threshold behaviour rules (from NicheMapR)

// Tracy Eq. 11, the silhouette receiving the direct beam as a percent of A_s + A_v, at the
// angle z (deg) between the beam and the normal to the frog's frontal plane:
//   100 A_sil / (A_s + A_v) = c0 + c1 z + c2 z^2 + c3 z^3 + c4 z^4
double tracy_silhouette_percent(const Parameters& p, double zenith_deg) {
  const double z = std::min(std::max(zenith_deg, 0.0), 90.0);
  double percent = 0.0, power = 1.0;
  for (double coefficient : p.silhouette_polynomial) {
    percent += coefficient * power;
    power *= z;
  }
  return percent;
}

}  // namespace

Posture default_posture(const Parameters& p, const ModelOptions& o) {
  Posture posture;
  posture.orientation = o.orientation;
  posture.water_conserving = p.water_conserving;
  return posture;
}

BodyGeometry compute_body_geometry(const Parameters& p, const ModelOptions& o, double standard_mass_g) {
  return compute_body_geometry(p, o, standard_mass_g, default_posture(p, o));
}

BodyGeometry compute_body_geometry(const Parameters& p, const ModelOptions& o, double standard_mass_g,
                                   const Posture& posture) {
  BodyGeometry g{};
  g.posture = posture;
  g.silhouette_scale = 1.0;
  const double w = standard_mass_g;
  const double cm2 = square_metres_per_square_centimetre;
  // volume from the standard mass and the body density: V = W / rho
  g.volume = w * kilograms_per_gram / p.body_density_kg_m3;
  const double cube_root_volume = std::cbrt(g.volume);
  const double sphere_radius = std::cbrt(0.75 * g.volume / pi);  // V = 4/3 pi R^3

  if (o.shape == Shape::tracy_frog) {
    // Tracy Eqs. 8-11 (W in g, areas in cm2):
    //   Eq. 9:  A_s + A_v = 12.39 W^0.559
    //   Eq. 8:  A_v = 0.425 W^0.85
    //   Eq. 10: L_sv = 2.68 W^0.288 (cm), the convection length
    g.total_area = p.area_total_coefficient * std::pow(w, p.area_total_exponent) * cm2;
    g.contact_area = p.area_contact_coefficient * std::pow(w, p.area_contact_exponent) * cm2;
    g.characteristic_length =
        p.snout_vent_coefficient * std::pow(w, p.snout_vent_exponent) * metres_per_centimetre;
    if (o.convection == Convection::mixed) g.characteristic_length = cube_root_volume;  // as for the other shapes
    // Eq. 11 at z = 0 (body normal to the beam) and z = 90 (parallel to it)
    g.silhouette_normal = tracy_silhouette_percent(p, 0.0) / 100.0 * g.total_area;
    g.silhouette_parallel = tracy_silhouette_percent(p, 90.0) / 100.0 * g.total_area;
    g.conduction_radius = sphere_radius;
  } else if (o.shape == Shape::lizard) {
    // desert iguana (Porter et al. 1973; silhouettes Porter and Tracy 1984), cm2:
    //   A = 10.4713 W^0.688,  A_normal = 3.798 W^0.683,  A_parallel = 0.694 W^0.743
    // and A_v = f_contact A; L = V^(1/3); R from a cylinder of length 4 R, V = 4 pi R^3
    g.total_area = 10.4713 * std::pow(w, 0.688) * cm2;
    g.contact_area = p.area_contact_fraction * g.total_area;
    g.characteristic_length = cube_root_volume;
    g.silhouette_normal = 3.798 * std::pow(w, 0.683) * cm2;
    g.silhouette_parallel = 0.694 * std::pow(w, 0.743) * cm2;
    g.conduction_radius = std::cbrt(g.volume / (4.0 * pi));  // a cylinder of length 4 R
  } else if (o.shape == Shape::custom) {
    // allometries given as parameters (cm2): A = k1 W^k2, A_v = k3 W^k4,
    // A_normal = k5 W^k6, A_parallel = k7 W^k8; L = V^(1/3); R as for the lizard
    const std::vector<double>& k = p.area_custom_coefficients;
    if (k.size() != 8) throw std::invalid_argument("area_custom_coefficients needs 8 values");
    g.total_area = k[0] * std::pow(w, k[1]) * cm2;
    g.contact_area = k[2] * std::pow(w, k[3]) * cm2;
    g.characteristic_length = cube_root_volume;
    g.silhouette_normal = k[4] * std::pow(w, k[5]) * cm2;
    g.silhouette_parallel = k[6] * std::pow(w, k[7]) * cm2;
    g.conduction_radius = std::cbrt(g.volume / (4.0 * pi));
  } else if (o.shape == Shape::cylinder) {
    // V = pi R^2 L with L = 2 R b (b = shape_ratio_b): R = (V / (2 pi b))^(1/3);
    //   A = 2 pi R^2 + 2 pi R L,  A_normal = 2 R L,  A_parallel = pi R^2;  A_v = f_contact A
    const double radius = std::cbrt(g.volume / (pi * p.shape_ratio_b * 2.0));
    const double length = 2.0 * radius * p.shape_ratio_b;
    g.total_area = 2.0 * pi * radius * radius + 2.0 * pi * radius * length;
    g.contact_area = p.area_contact_fraction * g.total_area;
    g.characteristic_length = length;
    g.silhouette_normal = 2.0 * radius * length;
    g.silhouette_parallel = pi * radius * radius;
    g.conduction_radius = radius;
  } else {  // Shape::ellipsoid
    // semi-axes a, b = a shape_ratio_b, c = a shape_ratio_c with V = 4/3 pi a b c;
    // Knud Thomsen's approximation of the surface area, p = 1.6075:
    //   A = 4 pi [((a b)^p + (a c)^p + (b c)^p) / 3]^(1/p)
    // A_normal = pi a c, A_parallel = pi b c, L = min(a, c, V^(1/3)), and the term of the
    // conduction (conduction.cpp) S2 = a2 b2 c2 / (a2 b2 + a2 c2 + b2 c2)
    const double a = std::cbrt(0.75 * g.volume / (pi * p.shape_ratio_b * p.shape_ratio_c));
    const double b = a * p.shape_ratio_b;
    const double c = a * p.shape_ratio_c;
    const double power = 1.6075;  // Knud Thomsen's approximation of the surface area
    g.total_area = 4.0 * pi *
                   std::pow((std::pow(a * b, power) + std::pow(a * c, power) + std::pow(b * c, power)) / 3.0,
                            1.0 / power);
    g.contact_area = p.area_contact_fraction * g.total_area;
    g.characteristic_length = std::min({a, c, cube_root_volume});
    g.silhouette_normal = pi * a * c;
    g.silhouette_parallel = pi * b * c;
    const double a2 = a * a, b2 = b * b, c2 = c * c;
    g.ellipsoid_shape_term = a2 * b2 * c2 / (a2 * b2 + a2 * c2 + b2 * c2);
    g.conduction_radius = std::min({a, b, c});
  }
  if (p.convection_length_m > 0.0) g.characteristic_length = p.convection_length_m;
  // pressed against the ground (threshold rules): A_v x 1.2
  if (posture.pressed_to_ground) g.contact_area *= pressed_contact_factor;

  // A_s = (A_s + A_v) - A_v
  g.exposed_area = g.total_area - g.contact_area;
  if (g.exposed_area <= 0.0) throw std::invalid_argument("contact area must be smaller than total area");
  // A_c = 3.1 W^(2/3) cm2 (fitted to Tracy's Table 3)
  g.core_area = p.area_core_coefficient * std::pow(w, p.area_core_exponent) * cm2;
  // Tracy's "other areas": diffuse sky sources radiate to the upper half of the body,
  // the ground to the lower half less the contact area:
  //   A_upper = (A_s + A_v) / 2,  A_lower = (A_s + A_v) / 2 - A_v
  g.upper_half_area = 0.5 * g.total_area;
  g.lower_half_area = std::max(0.5 * g.total_area - g.contact_area, 0.0);

  if (posture.water_conserving) {
    // part of the exposed skin is folded against the body; the visible area (exposed
    // plus contact) receives radiation as the whole body does in the normal posture:
    //   A_s' = f_exposed A_s,  A_v' = f_contact A_v,  A_vis = A_s' + A_v',
    //   silhouettes x A_vis / (A_s + A_v),  A_upper = A_vis / 2,  A_lower = A_vis / 2 - A_v'
    const double normal_visible = g.exposed_area + g.contact_area;
    g.exposed_area *= p.water_conserving_exposed;
    g.contact_area *= p.water_conserving_contact;
    const double visible = g.exposed_area + g.contact_area;
    if (!(g.exposed_area > 0.0 && g.contact_area >= 0.0 && visible <= g.total_area * (1.0 + 1e-12))) {
      throw std::invalid_argument("water-conserving posture: the exposed area must stay positive and the "
                                  "exposed plus contact area at most the total area");
    }
    g.silhouette_scale = visible / normal_visible;
    g.upper_half_area = 0.5 * visible;
    g.lower_half_area = std::max(0.5 * visible - g.contact_area, 0.0);
  }

  // internal conductances, physics/conduction.cpp
  g.core_to_skin_conductance = core_to_skin_conductance(p, o, g);
  g.substrate_to_core_hemisphere = substrate_to_core_hemisphere_conductance(p, o, g);
  return g;
}

double silhouette_area(const Parameters& p, const ModelOptions& o, const BodyGeometry& g,
                       double zenith_deg) {
  double area;
  if (!orientation_matters(o)) {  // tracy_frog, Eq. 11 at the zenith angle
    area = tracy_silhouette_percent(p, zenith_deg) / 100.0 * g.total_area;
  } else if (g.posture.orientation == Orientation::normal_to_sun) {
    area = g.silhouette_normal;
  } else if (g.posture.orientation == Orientation::parallel_to_sun) {
    area = g.silhouette_parallel;
  } else {  // Orientation::average
    area = 0.5 * (g.silhouette_normal + g.silhouette_parallel);
  }
  return area * g.silhouette_scale;
}

}  // namespace ectophys
