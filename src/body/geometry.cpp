#include "geometry.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "../physics/conduction.h"
#include "../physics/constants.h"

namespace frog {

namespace {

const double pressed_contact_factor = 1.2;  // NicheMapR, THERMO.f (PTCOND_ORIG * 1.2)

double tracy_silhouette_percent(const Parameters& p, double zenith_angle_deg) {
  const double z = std::min(std::max(zenith_angle_deg, 0.0), 90.0);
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
  posture.orientation = o.sun_posture;
  posture.water_conserving = p.water_conserving_posture;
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
  g.volume = w * kilograms_per_gram / p.body_density_kg_m3;
  const double cube_root_volume = std::cbrt(g.volume);
  const double sphere_radius = std::cbrt(0.75 * g.volume / pi);

  if (o.shape == Shape::tracy_frog) {
    g.total_area = p.total_area_coefficient * std::pow(w, p.total_area_exponent) * cm2;     // Eq. 9
    g.contact_area = p.contact_area_coefficient * std::pow(w, p.contact_area_exponent) * cm2;  // Eq. 8
    g.characteristic_length =
        p.snout_vent_coefficient * std::pow(w, p.snout_vent_exponent) * metres_per_centimetre;  // Eq. 10
    if (o.convection == Convection::nichemapr) g.characteristic_length = cube_root_volume;  // NicheMapR AL
    g.silhouette_normal = tracy_silhouette_percent(p, 0.0) / 100.0 * g.total_area;
    g.silhouette_parallel = tracy_silhouette_percent(p, 90.0) / 100.0 * g.total_area;
    g.conduction_radius = sphere_radius;
  } else if (o.shape == Shape::lizard) {
    g.total_area = 10.4713 * std::pow(w, 0.688) * cm2;
    g.contact_area = p.contact_area_fraction * g.total_area;
    g.characteristic_length = cube_root_volume;
    g.silhouette_normal = 3.798 * std::pow(w, 0.683) * cm2;
    g.silhouette_parallel = 0.694 * std::pow(w, 0.743) * cm2;
    g.conduction_radius = std::cbrt(g.volume / (4.0 * pi));  // NicheMapR: length = 4 R
  } else if (o.shape == Shape::custom_allometry) {
    const std::vector<double>& k = p.custom_area_coefficients;
    if (k.size() != 8) throw std::invalid_argument("custom_area_coefficients needs 8 values");
    g.total_area = k[0] * std::pow(w, k[1]) * cm2;
    g.contact_area = k[2] * std::pow(w, k[3]) * cm2;
    g.characteristic_length = cube_root_volume;
    g.silhouette_normal = k[4] * std::pow(w, k[5]) * cm2;
    g.silhouette_parallel = k[6] * std::pow(w, k[7]) * cm2;
    g.conduction_radius = std::cbrt(g.volume / (4.0 * pi));
  } else if (o.shape == Shape::cylinder) {
    const double radius = std::cbrt(g.volume / (pi * p.shape_ratio_b * 2.0));
    const double length = 2.0 * radius * p.shape_ratio_b;
    g.total_area = 2.0 * pi * radius * radius + 2.0 * pi * radius * length;
    g.contact_area = p.contact_area_fraction * g.total_area;
    g.characteristic_length = length;
    g.silhouette_normal = 2.0 * radius * length;
    g.silhouette_parallel = pi * radius * radius;
    g.conduction_radius = radius;
  } else {  // Shape::ellipsoid
    const double a = std::cbrt(0.75 * g.volume / (pi * p.shape_ratio_b * p.shape_ratio_c));
    const double b = a * p.shape_ratio_b;
    const double c = a * p.shape_ratio_c;
    const double power = 1.6075;  // Knud Thomsen's approximation of the surface area
    g.total_area = 4.0 * pi *
                   std::pow((std::pow(a * b, power) + std::pow(a * c, power) + std::pow(b * c, power)) / 3.0,
                            1.0 / power);
    g.contact_area = p.contact_area_fraction * g.total_area;
    g.characteristic_length = std::min({a, c, cube_root_volume});
    g.silhouette_normal = pi * a * c;
    g.silhouette_parallel = pi * b * c;
    const double a2 = a * a, b2 = b * b, c2 = c * c;
    g.ellipsoid_shape_term = a2 * b2 * c2 / (a2 * b2 + a2 * c2 + b2 * c2);
    g.conduction_radius = std::min({a, b, c});
  }
  if (p.characteristic_length_m > 0.0) g.characteristic_length = p.characteristic_length_m;
  if (posture.pressed_to_ground) g.contact_area *= pressed_contact_factor;

  g.exposed_area = g.total_area - g.contact_area;
  if (g.exposed_area <= 0.0) throw std::invalid_argument("contact area must be smaller than total area");
  g.core_area = p.core_area_coefficient * std::pow(w, p.core_area_exponent) * cm2;
  // Tracy's "other areas": diffuse sky sources radiate to the upper half of the body,
  // the ground to the lower half less the contact area
  g.upper_half_area = 0.5 * g.total_area;
  g.lower_half_area = std::max(0.5 * g.total_area - g.contact_area, 0.0);

  if (posture.water_conserving) {
    // part of the exposed skin is folded against the body; the visible area (exposed
    // plus contact) receives radiation as the whole body does in the normal posture
    const double normal_visible = g.exposed_area + g.contact_area;
    g.exposed_area *= p.water_conserving_exposed_fraction;
    g.contact_area *= p.water_conserving_contact_fraction;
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
  g.core_to_surface_conductance = core_to_surface_conductance(p, o, g);
  g.substrate_to_core_hemisphere = substrate_to_core_hemisphere_conductance(p, o, g);
  return g;
}

double silhouette_area(const Parameters& p, const ModelOptions& o, const BodyGeometry& g,
                       double zenith_angle_deg) {
  double area;
  if (!orientation_matters(o)) {  // tracy_frog, Eq. 11 at the zenith angle
    area = tracy_silhouette_percent(p, zenith_angle_deg) / 100.0 * g.total_area;
  } else if (g.posture.orientation == SunPosture::normal_to_sun) {
    area = g.silhouette_normal;
  } else if (g.posture.orientation == SunPosture::parallel_to_sun) {
    area = g.silhouette_parallel;
  } else {  // SunPosture::average
    area = 0.5 * (g.silhouette_normal + g.silhouette_parallel);
  }
  return area * g.silhouette_scale;
}

}  // namespace frog
