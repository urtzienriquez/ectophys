#include "conduction.h"

#include <cmath>
#include <stdexcept>

#include "constants.h"

namespace frog {

namespace {

// Tracy's shape factor (m) for conduction between two areas (Fig. 2):
// [2 pi A_inner A_outer / (A_outer - A_inner)]^(1/2)
double hemisphere_shape_factor(double inner_area, double outer_area) {
  if (!(inner_area > 0.0 && outer_area > inner_area)) {
    throw std::invalid_argument(
        "tracy_hemisphere conduction needs 0 < A_v < A_c < A_s; check core_area_coefficient "
        "or use internal_conduction = uniform_heat_generation");
  }
  return std::sqrt(2.0 * pi * inner_area * outer_area / (outer_area - inner_area));
}

}  // namespace

double core_to_surface_conductance(const Parameters& p, const ModelOptions& o, const BodyGeometry& g) {
  const double k = p.tissue_conductivity_W_m_K;
  if (o.internal_conduction == InternalConduction::tracy_hemisphere) {
    const double j = p.surface_to_volume_correction;
    return j * hemisphere_shape_factor(g.core_area, g.exposed_area) * k;
  }
  // InternalConduction::uniform_heat_generation
  // NicheMapR FUN.f: T_core - T_skin = G R^2 / (n k) with G = heat / volume
  const double r = g.conduction_radius;
  if (o.shape == Shape::ellipsoid) return 2.0 * k * g.volume / g.ellipsoid_shape_term;
  if (o.shape == Shape::tracy_frog) return 6.0 * k * g.volume / (r * r);
  return 4.0 * k * g.volume / (r * r);
}

double substrate_to_core_hemisphere_conductance(const Parameters& p, const ModelOptions& o,
                                                const BodyGeometry& g) {
  if (o.internal_conduction != InternalConduction::tracy_hemisphere) return 0.0;
  const double k = p.tissue_conductivity_W_m_K;
  const double j = p.surface_to_volume_correction;
  return 0.5 * j * hemisphere_shape_factor(g.contact_area, g.core_area) * k;
}

double substrate_to_core_conductance(const Parameters& p, const ModelOptions& o, const BodyGeometry& g,
                                     double substrate_conductivity_W_m_K) {
  if (o.internal_conduction == InternalConduction::tracy_hemisphere) return g.substrate_to_core_hemisphere;
  // NicheMapR COND.f: conduction to 2.5 cm into the substrate through the contact area
  return g.contact_area * substrate_conductivity_W_m_K / p.substrate_conduction_depth_m;
}

}  // namespace frog
