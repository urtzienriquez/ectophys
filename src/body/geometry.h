// Body geometry: areas, lengths and silhouettes for the shape selected by the "shape"
// parameter (all shapes in geometry.cpp). The internal conductances stored here are
// computed by physics/conduction.cpp.
//   tracy_frog        Tracy (1976) Eqs. 8-13, functions of the standard weight W
//   lizard            desert iguana allometry (Porter et al. 1973), silhouettes normal
//                     and parallel to the sun (Porter and Tracy 1984)
//   cylinder          from mass, density and the length/radius ratio
//   ellipsoid         from mass, density and the axis ratios
//   custom            allometries given as parameters
// (the lizard, cylinder, ellipsoid and custom shapes are taken from NicheMapR, Kearney
// and Porter 2020)
// Areas are computed once from the standard (fully hydrated) mass, as in Tracy, for each
// posture the animal can take (Posture).

#ifndef ECTOPHYS_BODY_GEOMETRY_H
#define ECTOPHYS_BODY_GEOMETRY_H

#include "../core/options.h"
#include "../io/parameters.h"

namespace ectophys {

// A posture: the orientation to the sun (which silhouette receives the direct beam) and
// whether the animal takes the water-conserving posture.
struct Posture {
  Orientation orientation = Orientation::average;
  bool water_conserving = false;
  // pressed against the ground: contact area x 1.2, for a cold animal on warmer ground (the
  // threshold behaviour rules, taken from NicheMapR)
  bool pressed_to_ground = false;
};
// The posture of the parameters (orientation, water_conserving).
Posture default_posture(const Parameters& parameters, const ModelOptions& options);

struct BodyGeometry {
  Posture posture;
  double volume;                 // m3 (standard mass / body density)
  double total_area;             // A_s + A_v, m2
  double contact_area;           // A_v, touching the substrate, m2
  double exposed_area;           // A_s, exchanging heat and vapour with the air, m2
  double core_area;              // A_c, Tracy's imaginary plane in the core, m2
  double characteristic_length;  // convection length, m (L_sv for tracy_frog)
  double silhouette_normal;      // largest silhouette (body normal to the beam), m2
  double silhouette_parallel;    // smallest silhouette (body pointing at the sun), m2
  double silhouette_scale;       // of every silhouette in the posture (1 normally)
  double upper_half_area;        // (A_s + A_v) / 2: receives sky radiation, m2
  double lower_half_area;        // (A_s + A_v) / 2 - A_v: receives ground radiation, m2
  double conduction_radius;      // R of the uniform-heat-generation profile, m
  double ellipsoid_shape_term;   // a2 b2 c2 / (a2 b2 + a2 c2 + b2 c2), m2 (ellipsoid only)
  // internal conductances (W/K), from physics/conduction.h: core to exposed skin, and
  // substrate to core for tracy_hemisphere (see substrate_to_core_conductance())
  double core_to_skin_conductance;
  double substrate_to_core_hemisphere;
};

// In the posture of the parameters, or in a given posture. In the water-conserving posture
// the exposed and contact areas are multiplied by the fractions of the parameters, and the
// areas that receive radiation and the silhouettes shrink with the visible area (exposed
// plus contact); the internal conductances follow from the new areas.
BodyGeometry compute_body_geometry(const Parameters& parameters, const ModelOptions& options,
                                   double standard_mass_g);
BodyGeometry compute_body_geometry(const Parameters& parameters, const ModelOptions& options,
                                   double standard_mass_g, const Posture& posture);

// Silhouette area receiving the direct beam, m2: Tracy's Eq. 11 for tracy_frog,
// otherwise the area for the orientation of the posture.
double silhouette_area(const Parameters& parameters, const ModelOptions& options,
                       const BodyGeometry& geometry, double zenith_deg);

}  // namespace ectophys

#endif
