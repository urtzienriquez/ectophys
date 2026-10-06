// The model's choices of formulation, resolved once from the text parameters when a
// model is built. The modules dispatch on these enums instead of comparing strings at
// every evaluation.
//
// To add a formulation to an option family: add a value to its enum here, map its name
// in options.cpp, and handle it in the dispatch function of its module.

#ifndef ECTOPHYS_CORE_OPTIONS_H
#define ECTOPHYS_CORE_OPTIONS_H

#include "../io/parameters.h"

namespace ectophys {

enum class Shape { tracy_frog, lizard, cylinder, ellipsoid, custom };
enum class Conduction { tracy_hemisphere, uniform_heat_generation };
enum class Convection { tracy_frog, mixed };
enum class Orientation { normal_to_sun, parallel_to_sun, average };
enum class Silhouette { zenith, normal_parallel };
enum class SkinHumidity { saturated, water_potential };
enum class SkinBelowZero { skin_temperature, at_zero_C };
enum class WaterPotential { polynomial, specific_hydration };
enum class SoilHydraulicsModel { campbell, skin_limited };
enum class UptakeRadius { disk, printed };
enum class RegulationPriority { hydration, temperature };
enum class RetreatGround { open, shaded, both };
enum class BehaviourRules { target_range, thresholds };

struct ModelOptions {
  Shape shape;
  Conduction conduction;
  Convection convection;
  Orientation orientation;
  Silhouette silhouette;
  SkinHumidity skin_humidity;
  SkinBelowZero skin_below_zero;
  WaterPotential water_potential;
  SoilHydraulicsModel soil_hydraulics;
  UptakeRadius uptake_radius;
  RegulationPriority regulation_priority;
  RetreatGround retreat_ground;
  BehaviourRules behaviour_rules;
};

// Throws std::invalid_argument naming the parameter and its allowed values when a text
// parameter has an unknown value.
ModelOptions resolve_options(const Parameters& parameters);

// Whether the orientation to the sun changes the silhouette (all shapes but tracy_frog
// with silhouette = zenith).
inline bool orientation_matters(const ModelOptions& o) {
  return o.shape != Shape::tracy_frog || o.silhouette == Silhouette::normal_parallel;
}

}  // namespace ectophys

#endif
