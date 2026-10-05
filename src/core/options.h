// The model's choices of formulation, resolved once from the text parameters when a
// model is built. The modules dispatch on these enums instead of comparing strings at
// every evaluation.
//
// To add a formulation to an option family: add a value to its enum here, map its name
// in options.cpp, and handle it in the dispatch function of its module.

#ifndef ECTOPHYS_CORE_OPTIONS_H
#define ECTOPHYS_CORE_OPTIONS_H

#include "../io/parameters.h"

namespace frog {

enum class Shape { tracy_frog, lizard, cylinder, ellipsoid, custom_allometry };
enum class InternalConduction { tracy_hemisphere, uniform_heat_generation };
enum class Convection { tracy_frog, nichemapr };
enum class SunPosture { normal_to_sun, parallel_to_sun, average };
enum class FrogSilhouette { zenith, nichemapr };
enum class SkinHumidity { saturated, water_potential };
enum class SkinVapourBelowZero { skin_temperature, at_zero_C };
enum class WaterPotentialModel { polynomial, specific_hydration };
enum class SoilHydraulicsModel { campbell, skin_limited };
enum class SoilContactRadius { disk, printed };
enum class RegulationPriority { hydration, temperature };
enum class RetreatGround { open, shaded, both };
enum class BehaviourRules { ectophys, nichemapr };

struct ModelOptions {
  Shape shape;
  InternalConduction internal_conduction;
  Convection convection;
  SunPosture sun_posture;
  FrogSilhouette frog_silhouette;
  SkinHumidity skin_humidity;
  SkinVapourBelowZero skin_vapour_below_zero;
  WaterPotentialModel water_potential_model;
  SoilHydraulicsModel soil_hydraulics;
  SoilContactRadius soil_contact_radius;
  RegulationPriority regulation_priority;
  RetreatGround retreat_ground;
  BehaviourRules behaviour_rules;
};

// Throws std::invalid_argument naming the parameter and its allowed values when a text
// parameter has an unknown value.
ModelOptions resolve_options(const Parameters& parameters);

// Whether the orientation to the sun changes the silhouette (all shapes but tracy_frog
// with frog_silhouette = zenith).
inline bool orientation_matters(const ModelOptions& o) {
  return o.shape != Shape::tracy_frog || o.frog_silhouette == FrogSilhouette::nichemapr;
}

}  // namespace frog

#endif
