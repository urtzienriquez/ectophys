#include "options.h"

#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace frog {

namespace {

// value of `text` in `names`, or an error listing the allowed values (as the modules
// reported them before the options were resolved in one place)
template <class Enum>
Enum choose(const std::string& text, const std::vector<std::pair<const char*, Enum>>& names,
            const std::string& message) {
  for (const auto& name : names) {
    if (text == name.first) return name.second;
  }
  throw std::invalid_argument(message);
}

}  // namespace

ModelOptions resolve_options(const Parameters& p) {
  ModelOptions o;
  o.shape = choose<Shape>(p.shape,
                          {{"tracy_frog", Shape::tracy_frog},
                           {"lizard", Shape::lizard},
                           {"cylinder", Shape::cylinder},
                           {"ellipsoid", Shape::ellipsoid},
                           {"custom_allometry", Shape::custom_allometry}},
                          "shape must be tracy_frog, lizard, cylinder, ellipsoid or custom_allometry");
  o.internal_conduction = choose<InternalConduction>(
      p.internal_conduction,
      {{"tracy_hemisphere", InternalConduction::tracy_hemisphere},
       {"uniform_heat_generation", InternalConduction::uniform_heat_generation}},
      "internal_conduction must be tracy_hemisphere or uniform_heat_generation");
  o.convection = choose<Convection>(p.convection,
                                    {{"tracy_frog", Convection::tracy_frog},
                                     {"nichemapr", Convection::nichemapr}},
                                    "convection must be tracy_frog or nichemapr");
  o.sun_posture = choose<SunPosture>(p.sun_posture,
                                     {{"normal_to_sun", SunPosture::normal_to_sun},
                                      {"parallel_to_sun", SunPosture::parallel_to_sun},
                                      {"average", SunPosture::average}},
                                     "sun_posture must be normal_to_sun, parallel_to_sun or average");
  o.frog_silhouette = choose<FrogSilhouette>(p.frog_silhouette,
                                             {{"zenith", FrogSilhouette::zenith},
                                              {"nichemapr", FrogSilhouette::nichemapr}},
                                             "frog_silhouette must be zenith or nichemapr");
  o.skin_humidity = choose<SkinHumidity>(p.skin_humidity,
                                         {{"saturated", SkinHumidity::saturated},
                                          {"water_potential", SkinHumidity::water_potential}},
                                         "skin_humidity must be saturated or water_potential");
  o.skin_vapour_below_zero = choose<SkinVapourBelowZero>(
      p.skin_vapour_below_zero,
      {{"skin_temperature", SkinVapourBelowZero::skin_temperature},
       {"at_zero_C", SkinVapourBelowZero::at_zero_C}},
      "skin_vapour_below_zero must be skin_temperature or at_zero_C");
  o.water_potential_model = choose<WaterPotentialModel>(
      p.water_potential_model,
      {{"polynomial", WaterPotentialModel::polynomial},
       {"specific_hydration", WaterPotentialModel::specific_hydration}},
      "water_potential_model must be polynomial or specific_hydration");
  o.soil_hydraulics = choose<SoilHydraulicsModel>(p.soil_hydraulics,
                                                  {{"campbell", SoilHydraulicsModel::campbell},
                                                   {"skin_limited", SoilHydraulicsModel::skin_limited}},
                                                  "soil_hydraulics must be campbell or skin_limited");
  o.soil_contact_radius = choose<SoilContactRadius>(p.soil_contact_radius,
                                                    {{"disk", SoilContactRadius::disk},
                                                     {"printed", SoilContactRadius::printed}},
                                                    "soil_contact_radius must be disk or printed");
  o.regulation_priority = choose<RegulationPriority>(
      p.regulation_priority,
      {{"hydration", RegulationPriority::hydration}, {"temperature", RegulationPriority::temperature}},
      "regulation_priority must be hydration or temperature");
  o.retreat_ground = choose<RetreatGround>(p.retreat_ground,
                                           {{"open", RetreatGround::open},
                                            {"shaded", RetreatGround::shaded},
                                            {"both", RetreatGround::both}},
                                           "retreat_ground must be open, shaded or both");
  o.behaviour_rules = choose<BehaviourRules>(p.behaviour_rules,
                                             {{"ectophys", BehaviourRules::ectophys},
                                              {"nichemapr", BehaviourRules::nichemapr}},
                                             "behaviour_rules must be ectophys or nichemapr");
  return o;
}

}  // namespace frog
