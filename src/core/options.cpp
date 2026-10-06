#include "options.h"

#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace ectophys {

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
                           {"custom", Shape::custom}},
                          "shape must be tracy_frog, lizard, cylinder, ellipsoid or custom");
  o.conduction = choose<Conduction>(
      p.conduction,
      {{"tracy_hemisphere", Conduction::tracy_hemisphere},
       {"uniform_heat_generation", Conduction::uniform_heat_generation}},
      "conduction must be tracy_hemisphere or uniform_heat_generation");
  o.convection = choose<Convection>(p.convection,
                                    {{"tracy_frog", Convection::tracy_frog},
                                     {"mixed", Convection::mixed}},
                                    "convection must be tracy_frog or mixed");
  o.orientation = choose<Orientation>(p.orientation,
                                     {{"normal_to_sun", Orientation::normal_to_sun},
                                      {"parallel_to_sun", Orientation::parallel_to_sun},
                                      {"average", Orientation::average}},
                                     "orientation must be normal_to_sun, parallel_to_sun or average");
  o.silhouette = choose<Silhouette>(p.silhouette,
                                             {{"zenith", Silhouette::zenith},
                                              {"normal_parallel", Silhouette::normal_parallel}},
                                             "silhouette must be zenith or normal_parallel");
  o.skin_humidity = choose<SkinHumidity>(p.skin_humidity,
                                         {{"saturated", SkinHumidity::saturated},
                                          {"water_potential", SkinHumidity::water_potential}},
                                         "skin_humidity must be saturated or water_potential");
  o.skin_below_zero = choose<SkinBelowZero>(
      p.skin_below_zero,
      {{"skin_temperature", SkinBelowZero::skin_temperature},
       {"at_zero_C", SkinBelowZero::at_zero_C}},
      "skin_below_zero must be skin_temperature or at_zero_C");
  o.water_potential = choose<WaterPotential>(
      p.water_potential,
      {{"polynomial", WaterPotential::polynomial},
       {"specific_hydration", WaterPotential::specific_hydration}},
      "water_potential must be polynomial or specific_hydration");
  o.soil_hydraulics = choose<SoilHydraulicsModel>(p.soil_hydraulics,
                                                  {{"campbell", SoilHydraulicsModel::campbell},
                                                   {"skin_limited", SoilHydraulicsModel::skin_limited}},
                                                  "soil_hydraulics must be campbell or skin_limited");
  o.uptake_radius = choose<UptakeRadius>(p.uptake_radius,
                                                    {{"disk", UptakeRadius::disk},
                                                     {"printed", UptakeRadius::printed}},
                                                    "uptake_radius must be disk or printed");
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
                                             {{"target_range", BehaviourRules::target_range},
                                              {"thresholds", BehaviourRules::thresholds}},
                                             "behaviour_rules must be target_range or thresholds");
  return o;
}

}  // namespace ectophys
