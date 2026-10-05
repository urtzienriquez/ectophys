#include "water_potential.h"

#include <algorithm>
#include <cmath>

#include "../physics/constants.h"

namespace frog {

double water_potential(const Parameters& p, const ModelOptions& o, double hydration_level) {
  if (o.water_potential_model == WaterPotentialModel::specific_hydration) {
    // NicheMapR: d(psi) = d(m) / (s m), integrated from full hydration
    const double potential = p.water_potential_full_hydration_J_kg +
                             std::log(std::max(hydration_level, 1e-6)) / p.specific_hydration_per_J_kg;
    return std::min(potential, 0.0);
  }
  const double percent = std::min(hydration_level * 100.0, 100.0);
  double suction_bars = 0.0;
  double power = 1.0;
  for (double coefficient : p.water_potential_polynomial) {
    suction_bars += coefficient * power;
    power *= percent;
  }
  return -std::max(suction_bars, 0.0) * joules_per_kilogram_per_bar;
}

}  // namespace frog
