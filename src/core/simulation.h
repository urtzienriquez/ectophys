// Runs the model in one of its modes and returns the results in memory. Used by the
// command-line program (which writes them to CSV) and by the R interface (which returns
// them to R as a data frame).
//
//   transient          integrate T_c and body water through the environment time series
//   steady_state       steady-state T_c, T_s and fluxes for every environment row
//   core_from_skin     T_c from Eq. 7 given temperature_skin_C in every row
//   geometry           areas and conductances (one row per environment row, or one row)

#ifndef ECTOPHYS_CORE_SIMULATION_H
#define ECTOPHYS_CORE_SIMULATION_H

#include <string>
#include <utility>
#include <vector>

#include "../io/environment.h"
#include "../io/parameters.h"
#include "../microhabitats/microhabitats.h"

namespace ectophys {

struct SimulationResult {
  std::vector<std::string> columns;            // column names
  std::vector<std::vector<double>> rows;       // one vector per output row (NaN = missing)
  std::vector<std::pair<std::string, std::string>> info;  // how the run ended, solver steps
  bool stopped_early = false;
  double stop_time_s = 0.0;
  std::string stop_reason;
};

// `environment` may be null only in geometry mode.
SimulationResult run_simulation(const Parameters& parameters, const EnvironmentTable* environment);
// A transient run from a microclimate, among whose places (the surface at any shade,
// retreats) behaviour chooses every hour (behaviour/behaviour.h).
SimulationResult run_simulation(const Parameters& parameters, const Microclimate& microclimate);

}  // namespace ectophys

#endif
