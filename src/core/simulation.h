// Runs the model and returns the results in memory. Used by the command-line program
// (which writes them to CSV) and by the R interface (which returns them to R as a data
// frame). Three independent choices make a run:
//   mode, how the body temperature is found:
//     transient     integrated through time with the body water (and the energy budget)
//     steady_state  the steady state of every row (a time series with the energy budget)
//     given         read from the environment (temperature_core_C), e.g. measured
//   deb, the energy budget (src/deb/): on or off in every mode
//   behaviour (regulation = temperature and/or water): in transient and steady-state runs
//     from a microclimate
// and two calculations are not runs: body_geometry() and core_from_skin().

#ifndef ECTOPHYS_CORE_SIMULATION_H
#define ECTOPHYS_CORE_SIMULATION_H

#include <string>
#include <utility>
#include <vector>

#include "../io/environment.h"
#include "../io/parameters.h"
#include "../microhabitats/microhabitats.h"
#include "life_cycle.h"

namespace ectophys
{

struct SimulationResult
{
    std::vector<std::string> columns;                      // column names
    std::vector<std::vector<double>> rows;                 // one vector per output row (NaN = missing)
    std::vector<std::pair<std::string, std::string>> info; // how the run ended, solver steps
    bool stopped_early = false;
    double stop_time_s = 0.0;
    std::string stop_reason;
};

// A run in one place, whose environment is the table.
SimulationResult run_simulation(const Parameters *parameters, const EnvironmentTable *environment);
// A run from a microclimate (mode transient or steady_state), among whose places (the
// surface at any shade, retreats, water) behaviour chooses every hour (behaviour/behaviour.h).
SimulationResult run_simulation(const Parameters *parameters, const Microclimate *microclimate);
// The same for a life cycle: the animal changes with its stage (set by the energy budget)
// and in its periods (core/life_cycle.h).
SimulationResult run_simulation(const LifeCycle *cycle, const EnvironmentTable *environment);
SimulationResult run_simulation(const LifeCycle *cycle, const Microclimate *microclimate);

// The body geometry (areas, lengths, volume, internal conductances) for each standard mass.
SimulationResult body_geometry(const Parameters *parameters, const std::vector<double> *standard_masses_g);
// T_c from Eq. 7 at steady state with the measured skin temperature (temperature_skin_C)
// of every row, as Tracy's Table 3.
SimulationResult core_from_skin(const Parameters *parameters, const EnvironmentTable *environment);

} // namespace ectophys

#endif
