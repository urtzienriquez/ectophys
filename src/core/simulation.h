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

#include "types.h"

#include <string>
#include <vector>

#include "life_cycle.h"
#include "../io/environment.h"
#include "../io/parameters.h"
#include "../microhabitats/microhabitats.h"

// An item of what a run reports besides its rows, as text.
struct InfoItem
{
    std::string name;
    std::string value;
};

struct SimulationResult
{
    std::vector<std::string> columns; // column names
    std::vector<f64> values; // the rows one after another, row i column j at [i * columns.size() + j] (NaN = missing)
    std::vector<InfoItem> info; // how the run ended, solver steps
    bool stopped_early;
    f64 stop_time_s;
    std::string stop_reason;
};

// the number of rows of a result
static u64 result_rows(const SimulationResult *result)
{
    return result->columns.empty() ? 0 : result->values.size() / result->columns.size();
}

// A run in one place, whose environment is the table.
inline SimulationResult run_simulation(const Parameters *parameters, const EnvironmentTable *environment);
// The same for a life cycle: the animal changes with its stage (set by the energy budget)
// and in its periods (core/life_cycle.h). From a microclimate (mode transient or
// steady_state), behaviour chooses every hour among its places (the surface at any shade,
// retreats, water; behaviour/behaviour.h).
static SimulationResult run_simulation(const LifeCycle *cycle, const EnvironmentTable *environment);
inline SimulationResult run_simulation(const LifeCycle *cycle, const Microclimate *microclimate);

// The body geometry (areas, lengths, volume, internal conductances) for each standard mass.
static SimulationResult body_geometry(const Parameters *parameters, const std::vector<f64> *standard_masses_g);
// T_c from Eq. 7 at steady state with the measured skin temperature (temperature_skin_C)
// of every row, as Tracy's Table 3.
static SimulationResult core_from_skin(const Parameters *parameters, const EnvironmentTable *environment);

#endif
