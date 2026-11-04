// Runs the model and returns the results in memory (for the command-line program and R).
// A run is three independent choices:
//   mode: how the body temperature is found
//     transient     integrated through time with the body water
//     steady_state  the steady state of every row
//     given         read from the environment (temperature_core_C)
//   deb: the energy budget (src/deb/), in any mode
//   behaviour: in transient and steady_state runs from a microclimate

#ifndef ECTOPHYS_CORE_SIMULATION_H
#define ECTOPHYS_CORE_SIMULATION_H

#include "types.h"

#include <assert.h>

#include "arena.h"
#include "life_cycle.h"
#include "../io/environment.h"
#include "../io/parameters.h"
#include "../microhabitats/microhabitats.h"
#include "text.h"

// What a run reports besides its rows, as name and text.
struct InfoItem
{
    const char *name;
    const char *value;
};

// A run's rows and reports, in the arena given to the call.
struct SimulationResult
{
    Arena *arena;
    const char *columns[256]; // texts of the code
    u64 column_count;
    F64List values;    // row i column j at [i * column_count + j] (NaN = missing)
    InfoItem info[64]; // how the run ended, solver steps
    u64 info_count;
    bool stopped_early;
    f64 stop_time_s;
    const char *stop_reason; // a text of the code
};

// copies value into the arena of the result
static void add_info(SimulationResult *result, const char *name, const char *value)
{
    assert(result->info_count < array_count(result->info));
    InfoItem item = {name, copy_text(result->arena, value)};
    result->info[result->info_count++] = item;
}

static u64 result_rows(const SimulationResult *result)
{
    return result->column_count == 0 ? 0 : result->values.count / result->column_count;
}

// A run in one place, from a table.
inline SimulationResult run_simulation(const Parameters *parameters, const EnvironmentTable *environment, Arena *arena);
// A life cycle (core/life_cycle.h); from a microclimate, behaviour chooses the place every hour.
static SimulationResult run_simulation(const LifeCycle *cycle, const EnvironmentTable *environment, Arena *arena);
inline SimulationResult run_simulation(const LifeCycle *cycle, const Microclimate *microclimate, Arena *arena);

// The body geometry (areas, lengths, volume, internal conductances) for each standard mass.
static SimulationResult body_geometry(const Parameters *parameters, const Numbers *standard_masses_g, Arena *arena);
// T_c from Eq. 7 at steady state with the measured temperature_skin_C, as Tracy's Table 3.
static SimulationResult core_from_skin(const Parameters *parameters, const EnvironmentTable *environment, Arena *arena);

#endif
