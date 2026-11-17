// Mode steady_state: each row's body temperature is the steady state of Eq. 7 at fixed
// hydration. From a microclimate, behaviour chooses the place from the previous hour's
// temperature, with equilibrium soil uptake. With the DEB model the rows are a time series:
// the budget advances to the next row at the row's steady-state temperature.

#ifndef ECTOPHYS_RUN_STEADY_STATE_H
#define ECTOPHYS_RUN_STEADY_STATE_H

#include "../animal/life_cycle.h"
#include "output.h"
#include "simulation.h"

// arena: the run's own memory, given back by the caller
static void run_steady_state(const LifeCycle *cycle, RunEnvironment environment, SimulationResult *result,
                             Arena *arena);

#endif
