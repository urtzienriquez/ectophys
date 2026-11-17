// Mode transient: the body temperature and water integrated through time (numerics/ode_solver.h),
// hour by hour: at every hour the animal of the life cycle, thirst, the place (behaviour, from
// a microclimate) and the energy budget; events stop a run or rehydrate the animal.

#ifndef ECTOPHYS_RUN_TRANSIENT_H
#define ECTOPHYS_RUN_TRANSIENT_H

#include "../animal/life_cycle.h"
#include "output.h"
#include "simulation.h"

// arena: the run's own memory (its animals, targets and times), given back by the caller
static void run_transient(const LifeCycle *cycle, RunEnvironment environment, SimulationResult *result, Arena *arena);

#endif
