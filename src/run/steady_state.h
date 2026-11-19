// Mode steady_state: each row's body temperature is the steady state of Eq. 7 at fixed hydration;
// behaviour chooses from the previous hour's temperature, the budget advances row to row.

#ifndef ECTOPHYS_RUN_STEADY_STATE_H
#define ECTOPHYS_RUN_STEADY_STATE_H

// arena: the run's own memory, given back by the caller
static void run_steady_state(const LifeCycle *cycle, RunEnvironment environment, SimulationResult *result,
                             Arena *arena);

#endif
