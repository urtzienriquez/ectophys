// Mode transient: body temperature and water integrated through time, with animal, thirst, place
// and energy budget settled hourly; events stop the run or rehydrate the animal.

#ifndef ECTOPHYS_RUN_TRANSIENT_H
#define ECTOPHYS_RUN_TRANSIENT_H

// arena: the run's own memory (its animals, targets and times), given back by the caller
static void run_transient(const LifeCycle *cycle, RunEnvironment environment, SimulationResult *result, Arena *arena);

#endif
