// Mode given: with the weather columns, the fluxes at each row's temperature_core_C; with
// the DEB model, the budget through the rows (row i's temperature_core_C and foraging hold
// until row i + 1). At least one of the two is needed.

#ifndef ECTOPHYS_RUN_GIVEN_H
#define ECTOPHYS_RUN_GIVEN_H

#include "../environment/conditions.h"
#include "../parameters/parameters.h"
#include "output.h"

static void run_given(const Parameters *pars, const ModelOptions *opts, const EnvironmentTable *environment,
                      SimulationResult *result); // opts: prepared

#endif
