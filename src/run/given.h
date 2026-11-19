// Mode given: fluxes at each row's temperature_core_C (needs the weather columns) and/or the
// energy budget through the rows (row i's values hold until row i + 1).

#ifndef ECTOPHYS_RUN_GIVEN_H
#define ECTOPHYS_RUN_GIVEN_H

static void run_given(const Parameters *pars, const EnvironmentTable *environment,
                      SimulationResult *result); // pars: checked (check_parameters)

#endif
