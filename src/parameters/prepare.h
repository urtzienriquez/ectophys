// A parameter set made ready for the model, once, before it runs: every value in its range
// (check_parameter_values), every text read (the options by option_of_text, the energy budget's and
// the run's too; the body states; the usual place) and the values that must go together checked:
// those of the shape, the energy budget and the behaviour. What needs the environment (the
// microclimate's depths, the pond, the hours of the periods) is checked where every route has it.
// A new option: its list in options.h, its field in ModelOptions, its choice here.

#ifndef ECTOPHYS_PARAMETERS_PREPARE_H
#define ECTOPHYS_PARAMETERS_PREPARE_H

#include "../base/types.h"

#include "options.h"
#include "parameters.h"

// The options of a parameter set, chosen and checked (a zero stub on an error).
static ModelOptions prepare_parameters(const Parameters *pars);

#endif
