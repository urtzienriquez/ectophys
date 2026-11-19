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

// Fails (base/errors.h) on a value out of its range, each value alone, whatever the options: those
// that must be positive or fractions, the initial and lethal hydration, the shade, the food
// density of each kind of place, the values that belong to a microclimate, whole numbers
// (substrate_soil_node, drinking_hours) and lists of their own shape (water_depth_range,
// retreat_depths_cm). The values that must go together are checked by prepare_parameters.
static void check_parameter_values(const Parameters *pars);
// The options of a parameter set, chosen and checked (a zero stub on an error).
static ModelOptions prepare_parameters(const Parameters *pars);

#endif
