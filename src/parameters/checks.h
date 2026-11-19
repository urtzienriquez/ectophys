// Whether a parameter set can be run, checked once before it runs, where every route starts: each
// value alone (its range where it is read; check_each_value), then the values that must go together (those of the
// body, the metabolism, the energy budget and the behaviour) and the texts read with the whole set
// (the body states, the usual place). A wrong keyword fails where it is read (parameters.cpp). What
// needs the environment (the microclimate's depths, the pond, the hours of the periods) is checked
// where every route has it.

#ifndef ECTOPHYS_PARAMETERS_CHECKS_H
#define ECTOPHYS_PARAMETERS_CHECKS_H

// Fails (base/errors.h) on a value that cannot be, each value alone, beyond its range (checked where
// it is read, parameter_list.h): the values that belong to a microclimate, the compositions' four
// indices, whole numbers (substrate_soil_node, drinking_hours) and lists of their own shape
// (water_depth_range, retreat_depths_cm). The values that must go together are checked by
// check_parameters.
static void check_each_value(const Parameters *pars);
// Fails (base/errors.h) on a parameter set that cannot be run.
static void check_parameters(const Parameters *pars);

#endif
