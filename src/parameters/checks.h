// Whether a parameter set can be run, checked once where every route starts. Keywords are checked
// when read, what needs the environment where it is given.

#ifndef ECTOPHYS_PARAMETERS_CHECKS_H
#define ECTOPHYS_PARAMETERS_CHECKS_H

// Fails on single values beyond their range check (whole numbers, compositions, shaped lists).
static void check_each_value(const Parameters *pars);
// Fails on values that must go together, and on texts read with the whole set.
static void check_parameters(const Parameters *pars);

#endif
