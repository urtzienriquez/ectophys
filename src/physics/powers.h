// Small powers as multiplications and roots: as pow() to within a few ulp, much cheaper.

#ifndef ECTOPHYS_PHYSICS_POWERS_H
#define ECTOPHYS_PHYSICS_POWERS_H

#include "../core/types.h"

#include <math.h>

static f64 cube(f64 x)
{
    return x * x * x;
}

static f64 fourth_power(f64 x)
{
    const f64 squared = x * x;
    return squared * squared;
}

// x^(3/2)
static f64 three_halves_power(f64 x)
{
    return x * sqrt(x);
}

// 10^x, as exp(x ln 10)
static f64 power_of_ten(f64 x)
{
    return exp(2.302585092994045684 * x);
}

#endif
