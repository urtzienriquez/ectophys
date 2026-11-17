#include "water_potential.h"
#include "../base/types.h"

#include <math.h>

#include "../physics/constants.h"

static f64 water_potential(const Parameters *pars, const ModelOptions *opts, f64 hydration)
{
    if (opts->water_potential == WaterPotential_specific_hydration)
    {
        // NicheMapR: d(Psi) = d(m) / (s m) from theta = 1: Psi = Psi_full + ln(theta) / s
        const f64 potential =
            pars->water_potential_full_J_kg + log(maximum(hydration, 1e-6)) / pars->specific_hydration_per_J_kg;
        return minimum(potential, 0.0);
    }
    // Tracy Eq. 19, printed: Psi_frog = -0.000284802 theta^3 + 0.0773427 theta^2 - 7.03223 theta
    // + 0.0214809 (bars, theta in %); evaluated with the constant 214.809 (parameter_list.h),
    // Theta = 100 min(theta, 1), sign of a water potential:
    //   -Psi (bar) = c0 + c1 Theta + c2 Theta^2 + c3 Theta^3;  1 bar = 100 J/kg
    const f64 percent = minimum(hydration * 100.0, 100.0);
    f64 suction_bars = 0.0;
    f64 power = 1.0;
    for (u64 coefficient_index = 0; coefficient_index < pars->water_potential_polynomial_bar.count; ++coefficient_index)
    {
        f64 coefficient = pars->water_potential_polynomial_bar.values[coefficient_index];
        suction_bars += coefficient * power;
        power *= percent;
    }
    return -maximum(suction_bars, 0.0) * joules_per_kilogram_per_bar;
}
