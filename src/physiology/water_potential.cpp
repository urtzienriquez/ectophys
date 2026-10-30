#include "water_potential.h"

#include <algorithm>
#include <cmath>

#include "../physics/constants.h"

namespace ectophys
{

double water_potential(const Parameters *p, const ModelOptions *o, double hydration)
{
    if (o->water_potential == WaterPotential::specific_hydration)
    {
        // NicheMapR's ectotherm model: d(Psi) = d(m) / (s m), integrated from full hydration (theta = 1):
        //   Psi = Psi_full + ln(theta) / s
        const double potential =
            p->water_potential_full_J_kg + std::log(std::max(hydration, 1e-6)) / p->specific_hydration_per_J_kg;
        return std::min(potential, 0.0);
    }
    // Tracy Eq. 19, as printed, the suction Psi_frog (bars) at the hydration level theta_frog (%):
    //   Psi_frog = -0.000284802 theta^3 + 0.0773427 theta^2 - 7.03223 theta + 0.0214809
    // evaluated with the constant corrected to 214.809 (parameters.h), in increasing powers,
    // with Theta = 100 min(theta, 1) and the sign of a water potential (<= 0, J/kg):
    //   -Psi (bar) = c0 + c1 Theta + c2 Theta^2 + c3 Theta^3;  1 bar = 100 J/kg
    const double percent = std::min(hydration * 100.0, 100.0);
    double suction_bars = 0.0;
    double power = 1.0;
    for (double coefficient : p->water_potential_polynomial)
    {
        suction_bars += coefficient * power;
        power *= percent;
    }
    return -std::max(suction_bars, 0.0) * joules_per_kilogram_per_bar;
}

} // namespace ectophys
