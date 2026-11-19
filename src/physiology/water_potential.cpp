static f64 water_potential(const Parameters *pars, f64 hydration)
{
    if (pars->water_potential == WaterPotential_specific_hydration)
    {
        // NicheMapR: d(Psi) = d(m) / (s m) from theta = 1: Psi = Psi_full + ln(theta) / s
        const f64 potential =
            pars->water_potential_full_J_kg + log(maximum(hydration, 1e-6)) / pars->specific_hydration_per_J_kg;
        return minimum(potential, 0.0);
    }
    // Tracy Eq. 19: -Psi (bar) = c0 + c1 Theta + c2 Theta^2 + c3 Theta^3, Theta = 100 min(theta, 1);
    // printed constant 0.0214809, used 214.809 (parameter_list.h); 1 bar = 100 J/kg
    const f64 percent = minimum(hydration * 100.0, 100.0);
    f64 suction_bars = 0.0;
    f64 power = 1.0;
    for (u64 coefficient_index = 0; coefficient_index < pars->water_potential_polynomial_bar.count; ++coefficient_index)
    {
        f64 coefficient = pars->water_potential_polynomial_bar.numbers[coefficient_index];
        suction_bars += coefficient * power;
        power *= percent;
    }
    return -maximum(suction_bars, 0.0) * joules_per_kilogram_per_bar;
}
