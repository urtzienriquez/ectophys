#include "water_properties.h"
#include "../core/types.h"

#include <math.h>

#include "constants.h"
#include "powers.h"

// Kell's numerator and its slope, N(t) and dN/dt (water_density_kg_m3())
const f64 kell[6] = {999.83952, 16.945176, -7.9870401e-3, -46.170461e-6, 105.56302e-9, -280.54253e-12};
const f64 kell_denominator = 16.879850e-3;

static f64 kell_numerator(f64 t)
{
    return kell[0] + t * (kell[1] + t * (kell[2] + t * (kell[3] + t * (kell[4] + t * kell[5]))));
}

static f64 kell_numerator_slope(f64 t)
{
    return kell[1] + t * (2.0 * kell[2] + t * (3.0 * kell[3] + t * (4.0 * kell[4] + t * 5.0 * kell[5])));
}

// Kell (1975), as printed in Jones and Harris (1992, Eq. 1, p. 335), t in C (IPTS-68),
// 0-150 C:
//   rho = (999.83952 + 16.945176 t - 7.9870401e-3 t^2 - 46.170461e-6 t^3
//          + 105.56302e-9 t^4 - 280.54253e-12 t^5) / (1 + 16.897850e-3 t)
// evaluated with 16.879850e-3 in the denominator for the printed 16.897850e-3, a
// transposition: 16.879850e-3 gives the densities of their Table 2 (air-free water from
// Kell's data, p. 338; 998.203 kg/m3 at 20 C), the printed value 997.94; and with t on
// ITS-90 (the scales differ by less than 0.03 K here)
static f64 water_density_kg_m3(f64 t)
{
    return kell_numerator(t) / (1.0 + kell_denominator * t);
}

// Jamieson et al. (1969), as printed in Sharqawy et al. (2010, Table 3, Eq. 9, p. 360),
// 273.15-453.15 K:
//   c = A + B T + C T^2 + D T^3 (kJ / (kg K), T in K), A = 5.328 - 9.76e-2 S + 4.04e-4 S^2,
//   B = -6.913e-3 + 7.351e-4 S - 3.15e-6 S^2, C = 9.6e-6 - 1.927e-6 S + 8.23e-9 S^2,
//   D = 2.5e-9 + 1.666e-9 S - 7.125e-12 S^2
// evaluated for fresh water, salinity S = 0, in J / (kg K)
static f64 water_specific_heat_J_kg_K(f64 temperature_C)
{
    const f64 kelvin = celsius_to_kelvin(temperature_C);
    return 1000.0 * (5.328 + kelvin * (-6.913e-3 + kelvin * (9.6e-6 + kelvin * 2.5e-9)));
}

static LiquidWater liquid_water(WaterProperties properties, f64 temperature_C)
{
    LiquidWater w = {};
    if (properties == WaterProperties_polynomials)
    {
        // low-order polynomials in 0-40 C: conductivity k_w, kinematic viscosity nu_w, thermal
        // diffusivity kappa_w and expansion coefficient beta_w (at least 1e-5 / K)
        const f64 t = minimum(maximum(temperature_C, 0.0), 40.0);
        w.conductivity_W_m_K = 0.5694 + 1.876e-3 * t - 7.97e-6 * t * t;
        w.viscosity_m2_s = 1.792e-6 / (1.0 + 0.03368 * t + 2.21e-4 * t * t);
        w.diffusivity_m2_s = 1.33e-7 * (1.0 + 2.6e-3 * t);
        w.expansion_per_K = maximum((-6.8e-5 + 1.67e-5 * t - 1.0e-7 * t * t), 1.0e-5);
        return w;
    }
    // reference, within 0-96.85 C (the range of the conductivity, 274-370 K, extrapolated by
    // less than 1 K down to 0 C)
    const f64 t = minimum(maximum(temperature_C, 0.0), 96.85);
    const f64 kelvin = celsius_to_kelvin(t);
    const f64 density = water_density_kg_m3(t);
    // viscosity, Kestin, Sokolov and Wakeham (1978, Eq. 16, p. 946), -8 to 150 C:
    //   log[mu(t) / mu(20 C)] = (20 - t) / (t + 96) [1.2378 - 1.303e-3 (20 - t)
    //                           + 3.06e-6 (20 - t)^2 + 2.55e-8 (20 - t)^3]
    // with mu(20 C) = 1002.0 uPa s (p. 941); evaluated as printed, log of base 10 (that of
    // their tabulated ratios)
    const f64 below_20 = 20.0 - t;
    const f64 viscosity_dynamic =
        1002.0e-6 * power_of_ten(below_20 / (t + 96.0) *
                                 (1.2378 + below_20 * (-1.303e-3 + below_20 * (3.06e-6 + below_20 * 2.55e-8))));
    // conductivity, Ramires et al. (1995, Eqs. 2-4, p. 1379), 274-370 K:
    //   lambda / lambda(298.15 K) = -1.48445 + 4.12292 T* - 1.63866 T*^2,  T* = T / 298.15,
    //   lambda(298.15 K, 0.1 MPa) = 0.6065 W / (m K)
    const f64 reduced = kelvin / 298.15;
    w.conductivity_W_m_K = 0.6065 * (-1.48445 + 4.12292 * reduced - 1.63866 * reduced * reduced);
    // specific heat, Jamieson et al. (1969; water_specific_heat_J_kg_K())
    const f64 specific_heat = water_specific_heat_J_kg_K(t);
    // nu_w = mu / rho, kappa_w = k / (rho c)
    w.viscosity_m2_s = viscosity_dynamic / density;
    w.diffusivity_m2_s = w.conductivity_W_m_K / (density * specific_heat);
    // beta_w = -(1 / rho) d rho / dt of Kell's rho = N / (1 + b t):  beta_w = b / (1 + b t) - N' / N
    // (negative below the density maximum, about 4 C)
    w.expansion_per_K = kell_denominator / (1.0 + kell_denominator * t) - kell_numerator_slope(t) / kell_numerator(t);
    return w;
}
