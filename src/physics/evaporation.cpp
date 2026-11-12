#include "evaporation.h"
#include "../base/types.h"

#include <math.h>

#include "air_properties.h"
#include "constants.h"

static f64 humidity_skin_from_potential(f64 water_potential_body_J_kg, f64 temperature_skin_C)
{
    // Kelvin equation, Psi in J/kg, T_s in K
    const f64 relative_humidity = 100.0 * exp(water_potential_body_J_kg * molar_mass_water /
                                              (universal_gas_constant * celsius_to_kelvin(temperature_skin_C)));
    return minimum(relative_humidity, 100.0);
}

static EvaporationInputs prepare_evaporation(const Parameters *pars, const ModelOptions *opts,
                                             const BodyGeometry *geometry, const AirState *air, f64 temperature_core_C,
                                             f64 water_potential_body_J_kg)
{
    EvaporationInputs in = {};
    in.saturated_skin = opts->skin_humidity == SkinHumidity_saturated;
    in.skin_vapour_at_zero_below_zero = opts->skin_below_zero == SkinBelowZero_at_zero_C;
    in.water_potential_body_J_kg = water_potential_body_J_kg;
    in.vapour_density_air = air->vapour_density;
    // eyes open while eyes_open_min_C <= T_c <= eyes_open_max_C; A_eyes = eyes_area_fraction (A_s + A_v)
    const bool eyes_open = temperature_core_C >= pars->eyes_open_min_C && temperature_core_C <= pars->eyes_open_max_C;
    in.eyes_area_m2 = eyes_open ? pars->eyes_area_fraction * geometry->total_area_m2 : 0.0;
    // f_wet (A_s - A_eyes)
    in.wet_area_m2 = pars->skin_wet_fraction * maximum(geometry->exposed_area_m2 - in.eyes_area_m2, 0.0);
    in.skin_resistance_s_m = pars->skin_resistance_s_m;
    return in;
}
