#include "evaporation.h"

#include <algorithm>
#include <cmath>

#include "air_properties.h"
#include "constants.h"

namespace ectophys
{

double humidity_skin_from_potential(double body_water_potential_J_kg, double temperature_skin_C)
{
    // Kelvin equation: h_s = exp(Psi M_w / (R T_s)), Psi in J/kg, T_s in K
    const double relative_humidity = 100.0 * std::exp(body_water_potential_J_kg * molar_mass_water /
                                                      (universal_gas_constant * celsius_to_kelvin(temperature_skin_C)));
    return std::min(relative_humidity, 100.0);
}

EvaporationInputs prepare_evaporation(const Parameters *p, const ModelOptions *o, const BodyGeometry *g,
                                      const AirState *air, double temperature_core_C, double body_water_potential_J_kg)
{
    EvaporationInputs in = {};
    in.saturated_skin = o->skin_humidity == SkinHumidity::saturated;
    in.skin_vapour_at_zero_below_zero = o->skin_below_zero == SkinBelowZero::at_zero_C;
    in.body_water_potential_J_kg = body_water_potential_J_kg;
    in.air_vapour_density = air->vapour_density;
    // eyes: free water while the core is in the open-eye window, eyes_open_min_C <= T_c <=
    // eyes_open_max_C; A_eyes = eyes_area_fraction (A_s + A_v)
    const bool eyes_open = temperature_core_C >= p->eyes_open_min_C && temperature_core_C <= p->eyes_open_max_C;
    in.eyes_area = eyes_open ? p->eyes_area_fraction * g->total_area : 0.0;
    // skin: the wet fraction of A_s less the open eyes, f_wet (A_s - A_eyes)
    in.wet_area = p->skin_wet_fraction * std::max(g->exposed_area - in.eyes_area, 0.0);
    in.skin_resistance_s_m = p->skin_resistance_s_m;
    return in;
}

} // namespace ectophys
