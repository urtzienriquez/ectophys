// Evaporation from skin and eyes (Tracy 1976, Eq. 3):
//   skin_humidity = saturated          100% (Tracy)
//                 = water_potential    h_s = exp(Psi M_w / (R T)) (Kelvin equation)
//   skin_below_zero = skin_temperature vapour over ice at the skin temperature
//                   = at_zero_C        evaluated at 0 C
// Skin: boundary layer in series with a skin resistance; open eyes with no skin resistance (water
// potential, at_zero_C and eyes as NicheMapR, Kearney and Porter 2020). Below 0 C at the skin
// temperature the water is ice: it sublimates (latent heats of vaporisation and fusion). Respiratory loss is in
// physiology/metabolism_respiration.h.

#ifndef ECTOPHYS_PHYSICS_EVAPORATION_H
#define ECTOPHYS_PHYSICS_EVAPORATION_H

#include "../base/types.h"

#include "../animal/geometry.h"
#include "../parameters/options.h"
#include "../parameters/parameters.h"
#include "air_properties.h"
#include "constants.h"

// Skin relative humidity (%) in equilibrium with Psi (J/kg): h_s = exp(Psi M_w / (R T_s)), <= 100%.
static f64 humidity_skin_from_potential(f64 water_potential_body_J_kg, f64 temperature_skin_C);

// The parts independent of skin temperature.
struct EvaporationInputs
{
    bool saturated_skin;
    bool skin_vapour_held_at_0_C; // skin vapour density at 0 C if T_s < 0
    f64 water_potential_body_J_kg;
    f64 vapour_density_air_kg_m3; // rho_a
    f64 eyes_area_m2;             // open eyes, m2
    f64 wet_area_m2;              // evaporating skin, f_wet (A_s - eyes), m2
    f64 skin_resistance_s_m;      // r_skin
};
static EvaporationInputs prepare_evaporation(const Parameters *pars, const ModelOptions *opts,
                                             const BodyGeometry *geometry, const AirState *air, f64 temperature_core_C,
                                             f64 water_potential_body_J_kg);

struct Evaporation
{
    f64 humidity_skin_percent; // h_s
    f64 evaporation_kg_s;      // m_a, skin (Eq. 3)
    f64 eyes_kg_s;             // eyes
    f64 evaporation_W;         // latent heat of both, L (m_a + eyes)
};
// Evaporation at T_s with h_D (m/s). Inline: evaluated at every step of the skin-temperature solver.
static Evaporation evaporation(const EvaporationInputs *in, f64 temperature_skin_C, f64 mass_transfer_coefficient)
{
    Evaporation result = {};
    // skin humidity: 100%, or h_s = exp(Psi M_w / (R T_s))
    result.humidity_skin_percent =
        in->saturated_skin ? 100.0 : humidity_skin_from_potential(in->water_potential_body_J_kg, temperature_skin_C);
    // rho_s = h_s rho_sat(T_s); below 0 C over ice at T_s, or at 0 C with at_zero_C (NicheMapR;
    // overestimates winter loss of an exposed amphibian)
    const f64 vapour_temperature_C =
        in->skin_vapour_held_at_0_C ? maximum(temperature_skin_C, 0.0) : temperature_skin_C;
    const f64 vapour_density_skin = vapour_density(vapour_temperature_C, result.humidity_skin_percent);
    const f64 vapour_density_difference = vapour_density_skin - in->vapour_density_air_kg_m3; // rho_s - rho_a
    // eyes: m_eyes = A_eyes h_D (rho_s - rho_a)
    result.eyes_kg_s = in->eyes_area_m2 * mass_transfer_coefficient * vapour_density_difference;
    // Tracy Eq. 3 (p. 295): m_a = A_s h_D (rho_s - rho_a), rho_s saturated; evaluated
    //   m_a = f_wet (A_s - A_eyes) (rho_s - rho_a) / (1 / h_D + r_skin),  rho_s = h_s rho_sat(T_s)
    // (the printed form with the defaults f_wet = 1, r_skin = 0, no eyes, h_s = 100%)
    const f64 skin_conductance = 1.0 / (1.0 / mass_transfer_coefficient + in->skin_resistance_s_m);
    result.evaporation_kg_s = in->wet_area_m2 * skin_conductance * vapour_density_difference;
    // q_evap = L (m_a + m_eyes): L = L_v(T_s), plus L_f from ice (below 0 C, unless at_zero_C)
    const bool from_ice = vapour_temperature_C < 0.0;
    const f64 latent_heat_J_kg =
        latent_heat_of_vaporisation(temperature_skin_C) + (from_ice ? latent_heat_of_fusion_J_kg : 0.0);
    result.evaporation_W = latent_heat_J_kg * (result.evaporation_kg_s + result.eyes_kg_s);
    return result;
}

#endif
