// Evaporation from skin and open eyes (Tracy 1976, Eq. 3), the skin saturated or in equilibrium with
// the body's water potential (as NicheMapR, Kearney and Porter 2020).

#ifndef ECTOPHYS_PHYSICS_EVAPORATION_H
#define ECTOPHYS_PHYSICS_EVAPORATION_H

// Skin relative humidity (%) in equilibrium with Psi (J/kg), Kelvin equation: h_s = exp(Psi M_w / (R T_s)), <= 100%.
static f64 humidity_skin_from_potential(f64 water_potential_body_J_kg, f64 temperature_skin_C);

// The parts independent of skin temperature.
struct EvaporationInputs
{
    bool saturated_skin;
    f64 water_potential_body_J_kg;
    f64 vapour_density_air_kg_m3; // rho_a
    f64 eyes_area_m2;             // open eyes
    f64 wet_area_m2;              // f_wet (A_s - A_eyes)
    f64 skin_resistance_s_m;      // r_skin
};
static EvaporationInputs evaporation_terms(const Parameters *pars, const BodyGeometry *geometry, const AirState *air,
                                           f64 temperature_core_C, f64 water_potential_body_J_kg);

struct Evaporation
{
    f64 humidity_skin_percent; // h_s
    f64 skin_kg_s;             // m_a (Eq. 3)
    f64 eyes_kg_s;
    f64 latent_heat_W; // L (m_a + m_eyes)
};
// Evaporation at T_s with h_D (m/s). Inline: evaluated at every step of the skin-temperature solver.
static Evaporation evaporation(const EvaporationInputs *in, f64 temperature_skin_C, f64 mass_transfer_coefficient)
{
    Evaporation result = {};
    result.humidity_skin_percent =
        in->saturated_skin ? 100.0 : humidity_skin_from_potential(in->water_potential_body_J_kg, temperature_skin_C);
    // rho_s = h_s rho_sat(T_s), over ice below 0 C
    const f64 vapour_density_skin = vapour_density_from_pressure(
        vapour_pressure_Pa(temperature_skin_C, result.humidity_skin_percent), temperature_skin_C);
    const f64 vapour_density_difference = vapour_density_skin - in->vapour_density_air_kg_m3; // rho_s - rho_a
    // eyes: m_eyes = A_eyes h_D (rho_s - rho_a)
    result.eyes_kg_s = in->eyes_area_m2 * mass_transfer_coefficient * vapour_density_difference;
    // Tracy Eq. 3 (p. 295), m_a = A_s h_D (rho_s - rho_a), generalised:
    // m_a = f_wet (A_s - A_eyes) (rho_s - rho_a) / (1 / h_D + r_skin), rho_s = h_s rho_sat(T_s)
    const f64 skin_conductance = 1.0 / (1.0 / mass_transfer_coefficient + in->skin_resistance_s_m);
    result.skin_kg_s = in->wet_area_m2 * skin_conductance * vapour_density_difference;
    // q_evap = L (m_a + m_eyes), L = L_v(T_s) below 0 C too: adding L_f would make Eq. 6 jump at 0 C
    result.latent_heat_W = latent_heat_of_vaporisation(temperature_skin_C) * (result.skin_kg_s + result.eyes_kg_s);
    return result;
}

#endif
