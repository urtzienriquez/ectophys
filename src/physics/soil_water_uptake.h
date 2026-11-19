// Liquid water uptake m_s through the contact area from soil or water (Tracy 1976, Eq. 2 and
// Appendix I), soil properties after Campbell (1985).

#ifndef ECTOPHYS_PHYSICS_SOIL_WATER_UPTAKE_H
#define ECTOPHYS_PHYSICS_SOIL_WATER_UPTAKE_H

// m_s (kg / s, negative = loss), Eqs. 2 and I-13, t the time since the animal sat on this soil.
// Zero when Psi_soil is missing.
struct SoilUptake
{
    f64 uptake_kg_s;                   // m_s
    f64 uptake_equilibrium_kg_s;       // m_eq
    f64 soil_conductivity_kg_s_per_m3; // k_soil used
    f64 soil_diffusivity_m2_s;         // D used
};

// Campbell's relations at the potential of the conditions, with the soil of the place, else the
// parameters.
struct SoilProperties
{
    f64 conductivity_kg_s_per_m3; // k_soil
    f64 diffusivity_m2_s;         // D
    f64 water_content;            // theta_soil, m3 / m3
};
static SoilUptake soil_water_uptake(const Parameters *pars, const BodyGeometry *geometry, const Conditions *conditions,
                                    f64 time_since_contact_s, f64 water_potential_body_J_kg, f64 temperature_core_C);

#endif
