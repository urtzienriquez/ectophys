#include "soil_water_uptake.h"

#include <algorithm>
#include <cmath>
#include <limits>

#include "constants.h"

namespace ectophys
{

double uptake_conductance(const Parameters *p, double temperature_core_C)
{
    // Tracy Fig. 13: K_frog = K_cold at T_c <= T_cold, K_warm at T_c >= T_warm, and
    //   K_frog = K_cold + (T_c - T_cold) / (T_warm - T_cold) (K_warm - K_cold) in between
    const double cold = p->uptake_cold_C;
    const double warm = p->uptake_warm_C;
    if (temperature_core_C <= cold)
        return p->uptake_conductance_cold;
    if (temperature_core_C >= warm)
        return p->uptake_conductance_warm;
    const double weight = (temperature_core_C - cold) / (warm - cold);
    return p->uptake_conductance_cold + weight * (p->uptake_conductance_warm - p->uptake_conductance_cold);
}

double scaled_erfc(double x)
{
    if (x < 5.0)
        return std::exp(x * x) * std::erfc(x);
    // asymptotic series (Abramowitz and Stegun 7.1.23):
    //   exp(x^2) erfc(x) = 1 / (x sqrt(pi)) sum_n (-1)^n 1 3 ... (2n - 1) / (2 x^2)^n
    const double inverse = 1.0 / (2.0 * x * x);
    double term = 1.0, sum = 1.0;
    for (int n = 1; n <= 6; ++n)
    {
        term *= -(2.0 * n - 1.0) * inverse;
        sum += term;
    }
    return sum / (x * std::sqrt(pi));
}

SoilHydraulics campbell_soil_hydraulics(const Parameters *p, double soil_water_potential_J_kg)
{
    SoilHydraulics soil = {};
    // saturated water content: theta_sat = 1 - rho_bulk / rho_mineral
    const double saturated_water_content = 1.0 - p->soil_bulk_density_Mg_m3 / p->soil_mineral_density_Mg_m3;
    const double air_entry = -std::fabs(p->soil_air_entry_J_kg); // psi_e
    const double b = p->soil_campbell_b;
    // wetter than the air-entry potential the soil is saturated: psi = min(Psi_soil, psi_e)
    const double potential = std::min(soil_water_potential_J_kg, air_entry);
    const double ratio = air_entry / potential; // psi_e / psi <= 1
    // Campbell (1985); Campbell and Norman (1998):
    //   theta_soil = theta_sat (psi_e / psi)^(1/b),  k_soil = K_sat (psi_e / psi)^(2 + 3/b)
    soil.water_content = saturated_water_content * std::pow(ratio, 1.0 / b);
    soil.conductivity = p->soil_saturated_conductivity_kg_s_m3 * std::pow(ratio, 2.0 + 3.0 / b);
    // Tracy Eq. I-9, as printed (p. 326): D = k_soil (d Psi_soil(matric) / d theta_soil),
    // with theta_soil in g/cm3 (Symbols); evaluated with theta_soil in m3/m3, so divided by
    // the density of water rho_w, and with Campbell's retention curve,
    // d(psi)/d(theta) = b |psi| / theta:
    //   D = k_soil d(psi)/d(theta) / rho_w = k_soil b |psi| / (rho_w theta_soil)
    soil.diffusivity = soil.conductivity * b * std::fabs(potential) / (1000.0 * soil.water_content);
    return soil;
}

SoilUptake soil_water_uptake(const Parameters *p, const ModelOptions *o, const BodyGeometry *geometry,
                             const Conditions *conditions, double time_since_contact_s,
                             double body_water_potential_J_kg, double temperature_core_C)
{
    SoilUptake result{0.0, 0.0, 0.0, 0.0, 0.0};
    if (std::isnan(conditions->soil_water_potential_J_kg))
        return result;

    double k_soil = conditions->soil_conductivity_kg_s_m3;
    double diffusivity = conditions->soil_diffusivity_m2_s;
    if (std::isnan(k_soil) || std::isnan(diffusivity))
    {
        if (o->soil_hydraulics == SoilHydraulicsModel::campbell)
        {
            const SoilHydraulics soil = campbell_soil_hydraulics(p, conditions->soil_water_potential_J_kg);
            if (std::isnan(k_soil))
                k_soil = soil.conductivity;
            if (std::isnan(diffusivity))
                diffusivity = soil.diffusivity;
        }
        else
        { // SoilHydraulicsModel::skin_limited
            if (std::isnan(k_soil))
                k_soil = std::numeric_limits<double>::infinity();
            if (std::isnan(diffusivity))
                diffusivity = 0.0;
        }
    }
    result.soil_conductivity_kg_s_m3 = k_soil;
    result.soil_diffusivity_m2_s = diffusivity;

    // radius of the contact r0: Appendix I writes the flux with r0, "the effective radius
    // of the frog surface through which water and energy is conducted", and Eq. 2 with
    // r0 = (A_v / (2 pi))^(1/2) (a hemisphere of area A_v); evaluated with pi r0^2 = A_v
    // ("disk", the default, which reproduces Tracy's Table 6), or as Eq. 2 ("printed")
    if (o->uptake_radius == UptakeRadius::disk)
    {
        result.contact_radius_m = std::sqrt(geometry->contact_area / pi);
    }
    else
    { // UptakeRadius::printed
        result.contact_radius_m = std::sqrt(geometry->contact_area / (2.0 * pi));
    }
    const double r0 = result.contact_radius_m;
    const double k_frog = uptake_conductance(p, temperature_core_C);
    const double potential_difference =
        conditions->soil_water_potential_J_kg - body_water_potential_J_kg; // Psi_soil - Psi
    // resistance of the skin, 1 / (2 pi r0^2 K_frog)
    const double skin_resistance = 1.0 / (2.0 * pi * r0 * r0 * k_frog);

    if (k_soil <= 0.0)
        return result; // soil cannot conduct
    if (std::isinf(k_soil))
    {
        // the soil never limits: m_s = m_eq = 2 pi r0^2 K_frog (Psi_soil - Psi)
        result.uptake_equilibrium_kg_s = potential_difference / skin_resistance;
        result.uptake_kg_s = result.uptake_equilibrium_kg_s;
        return result;
    }
    // the steady flux through the skin and the soil in series. Tracy Eq. 2, as printed (p. 294):
    //   m_eq = (Psi_soil - Psi_frog) {1 / (A_v K_frog) + 1 / [(2 pi A_v)^(1/2) k_soil]}
    // and Eq. I-13, as printed (p. 326):
    //   m_eq = (Psi_soil - Psi_frog) / [1 / (2 pi r0^2 K_frog) + 1 / (2 pi r0 k_soil)]
    // evaluated as Eq. I-13. Eq. 2 is I-13 with r0 = (A_v / (2 pi))^(1/2), but multiplies
    // by the sum of the two resistances where it must divide (a misprint: flux = potential
    // difference / resistance)
    result.uptake_equilibrium_kg_s = potential_difference / (skin_resistance + 1.0 / (2.0 * pi * r0 * k_soil));
    // the transient after the animal sits on the soil at t = 0. Eq. I-13, as printed:
    //   m_s = m_eq [1 + K_frog r0 exp(s)^2 erfc(s) / k_soil],
    //   s = (1 + K_frog r0 / k_soil) (D T / r0^2)^(1/2)
    // (Eq. 2 prints the same with exp(s^2) and r0 = (A_v / (2 pi))^(1/2)); evaluated with
    // exp(s^2), as in Eq. 2 and in the solution of the heat equation it comes from
    // (Carslaw and Jaeger 1959, which Tracy cites):
    //   m_s = m_eq [1 + (K_frog r0 / k_soil) exp(s^2) erfc(s)]
    const double ratio = k_frog * r0 / k_soil;
    double factor = 1.0;
    if (diffusivity > 0.0 && std::isfinite(time_since_contact_s) && time_since_contact_s >= 0.0)
    {
        const double s = (1.0 + ratio) * std::sqrt(diffusivity * time_since_contact_s) / r0;
        factor = 1.0 + ratio * scaled_erfc(s);
    }
    result.uptake_kg_s = result.uptake_equilibrium_kg_s * factor;
    return result;
}

} // namespace ectophys
