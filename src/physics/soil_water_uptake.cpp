#include "soil_water_uptake.h"
#include "../base/types.h"

#include <math.h>

#include "constants.h"

static f64 uptake_conductance(const Parameters *pars, f64 temperature_core_C)
{
    // Tracy Fig. 13: K_cold at T_c <= T_cold, K_warm at T_c >= T_warm, linear in between
    const f64 cold = pars->uptake_cold_C;
    const f64 warm = pars->uptake_warm_C;
    if (temperature_core_C <= cold)
    {
        return pars->uptake_conductance_cold_kg_s_per_m4;
    }
    if (temperature_core_C >= warm)
    {
        return pars->uptake_conductance_warm_kg_s_per_m4;
    }
    const f64 weight = (temperature_core_C - cold) / (warm - cold);
    return pars->uptake_conductance_cold_kg_s_per_m4 +
           weight * (pars->uptake_conductance_warm_kg_s_per_m4 - pars->uptake_conductance_cold_kg_s_per_m4);
}

static f64 scaled_erfc(f64 x)
{
    if (x < 5.0)
    {
        return exp(x * x) * erfc(x);
    }
    // asymptotic series (Abramowitz and Stegun 7.1.23):
    //   exp(x^2) erfc(x) = 1 / (x sqrt(pi)) sum_n (-1)^n 1 3 ... (2n - 1) / (2 x^2)^n
    const f64 inverse = 1.0 / (2.0 * x * x);
    f64 term = 1.0, sum = 1.0;
    for (s32 n = 1; n <= 6; ++n)
    {
        term *= -(2.0 * n - 1.0) * inverse;
        sum += term;
    }
    return sum / (x * sqrt(pi));
}

// the soil of the place where it gives it, else the parameter
static f64 soil_of_place_or_parameter(f64 place, f64 parameter)
{
    return isnan(place) ? parameter : place;
}

static SoilProperties campbell_soil_hydraulics(const Parameters *pars, const Conditions *conditions)
{
    SoilProperties soil = {};
    const f64 bulk_density =
        soil_of_place_or_parameter(conditions->soil_bulk_density_Mg_m3, pars->soil_bulk_density_Mg_m3);
    const f64 mineral_density =
        soil_of_place_or_parameter(conditions->soil_mineral_density_Mg_m3, pars->soil_mineral_density_Mg_m3);
    const f64 saturated_conductivity = soil_of_place_or_parameter(conditions->soil_saturated_conductivity_kg_s_per_m3,
                                                                  pars->soil_saturated_conductivity_kg_s_per_m3);
    // theta_sat = 1 - rho_bulk / rho_mineral
    const f64 saturated_water_content = 1.0 - bulk_density / mineral_density;
    const f64 air_entry =
        -fabs(soil_of_place_or_parameter(conditions->soil_air_entry_J_kg, pars->soil_air_entry_J_kg)); // psi_e
    const f64 b = soil_of_place_or_parameter(conditions->soil_campbell_b, pars->soil_campbell_b);
    const f64 soil_water_potential_J_kg = conditions->soil_water_potential_J_kg;
    // saturated above the air-entry potential: psi = min(Psi_soil, psi_e)
    const f64 potential = minimum(soil_water_potential_J_kg, air_entry);
    const f64 ratio = air_entry / potential; // psi_e / psi <= 1
    // Campbell (1985); Campbell and Norman (1998):
    //   theta_soil = theta_sat (psi_e / psi)^(1/b),  k_soil = K_sat (psi_e / psi)^(2 + 3/b)
    soil.water_content = saturated_water_content * pow(ratio, 1.0 / b);
    soil.conductivity_kg_s_per_m3 = saturated_conductivity * pow(ratio, 2.0 + 3.0 / b);
    // Tracy Eq. I-9 (p. 326): D = k_soil d Psi / d theta (theta in g/cm3); evaluated with theta in
    // m3/m3 and Campbell's d psi / d theta = b |psi| / theta:  D = k_soil b |psi| / (rho_w theta_soil)
    soil.diffusivity_m2_s = soil.conductivity_kg_s_per_m3 * b * fabs(potential) / (1000.0 * soil.water_content);
    return soil;
}

static SoilUptake soil_water_uptake(const Parameters *pars, const ModelOptions *opts, const BodyGeometry *geometry,
                                    const Conditions *conditions, f64 time_since_contact_s,
                                    f64 water_potential_body_J_kg, f64 temperature_core_C)
{
    SoilUptake result = {};
    if (isnan(conditions->soil_water_potential_J_kg))
    {
        return result;
    }

    f64 k_soil = conditions->soil_conductivity_kg_s_per_m3;
    f64 diffusivity = conditions->soil_diffusivity_m2_s;
    if (isnan(k_soil) || isnan(diffusivity))
    {
        if (opts->soil_hydraulics == SoilHydraulics_campbell)
        {
            const SoilProperties soil = campbell_soil_hydraulics(pars, conditions);
            if (isnan(k_soil))
            {
                k_soil = soil.conductivity_kg_s_per_m3;
            }
            if (isnan(diffusivity))
            {
                diffusivity = soil.diffusivity_m2_s;
            }
        }
        else
        {
            if (isnan(k_soil))
            {
                k_soil = INFINITY;
            }
            if (isnan(diffusivity))
            {
                diffusivity = 0.0;
            }
        }
    }
    result.soil_conductivity_kg_s_per_m3 = k_soil;
    result.soil_diffusivity_m2_s = diffusivity;

    // r0, "the effective radius of the frog surface" (App. I); Eq. 2 uses r0 = (A_v / (2 pi))^(1/2);
    // disk (default, reproduces Table 6): pi r0^2 = A_v
    const f64 r0 = opts->uptake_radius == UptakeRadius_disk ? sqrt(geometry->contact_area_m2 / pi)
                                                            : sqrt(geometry->contact_area_m2 / (2.0 * pi));
    if (!(r0 > 0.0))
    {
        return result; // no contact: no uptake
    }
    const f64 k_frog = uptake_conductance(pars, temperature_core_C);
    const f64 potential_difference = conditions->soil_water_potential_J_kg - water_potential_body_J_kg;
    // skin resistance 1 / (2 pi r0^2 K_frog)
    const f64 skin_resistance = 1.0 / (2.0 * pi * r0 * r0 * k_frog);

    if (k_soil <= 0.0)
    {
        return result; // soil cannot conduct
    }
    if (isinf(k_soil))
    {
        // m_s = m_eq = 2 pi r0^2 K_frog (Psi_soil - Psi)
        result.uptake_equilibrium_kg_s = potential_difference / skin_resistance;
        result.uptake_kg_s = result.uptake_equilibrium_kg_s;
        return result;
    }
    // skin and soil in series. Tracy Eq. 2 (p. 294), as printed:
    //   m_eq = (Psi_soil - Psi_frog) {1 / (A_v K_frog) + 1 / [(2 pi A_v)^(1/2) k_soil]}
    // multiplies by the resistances (a misprint); evaluated as Eq. I-13 (p. 326):
    //   m_eq = (Psi_soil - Psi_frog) / [1 / (2 pi r0^2 K_frog) + 1 / (2 pi r0 k_soil)]
    result.uptake_equilibrium_kg_s = potential_difference / (skin_resistance + 1.0 / (2.0 * pi * r0 * k_soil));
    // transient from t = 0. Eq. I-13 prints exp(s)^2; evaluated with exp(s^2), as Eq. 2 and the
    // heat-equation solution (Carslaw and Jaeger 1959):
    //   m_s = m_eq [1 + (K_frog r0 / k_soil) exp(s^2) erfc(s)],  s = (1 + K_frog r0 / k_soil) (D T / r0^2)^(1/2)
    const f64 ratio = k_frog * r0 / k_soil;
    f64 factor = 1.0;
    if (diffusivity > 0.0 && isfinite(time_since_contact_s) && time_since_contact_s >= 0.0)
    {
        const f64 s = (1.0 + ratio) * sqrt(diffusivity * time_since_contact_s) / r0;
        factor = 1.0 + ratio * scaled_erfc(s);
    }
    result.uptake_kg_s = result.uptake_equilibrium_kg_s * factor;
    return result;
}
