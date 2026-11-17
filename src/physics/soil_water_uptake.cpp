#include "soil_water_uptake.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <math.h>

#include "constants.h"

// Skin hydraulic conductance K_frog (kg / (m2 s (J/kg))): Tracy's 1.3e-5 g/(cm2 min mb) at
// 12-28 C and 4e-6 at 6 C, linear in between (Fig. 13), constant outside.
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

// exp(x^2) erfc(x), stable for large x.
static f64 scaled_erfc(f64 x)
{
    // directly while exp(x^2) is finite and erfc(x) a normal number (to x = 26); beyond, the series,
    // whose first term left out is then below 1e-24 of the sum
    if (x < 25.0)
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
static SoilProperties campbell_soil_hydraulics(const Parameters *pars, const Conditions *conditions,
                                               f64 soil_water_potential_J_kg)
{
    SoilProperties soil = {};
    const f64 bulk_density = row_or_default(conditions->soil_bulk_density_Mg_m3, pars->soil_bulk_density_Mg_m3);
    const f64 mineral_density =
        row_or_default(conditions->soil_mineral_density_Mg_m3, pars->soil_mineral_density_Mg_m3);
    const f64 saturated_conductivity = row_or_default(conditions->soil_saturated_conductivity_kg_s_per_m3,
                                                      pars->soil_saturated_conductivity_kg_s_per_m3);
    // theta_sat = 1 - rho_bulk / rho_mineral
    const f64 saturated_water_content = 1.0 - bulk_density / mineral_density;
    const f64 air_entry_given = row_or_default(conditions->soil_air_entry_J_kg, pars->soil_air_entry_J_kg);
    const f64 air_entry = -fabs(air_entry_given); // psi_e
    const f64 b = row_or_default(conditions->soil_campbell_b, pars->soil_campbell_b);
    // the soil of the place, else the parameters, as Campbell's relations need it (they divide by b,
    // by psi_e and by the pores): checked here, where every route's values meet
    if (!(b > 0.0 && air_entry != 0.0 && saturated_conductivity >= 0.0 && bulk_density >= 0.0 &&
          mineral_density > bulk_density))
    {
        fail("soil_hydraulics = campbell needs soil_campbell_b > 0, soil_air_entry_J_kg not 0, "
             "soil_saturated_conductivity_kg_s_per_m3 >= 0 and soil_mineral_density_Mg_m3 > "
             "soil_bulk_density_Mg_m3 >= 0 (the soil of the environment, else the parameters): %g, %g, %g, %g, %g",
             b, air_entry_given, saturated_conductivity, mineral_density, bulk_density);
        return {};
    }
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
    // free water: in water (its temperature given; a table may interpolate the soil's potential into
    // the hour it reaches the water), and on wet ground (wet_ground = water_available) where water is
    // available to drink
    const bool free_water = !isnan(conditions->temperature_water_C) || (opts->wet_ground == WetGround_water_available &&
                                                                        conditions->drinking_water_available > 0.0);
    const f64 soil_water_potential_J_kg = free_water ? 0.0 : conditions->soil_water_potential_J_kg;
    if (isnan(soil_water_potential_J_kg))
    {
        return result;
    }

    f64 k_soil = conditions->soil_conductivity_kg_s_per_m3;
    f64 diffusivity = conditions->soil_diffusivity_m2_s;
    if (isnan(k_soil) || isnan(diffusivity))
    {
        if (opts->soil_hydraulics == SoilHydraulics_campbell)
        {
            const SoilProperties soil = campbell_soil_hydraulics(pars, conditions, soil_water_potential_J_kg);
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
    const f64 potential_difference = soil_water_potential_J_kg - water_potential_body_J_kg;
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
    //   m_s = m_eq [1 + (K_frog r0 / k_soil) exp(s^2) erfc(s)],  s = (1 + K_frog r0 / k_soil) (D t / r0^2)^(1/2)
    // The factor starts at 1 + K_frog r0 / k_soil (the skin alone) and falls, within about 1 / a^2
    // (a = s / t^(1/2); 3e-11 s in dry soil), to a tail in 1 / sqrt(t). A solver's stage at t = 0
    // would hold that start over a whole step, so over the first contact_head_s the factor is the
    // line that takes in exactly its water, int_0^tau exp(a^2 t) erfc(a t^(1/2)) dt
    // = (exp(x^2) erfc(x) - 1 + 2 x / sqrt(pi)) / a^2 (x = a tau^(1/2)), and meets it at tau.
    const f64 ratio = k_frog * r0 / k_soil;
    f64 factor = 1.0;
    if (diffusivity > 0.0 && isfinite(time_since_contact_s) && time_since_contact_s >= 0.0)
    {
        const f64 a = (1.0 + ratio) * sqrt(diffusivity) / r0;
        const f64 contact_head_s = 1.0; // the first step of the solver after a new contact
        if (time_since_contact_s >= contact_head_s)
        {
            factor = 1.0 + ratio * scaled_erfc(a * sqrt(time_since_contact_s));
        }
        else
        {
            const f64 x = a * sqrt(contact_head_s);
            const f64 at_end = scaled_erfc(x);
            // the mean over the head (its series below x = 1e-3, where the difference cancels):
            // 1 - x / Gamma(5/2) + x^2 / 2
            const f64 mean =
                x < 1.0e-3 ? 1.0 - x / (0.75 * sqrt(pi)) + 0.5 * x * x : (at_end - 1.0 + 2.0 * x / sqrt(pi)) / (x * x);
            factor = 1.0 + ratio * (at_end + 2.0 * (mean - at_end) * (1.0 - time_since_contact_s / contact_head_s));
        }
    }
    result.uptake_kg_s = result.uptake_equilibrium_kg_s * factor;
    return result;
}
