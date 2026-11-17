#include "skin_balance.h"
#include "../base/types.h"
#include "../base/errors.h"

#include "../base/profiler.h"
#include "../numerics/root_finding.h"
#include "../physics/constants.h"

static f64 submerged_share(const Parameters *pars, const Conditions *conditions)
{
    if (isnan(conditions->temperature_water_C))
    {
        return 0.0;
    }
    return conditions->water_depth_fraction > 0.0 ? 1.0 : minimum(maximum(pars->submerged_fraction, 0.0), 1.0);
}

static void scale_air_side(SkinBalanceInputs *in, f64 share)
{
    AbsorbedRadiation *radiation = &in->radiation;
    radiation->solar_direct_W *= share;
    radiation->solar_scattered_W *= share;
    radiation->solar_reflected_W *= share;
    radiation->longwave_sky_W *= share;
    radiation->longwave_ground_W *= share;
    radiation->total_W *= share;
    in->emission_factor_W_K4 *= share;
    in->exposed_area_m2 *= share;
    in->evaporation.wet_area_m2 *= share;
}

static SkinBalanceInputs prepare_skin_balance(const Parameters *pars, const ModelOptions *opts,
                                              const BodyGeometry *geometry, const Conditions *conditions,
                                              const ConditionsTerms *terms, f64 temperature_core_C,
                                              f64 water_potential_body_J_kg)
{
    SkinBalanceInputs in = {};
    in.radiation = terms->radiation;
    in.convection = terms->convection;
    in.temperature_core_C = temperature_core_C;
    in.temperature_air_C = conditions->temperature_air_C;
    in.temperature_substrate_C = conditions->temperature_substrate_C;
    in.core_to_skin_conductance_W_K = geometry->core_to_skin_conductance_W_K;
    // epsilon sigma F A_s (W/K4)
    in.emission_factor_W_K4 =
        pars->longwave_emissivity * stefan_boltzmann_constant * geometry->exposed_area_m2 * pars->view_factor;
    in.exposed_area_m2 = geometry->exposed_area_m2;
    in.evaporation =
        prepare_evaporation(pars, opts, geometry, &terms->air, temperature_core_C, water_potential_body_J_kg);
    if (!isnan(conditions->temperature_water_C))
    {
        // in water: A_w = f_sub (A_s + A_v); radiation, convection and evaporation act on 1 - f_sub.
        const f64 submerged = submerged_share(pars, conditions);
        const f64 in_air = 1.0 - submerged;
        in.in_water = true;
        in.temperature_water_C = conditions->temperature_water_C;
        in.submerged_area_m2 = submerged * geometry->total_area_m2;
        in.water_length_m = geometry->characteristic_length_m;
        in.water_speed_m_s = pars->water_speed_m_s;
        in.water_properties = opts->water_properties;
        const AbsorbedRadiation above = in.radiation; // as above the water
        scale_air_side(&in, in_air);
        in.evaporation.eyes_area_m2 *= in_air;
        if (opts->water_light == WaterLight_attenuated && submerged > 0.0)
        {
            // solar terms times (1 - f_sub) + f_sub exp(-K_d z); long-wave times 1 - f_sub (water is opaque)
            const f64 depth = conditions->water_depth_fraction > 0.0 ? conditions->submersion_depth_m : 0.0;
            if (isnan(depth))
            {
                fail("water_light = attenuated needs the depth of the animal under water: the pond "
                     "depth (water_depth_cm) or the environment column submersion_depth_m");
                return in; // the same object as the other return: built in place
            }
            const f64 under_water = submerged * exp(-pars->water_light_attenuation_per_m * maximum(depth, 0.0));
            const f64 sunlit = in_air + under_water;
            const f64 solar = above.solar_direct_W + above.solar_scattered_W + above.solar_reflected_W;
            in.radiation.solar_direct_W = above.solar_direct_W * sunlit;
            in.radiation.solar_scattered_W = above.solar_scattered_W * sunlit;
            in.radiation.solar_reflected_W = above.solar_reflected_W * sunlit;
            in.radiation.total_W = in_air * (above.total_W - solar) + sunlit * solar;
            in.submerged_solar_share = sunlit > 0.0 ? under_water / sunlit : 0.0;
        }
    }
    return in;
}

static f64 water_conductance_W_K(const SkinBalanceInputs *inputs, f64 temperature_skin_C)
{
    return water_heat_transfer_coefficient(inputs->water_properties, inputs->water_length_m, temperature_skin_C,
                                           inputs->temperature_water_C, inputs->water_speed_m_s) *
           inputs->submerged_area_m2;
}

// Forced inline: the compiler's choice varies with the size of the program.
__attribute__((always_inline)) inline SkinBalance evaluate_skin_balance(const SkinBalanceInputs *inputs,
                                                                        f64 temperature_skin_C)
{
    SkinBalance balance; // not = {}: runs at every iteration
    balance.temperature_skin_C = temperature_skin_C;
    balance.residual_slope_W_K = NAN; // set by solve_skin_balance
    balance.radiation = inputs->radiation;
    // Q_abs (Eq. 5)
    balance.radiation_absorbed_W = inputs->radiation.total_W;
    // K_cs (T_c - T_s); blood flow (Tracy 1982, Eq. 9: q_b = m_b c_b (t_1 - t_2)) adds K_b (T_c - T_s),
    // K_b of heating or cooling
    balance.core_to_skin_W = inputs->core_to_skin_conductance_W_K * (inputs->temperature_core_C - temperature_skin_C);
    balance.blood_to_skin_W = 0.0;
    if (inputs->blood_heating_W_K > 0.0 || inputs->blood_cooling_W_K > 0.0)
    {
        const f64 blood =
            temperature_skin_C > inputs->temperature_core_C ? inputs->blood_heating_W_K : inputs->blood_cooling_W_K;
        balance.blood_to_skin_W = blood * (inputs->temperature_core_C - temperature_skin_C);
        balance.core_to_skin_W += balance.blood_to_skin_W;
    }
    // epsilon sigma F A_s T_s^4
    const f64 skin_kelvin = celsius_to_kelvin(temperature_skin_C);
    const f64 skin_kelvin_squared = skin_kelvin * skin_kelvin;
    balance.longwave_emitted_W = inputs->emission_factor_W_K4 * skin_kelvin_squared * skin_kelvin_squared;
    // h_c A_s (T_s - T_a), h_c at this T_s (free convection)
    balance.convection = convection_coefficients(&inputs->convection, temperature_skin_C);
    balance.convection_W = balance.convection.heat_transfer_coefficient_W_m2_K * inputs->exposed_area_m2 *
                           (temperature_skin_C - inputs->temperature_air_C);
    // L h_D A_s (rho_s - rho_a), skin and eyes (Eq. 3)
    const Evaporation skin_evaporation =
        evaporation(&inputs->evaporation, temperature_skin_C, balance.convection.mass_transfer_coefficient_m_s);
    balance.humidity_skin_percent = skin_evaporation.humidity_skin_percent;
    balance.eyes_kg_s = skin_evaporation.eyes_kg_s;
    balance.evaporation_kg_s = skin_evaporation.skin_kg_s;
    balance.evaporation_W = skin_evaporation.latent_heat_W;
    // h_w A_w (T_w - T_s)
    balance.water_to_skin_W = inputs->in_water ? water_conductance_W_K(inputs, temperature_skin_C) *
                                                     (inputs->temperature_water_C - temperature_skin_C)
                                               : 0.0;
    return balance;
}

// the residual's data: inputs and the last three evaluations (the root is one of them)
struct SkinResidual
{
    const SkinBalanceInputs *in;
    SkinBalance *recent; // [3]
    s32 next;
};

// Eq. 6 as a residual, zero at T_s:
//   Q_abs + K_cs (T_c - T_s) + h_w A_w (T_w - T_s)
//     - epsilon sigma F A_s T_s^4 - h_c A_s (T_s - T_a) - L h_D A_s (rho_s - rho_a)
static f64 surface_net_W(const SkinBalance *balance, bool with_inner)
{
    return balance->radiation_absorbed_W + (with_inner ? balance->core_to_skin_W : 0.0) + balance->water_to_skin_W -
           balance->longwave_emitted_W - balance->convection_W - balance->evaporation_W;
}

static f64 skin_residual(void *data, f64 temperature_skin)
{
    SkinResidual *residual = (SkinResidual *)data;
    SkinBalance *balance = &residual->recent[residual->next];
    residual->next = (residual->next + 1) % 3;
    *balance = evaluate_skin_balance(residual->in, temperature_skin);
    return surface_net_W(balance, true);
}

static TemperatureRange temperature_range(f64 core_C, f64 air_C, f64 substrate_C, f64 water_C, f64 margin_K)
{
    return {minimum(minimum(minimum(core_C, air_C), substrate_C), water_C) - margin_K,
            maximum(maximum(maximum(core_C, air_C), substrate_C), water_C) + margin_K};
}

static SkinBalance solve_skin_balance(const SkinBalanceInputs *inputs, const SkinGuess *guess)
{
    TimeBlock("skin balance");
    // not = {}: only unevaluated entries' temperatures are read
    SkinBalance recent[3];
    for (u64 kept_index = 0; kept_index < array_count(recent); ++kept_index)
    {
        SkinBalance *kept = &recent[kept_index];
        kept->temperature_skin_C = NAN;
    }
    SkinResidual residual = {inputs, recent, 0};
    // T_s within 30 C of the core, air, substrate and (in water) water temperatures (widened if not)
    const TemperatureRange range =
        temperature_range(inputs->temperature_core_C, inputs->temperature_air_C, inputs->temperature_substrate_C,
                          inputs->in_water ? inputs->temperature_water_C : inputs->temperature_core_C, 30.0);
    const f64 lower = range.lower_C, upper = range.upper_C;
    // from the guess, a Newton step on the last slope (the residual is nearly linear in T_s), then
    // secant steps; without a guess, from the inner node with a first step of 1 C
    const bool guessed = guess->temperature_C > lower && guess->temperature_C < upper; // false for NaN
    f64 slope = NAN;
    const f64 root = guessed ? find_root_secant(skin_residual, &residual, guess->temperature_C, guess->slope_W_K, 0.1,
                                                lower, upper, 1.0e-9, &slope)
                             : find_root_secant(skin_residual, &residual, inputs->temperature_core_C, slope, 1.0, lower,
                                                upper, 1.0e-9, &slope);
    // a root where the residual rises with T_s is an unstable equilibrium (between two others: free
    // convection's cusp at T_s = T_a, in near still air): the stable one on the core's side
    f64 stable_root = root;
    // (the secant's slope, or, where it ended by bracketing, without one, the residual just above)
    if (isnan(slope) ? skin_residual(&residual, root + 1.0e-6) > 0.0 : slope > 0.0)
    {
        stable_root = inputs->temperature_core_C > root
                          ? find_root(skin_residual, &residual, root + 1.0e-6, upper, 1.0e-9)
                          : find_root(skin_residual, &residual, lower, root - 1.0e-6, 1.0e-9);
        slope = NAN; // of the unstable root: no guess for the next solution
    }
    SkinBalance result; // not = {}: set below
    bool found = false;
    for (u64 kept_index = 0; kept_index < array_count(recent); ++kept_index)
    {
        const SkinBalance *kept = &recent[kept_index];
        if (kept->temperature_skin_C == stable_root)
        {
            result = *kept;
            found = true;
        }
    }
    if (!found)
    {
        result = evaluate_skin_balance(inputs, stable_root);
    }
    result.residual_slope_W_K = slope;
    return result;
}
