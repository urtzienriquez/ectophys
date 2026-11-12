#include "skin_balance.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <math.h>

#include "../base/profiler.h"
#include "../numerics/root_finding.h"
#include "../physics/constants.h"

static SkinBalanceInputs prepare_skin_balance(const Parameters *pars, const ModelOptions *opts,
                                              const BodyGeometry *geometry, const Conditions *conditions,
                                              const AirState *air, f64 temperature_core_C,
                                              f64 water_potential_body_J_kg)
{
    SkinBalanceInputs in = {};
    in.radiation = absorbed_radiation(pars, opts, geometry, conditions, air);
    in.convection = prepare_convection(pars, opts, geometry, conditions, air);
    in.temperature_core_C = temperature_core_C;
    in.temperature_air_C = conditions->temperature_air_C;
    in.temperature_substrate_C = conditions->temperature_substrate_C;
    in.core_to_skin_conductance = geometry->core_to_skin_conductance_W_K;
    // epsilon sigma F A_s (W/K4)
    in.emission_factor =
        pars->longwave_emissivity * stefan_boltzmann_constant * geometry->exposed_area_m2 * pars->view_factor;
    in.exposed_area = geometry->exposed_area_m2;
    in.evaporation = prepare_evaporation(pars, opts, geometry, air, temperature_core_C, water_potential_body_J_kg);
    if (!isnan(conditions->temperature_water_C))
    {
        // in water: A_w = f_sub (A_s + A_v); radiation, convection and evaporation act on 1 - f_sub.
        // f_sub = submerged_fraction at the surface, 1 below it (water_depth_fraction > 0).
        const f64 submerged =
            conditions->water_depth_fraction > 0.0 ? 1.0 : minimum(maximum(pars->submerged_fraction, 0.0), 1.0);
        const f64 in_air = 1.0 - submerged;
        in.in_water = true;
        in.temperature_water_C = conditions->temperature_water_C;
        in.submerged_area = submerged * geometry->total_area_m2;
        in.water_length = geometry->characteristic_length_m;
        in.water_speed_m_s = pars->water_speed_m_s;
        in.water_properties = opts->water_properties;
        AbsorbedRadiation *r = &in.radiation;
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
            const f64 solar = r->solar_direct_W + r->solar_scattered_W + r->solar_reflected_W;
            r->solar_direct_W *= sunlit;
            r->solar_scattered_W *= sunlit;
            r->solar_reflected_W *= sunlit;
            r->longwave_sky_W *= in_air;
            r->longwave_ground_W *= in_air;
            // the given total as above the water
            r->total_W = in_air * (r->total_W - solar) + sunlit * solar;
            in.submerged_solar_share = sunlit > 0.0 ? under_water / sunlit : 0.0;
        }
        else
        {
            r->solar_direct_W *= in_air;
            r->solar_scattered_W *= in_air;
            r->solar_reflected_W *= in_air;
            r->longwave_sky_W *= in_air;
            r->longwave_ground_W *= in_air;
            r->total_W *= in_air;
        }
        in.emission_factor *= in_air;
        in.exposed_area *= in_air;
        in.evaporation.wet_area_m2 *= in_air;
        in.evaporation.eyes_area_m2 *= in_air;
    }
    return in;
}

// Forced inline: the compiler's choice varies with the size of the program.
__attribute__((always_inline)) inline SkinBalance evaluate_skin_balance(const SkinBalanceInputs *in,
                                                                        f64 temperature_skin_C)
{
    SkinBalance s; // not = {}: runs at every iteration
    s.temperature_skin_C = temperature_skin_C;
    s.residual_slope_W_K = NAN; // set by solve_skin_balance
    s.radiation = in->radiation;
    // Q_abs (Eq. 5)
    s.radiation_absorbed_W = in->radiation.total_W;
    // K_cs (T_c - T_s); blood flow (Tracy 1982, Eq. 9: q_b = m_b c_b (t_1 - t_2)) adds K_b (T_c - T_s),
    // K_b of heating or cooling
    s.core_to_skin_W = in->core_to_skin_conductance * (in->temperature_core_C - temperature_skin_C);
    s.blood_to_skin_W = 0.0;
    if (in->blood_heating_W_K > 0.0 || in->blood_cooling_W_K > 0.0)
    {
        const f64 blood = temperature_skin_C > in->temperature_core_C ? in->blood_heating_W_K : in->blood_cooling_W_K;
        s.blood_to_skin_W = blood * (in->temperature_core_C - temperature_skin_C);
        s.core_to_skin_W += s.blood_to_skin_W;
    }
    // epsilon sigma F A_s T_s^4
    const f64 skin_kelvin = celsius_to_kelvin(temperature_skin_C);
    const f64 skin_kelvin_squared = skin_kelvin * skin_kelvin;
    s.longwave_emitted_W = in->emission_factor * skin_kelvin_squared * skin_kelvin_squared;
    // h_c A_s (T_s - T_a), h_c at this T_s (free convection)
    s.convection = convection_coefficients(&in->convection, temperature_skin_C);
    s.convection_W =
        s.convection.heat_transfer_coefficient * in->exposed_area * (temperature_skin_C - in->temperature_air_C);
    // L h_D A_s (rho_s - rho_a), skin and eyes (Eq. 3)
    const Evaporation e = evaporation(&in->evaporation, temperature_skin_C, s.convection.mass_transfer_coefficient);
    s.humidity_skin_percent = e.humidity_skin_percent;
    s.eyes_kg_s = e.eyes_kg_s;
    s.evaporation_kg_s = e.evaporation_kg_s;
    s.evaporation_W = e.evaporation_W;
    // h_w A_w (T_w - T_s)
    s.water_to_skin_W =
        in->in_water ? water_heat_transfer_coefficient(in->water_properties, in->water_length, temperature_skin_C,
                                                       in->temperature_water_C, in->water_speed_m_s) *
                           in->submerged_area * (in->temperature_water_C - temperature_skin_C)
                     : 0.0;
    return s;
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
static f64 skin_residual(void *data, f64 temperature_skin)
{
    SkinResidual *r = (SkinResidual *)data;
    SkinBalance *s = &r->recent[r->next];
    r->next = (r->next + 1) % 3;
    *s = evaluate_skin_balance(r->in, temperature_skin);
    return s->radiation_absorbed_W + s->core_to_skin_W + s->water_to_skin_W - s->longwave_emitted_W - s->convection_W -
           s->evaporation_W;
}

static SkinBalance solve_skin_balance(const SkinBalanceInputs *in, const SkinGuess *guess)
{
    TimeBlock("skin balance");
    const SkinGuess no_guess = no_skin_guess;
    if (!guess)
        guess = &no_guess;
    // not = {}: only unevaluated entries' temperatures are read
    SkinBalance recent[3];
    for (u64 r_index = 0; r_index < array_count(recent); ++r_index)
    {
        SkinBalance *r = &recent[r_index];
        r->temperature_skin_C = NAN;
    }
    SkinResidual residual = {in, recent, 0};
    // T_s within 30 C of the core, air and substrate temperatures (widened if not)
    const f64 water = in->in_water ? in->temperature_water_C : in->temperature_core_C;
    const f64 lower =
        minimum(minimum(minimum(in->temperature_core_C, in->temperature_air_C), in->temperature_substrate_C), water) -
        30.0;
    const f64 upper =
        maximum(maximum(maximum(in->temperature_core_C, in->temperature_air_C), in->temperature_substrate_C), water) +
        30.0;
    // from the guess, a Newton step on the last slope (the residual is nearly linear in T_s), then
    // secant steps; without a guess, from the inner node with a first step of 1 C
    const bool guessed = guess->temperature_C > lower && guess->temperature_C < upper; // false for NaN
    f64 slope = NAN;
    const f64 root = guessed ? find_root_secant(skin_residual, &residual, guess->temperature_C, guess->slope_W_K, 0.1,
                                                lower, upper, 1.0e-9, &slope)
                             : find_root_secant(skin_residual, &residual, in->temperature_core_C, slope, 1.0, lower,
                                                upper, 1.0e-9, &slope);
    SkinBalance result; // not = {}: set below
    bool found = false;
    for (u64 r_index = 0; r_index < array_count(recent); ++r_index)
    {
        const SkinBalance *r = &recent[r_index];
        if (r->temperature_skin_C == root)
        {
            result = *r;
            found = true;
        }
    }
    if (!found)
        result = evaluate_skin_balance(in, root);
    result.residual_slope_W_K = slope;
    return result;
}
