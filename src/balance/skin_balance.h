// Energy balance of the exposed skin (Tracy 1976, Eq. 6), solved for T_s.

#ifndef ECTOPHYS_BALANCE_SKIN_BALANCE_H
#define ECTOPHYS_BALANCE_SKIN_BALANCE_H

#include "../base/types.h"

#include <math.h>

#include "../animal/geometry.h"
#include "../environment/conditions.h"
#include "../parameters/options.h"
#include "../parameters/parameters.h"
#include "../physics/air_properties.h"
#include "../physics/convection.h"
#include "../physics/evaporation.h"
#include "../physics/radiation.h"

// Tracy Eq. 6 (p. 297), as printed:
//   Q_abs + J [2 pi A_c A_s / (A_s - A_c)]^(1/2) k_t (T_c - T_s)
//     = epsilon sigma A_s F T_s^4 + h_c A_s (T_s - T_a) + L h_D A_s (rho_s - rho_a)
// evaluated with K_cs (conduction.h) and evaporation.h. In water the submerged part A_w adds
// h_w A_w (T_w - T_s) and the air terms apply to the rest; with water_light = attenuated it gets
// sunlight by Beer-Lambert, I(z) = I(0) exp(-K_d z), without surface reflection or refraction.
struct SkinBalance
{
    f64 temperature_skin_C;    // T_s
    f64 radiation_absorbed_W;  // Q_abs
    f64 core_to_skin_W;        // with blood flow (K_cs + K_b) (T_c - T_s)
    f64 blood_to_skin_W;       // 0 without blood flow
    f64 water_to_skin_W;       // 0 out of water
    f64 longwave_emitted_W;    // epsilon sigma F A_s T_s^4
    f64 convection_W;          // h_c A_s (T_s - T_a)
    f64 evaporation_W;         // L (m_a + eyes)
    f64 evaporation_kg_s;      // m_a, skin (Eq. 3)
    f64 eyes_kg_s;             // eyes
    f64 humidity_skin_percent; // h_s
    ConvectionCoefficients convection;
    AbsorbedRadiation radiation;
    // d(residual)/dT_s near the root, W/K (NaN if unknown), to start the next solve
    f64 residual_slope_W_K;
};

// A guess of T_s (NaN: none) and the residual's slope near it (NaN: unknown).
struct SkinGuess
{
    f64 temperature_C;
    f64 slope_W_K;
};

const SkinGuess no_skin_guess = {NAN, NAN};
static SkinGuess guess_from(const SkinBalance *solved)
{
    return {solved->temperature_skin_C, solved->residual_slope_W_K};
}

// Blood flow (Tracy 1982, Eq. 9): of heating toward a node warmer than the core, else of cooling;
// the flows, conductances (W/K) or rates, as given.
static f64 blood_of_direction(f64 node_C, f64 core_C, f64 heating, f64 cooling)
{
    return node_C > core_C ? heating : cooling;
}

// The parts of Eq. 6 independent of T_s.
struct SkinBalanceInputs
{
    AbsorbedRadiation radiation;
    ConvectionInputs convection;
    f64 temperature_core_C;
    f64 temperature_air_C;
    f64 temperature_substrate_C;
    f64 core_to_skin_conductance_W_K; // K_cs, W / K
    // blood flow, m_b c_b (W/K), while the skin is warmer than the inner node (heating) or cooler
    f64 blood_heating_W_K;
    f64 blood_cooling_W_K;
    f64 emission_factor_W_K4; // epsilon sigma F A_s, W / K4
    f64 exposed_area_m2;      // A_s, m2 (in air)
    EvaporationInputs evaporation;
    bool in_water;
    f64 temperature_water_C;
    f64 submerged_area_m2; // A_w, m2
    f64 water_length_m;    // convection length for h_w, m
    f64 water_speed_m_s;
    WaterProperties water_properties; // for h_w
    // share of the absorbed sunlight on the submerged part (0 unless water_light = attenuated)
    f64 submerged_solar_share;
};
// The share of the body in water, f_sub: submerged_fraction at the surface, 1 below it
// (water_depth_fraction > 0), 0 out of water (temperature_water_C NaN).
static f64 submerged_share(const Parameters *pars, const Conditions *conditions);
// The radiation absorbed, the emission and the areas of the skin in air times a share (the rest
// of the skin is in water, or a limb).
static void scale_air_side(SkinBalanceInputs *in, f64 share);
// The terms set by the conditions and the posture alone, not by the body's temperatures: the
// air, the radiation absorbed and the convection inputs of the skin and of the limbs (with limbs).
// Built once for conditions that come back (heat_water_balance.h conditions_terms).
struct ConditionsTerms
{
    AirState air;
    AbsorbedRadiation radiation;
    ConvectionInputs convection, limb_convection;
};
static SkinBalanceInputs skin_balance_terms(const Parameters *pars, const ModelOptions *opts,
                                            const BodyGeometry *geometry, const Conditions *conditions,
                                            const ConditionsTerms *terms, f64 temperature_core_C,
                                            f64 water_potential_body_J_kg);
// h_w A_w, the conductance between the submerged skin at T_s and the water (W/K; in water).
static f64 water_conductance_W_K(const SkinBalanceInputs *inputs, f64 temperature_skin_C);
static SkinBalance evaluate_skin_balance(const SkinBalanceInputs *inputs, f64 temperature_skin_C);
// The net heat into the surface (W): absorbed, from the inner node (with_inner) and from the
// water, less emitted, convected and evaporated (zero at the surface's temperature).
static f64 surface_net_W(const SkinBalance *balance, bool with_inner);
// The temperatures a body temperature is searched in: within margin_K of the core, air,
// substrate and water temperatures.
struct TemperatureRange
{
    f64 lower_C, upper_C;
};
static TemperatureRange temperature_range(f64 core_C, f64 air_C, f64 substrate_C, f64 water_C, f64 margin_K);
// Solves Eq. 6 for T_s from a guess or, without one, from the inner node's temperature.
static SkinBalance solve_skin_balance(const SkinBalanceInputs *inputs, const SkinGuess *guess);

#endif
