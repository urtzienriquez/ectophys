#include "skin_balance.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "../core/profiler.h"
#include "../numerics/root_finding.h"
#include "constants.h"

namespace ectophys
{

SkinBalanceInputs prepare_skin_balance(const Parameters *p, const ModelOptions *o, const BodyGeometry *g,
                                       const Conditions *c, const AirState *air, double temperature_core_C,
                                       double body_water_potential_J_kg)
{
    SkinBalanceInputs in = {};
    in.radiation = absorbed_radiation(p, o, g, c, air);
    in.convection = prepare_convection(p, o, g, c, air);
    in.temperature_core_C = temperature_core_C;
    in.temperature_air_C = c->temperature_air_C;
    in.temperature_substrate_C = c->temperature_substrate_C;
    in.core_to_skin_conductance = g->core_to_skin_conductance;
    // emission factor of Eq. 6, epsilon sigma F A_s (W/K4)
    in.emission_factor = p->longwave_emissivity * stefan_boltzmann_constant * g->exposed_area * p->view_factor;
    in.exposed_area = g->exposed_area;
    in.evaporation = prepare_evaporation(p, o, g, air, temperature_core_C, body_water_potential_J_kg);
    if (!std::isnan(c->temperature_water_C))
    {
        // in water: the submerged part, A_w = f_sub (A_s + A_v), exchanges heat with the
        // water; radiation, convection and evaporation act on the part above it, so their
        // areas are multiplied by 1 - f_sub. At the surface f_sub = submerged_fraction; below
        // it (water_depth_fraction > 0) the whole body is under water, f_sub = 1.
        const double submerged =
            c->water_depth_fraction > 0.0 ? 1.0 : std::min(std::max(p->submerged_fraction, 0.0), 1.0);
        const double in_air = 1.0 - submerged;
        in.in_water = true;
        in.temperature_water_C = c->temperature_water_C;
        in.submerged_area = submerged * g->total_area;
        in.water_length = g->characteristic_length;
        in.water_speed_m_s = p->water_speed_m_s;
        in.water_properties = o->water_properties;
        AbsorbedRadiation &r = in.radiation;
        if (o->water_light == WaterLight::attenuated && submerged > 0.0)
        {
            // the sunlight on the submerged part, I(z) = I(0) exp(-K_d z) at the depth z of the
            // body (skin_balance.h): the solar terms times (1 - f_sub) + f_sub exp(-K_d z), the
            // long-wave terms times 1 - f_sub (water is opaque to them)
            const double depth = c->water_depth_fraction > 0.0 ? c->submersion_depth_m : 0.0;
            if (std::isnan(depth))
            {
                throw std::invalid_argument(
                    "water_light = attenuated needs the depth of the animal under water: the pond "
                    "depth (water_depth_cm) or the environment column submersion_depth_m");
            }
            const double under_water = submerged * std::exp(-p->water_light_attenuation_per_m * std::max(depth, 0.0));
            const double sunlit = in_air + under_water;
            const double solar = r.solar_direct + r.solar_scattered + r.solar_reflected;
            r.solar_direct *= sunlit;
            r.solar_scattered *= sunlit;
            r.solar_reflected *= sunlit;
            r.longwave_sky *= in_air;
            r.longwave_ground *= in_air;
            // the given total (radiation_absorbed_W_m2, no solar terms) as above the water
            r.total = in_air * (r.total - solar) + sunlit * solar;
            in.submerged_solar_share = sunlit > 0.0 ? under_water / sunlit : 0.0;
        }
        else
        {
            r.solar_direct *= in_air;
            r.solar_scattered *= in_air;
            r.solar_reflected *= in_air;
            r.longwave_sky *= in_air;
            r.longwave_ground *= in_air;
            r.total *= in_air;
        }
        in.emission_factor *= in_air;
        in.exposed_area *= in_air;
        in.evaporation.wet_area *= in_air;
        in.evaporation.eyes_area *= in_air;
    }
    return in;
}

SkinBalance evaluate_skin_balance(const SkinBalanceInputs *in, double temperature_skin_C)
{
    SkinBalance s; // not = {}: this runs at every iteration of Eq. 6, and zeroing it is measurable
    s.temperature_skin_C = temperature_skin_C;
    s.radiation = in->radiation;
    // Q_abs (Eq. 5, radiation.cpp)
    s.radiation_absorbed_W = in->radiation.total;
    // conduction from the core: K_cs (T_c - T_s); with blood flow (Tracy 1982, Eq. 9, as
    // printed: q_b(1,2) = m_b c_b (t_1 - t_2)) also K_b (T_c - T_s), K_b = m_b c_b of heating
    // (the skin warmer than the core) or of cooling
    s.core_to_skin_W = in->core_to_skin_conductance * (in->temperature_core_C - temperature_skin_C);
    s.blood_to_skin_W = 0.0;
    if (in->blood_heating_W_K > 0.0 || in->blood_cooling_W_K > 0.0)
    {
        const double blood =
            temperature_skin_C > in->temperature_core_C ? in->blood_heating_W_K : in->blood_cooling_W_K;
        s.blood_to_skin_W = blood * (in->temperature_core_C - temperature_skin_C);
        s.core_to_skin_W += s.blood_to_skin_W;
    }
    // emitted: epsilon sigma F A_s T_s^4
    const double skin_kelvin = celsius_to_kelvin(temperature_skin_C);
    const double skin_kelvin_squared = skin_kelvin * skin_kelvin;
    s.longwave_emitted_W = in->emission_factor * skin_kelvin_squared * skin_kelvin_squared;
    // convection: h_c A_s (T_s - T_a), with h_c at this T_s (free convection depends on it)
    s.convection = convection_coefficients(&in->convection, temperature_skin_C);
    s.convection_W =
        s.convection.heat_transfer_coefficient * in->exposed_area * (temperature_skin_C - in->temperature_air_C);
    // evaporation (Eq. 3, evaporation.h): L h_D A_s (rho_s - rho_a), skin and eyes
    const Evaporation e = evaporation(&in->evaporation, temperature_skin_C, s.convection.mass_transfer_coefficient);
    s.humidity_skin_percent = e.humidity_skin_percent;
    s.eyes_kg_s = e.eyes_kg_s;
    s.evaporation_kg_s = e.evaporation_kg_s;
    s.evaporation_W = e.evaporation_W;
    // in water: h_w A_w (T_w - T_s), h_w from free and forced convection in water (convection.h)
    s.water_to_skin_W =
        in->in_water ? water_heat_transfer_coefficient(in->water_properties, in->water_length, temperature_skin_C,
                                                       in->temperature_water_C, in->water_speed_m_s) *
                           in->submerged_area * (in->temperature_water_C - temperature_skin_C)
                     : 0.0;
    return s;
}

SkinBalance solve_skin_balance(const SkinBalanceInputs *in, const SkinGuess *guess)
{
    TimeBlock("skin balance");
    const SkinGuess no_guess{}; // not given: from the inner node
    if (!guess)
        guess = &no_guess;
    // the last three evaluations: the root is one of them, so the balance at the root does not
    // have to be evaluated again
    // (not = {}: only the temperature of an entry not yet evaluated is read, and zeroing all
    // three at every solve is measurable)
    SkinBalance recent[3];
    for (SkinBalance &r : recent)
        r.temperature_skin_C = std::numeric_limits<double>::quiet_NaN();
    int next = 0;
    // Eq. 6 as a residual, zero at the skin temperature:
    //   Q_abs + K_cs (T_c - T_s) + h_w A_w (T_w - T_s)
    //     - epsilon sigma F A_s T_s^4 - h_c A_s (T_s - T_a) - L h_D A_s (rho_s - rho_a)
    auto residual = [&](double temperature_skin)
    {
        SkinBalance &s = recent[next];
        next = (next + 1) % 3;
        s = evaluate_skin_balance(in, temperature_skin);
        return s.radiation_absorbed_W + s.core_to_skin_W + s.water_to_skin_W - s.longwave_emitted_W - s.convection_W -
               s.evaporation_W;
    };
    // T_s lies within 30 C of the core, air and substrate temperatures (the bracket is
    // widened if not)
    const double water = in->in_water ? in->temperature_water_C : in->temperature_core_C;
    const double lower =
        std::min({in->temperature_core_C, in->temperature_air_C, in->temperature_substrate_C, water}) - 30.0;
    const double upper =
        std::max({in->temperature_core_C, in->temperature_air_C, in->temperature_substrate_C, water}) + 30.0;
    // from the guess, with a Newton step on the slope of the residual of the last solve (the
    // residual is nearly linear in T_s, so the step lands close to the root even when T_s has
    // moved by degrees), then secant steps; without a guess, from the temperature of the inner
    // node (the core, or the shell), which the skin is near, with a first step of 1 C
    const bool guessed = guess->temperature_C > lower && guess->temperature_C < upper; // false for NaN
    double slope = std::numeric_limits<double>::quiet_NaN();
    const double root =
        guessed ? find_root_secant(residual, guess->temperature_C, guess->slope_W_K, 0.1, lower, upper, 1.0e-9, &slope)
                : find_root_secant(residual, in->temperature_core_C, slope, 1.0, lower, upper, 1.0e-9, &slope);
    SkinBalance result; // set below, from recent or by an evaluation (not = {}: measurable)
    bool found = false;
    for (const SkinBalance &r : recent)
    {
        if (r.temperature_skin_C == root)
        {
            result = r;
            found = true;
        }
    }
    if (!found)
        result = evaluate_skin_balance(in, root);
    result.residual_slope_W_K = slope;
    return result;
}

} // namespace ectophys
