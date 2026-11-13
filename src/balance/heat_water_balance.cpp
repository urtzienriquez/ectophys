#include "heat_water_balance.h"
#include "../base/types.h"

#include <assert.h>
#include <math.h>

#include "../deb/mass_balance.h"
#include "../numerics/root_finding.h"
#include "../parameters/options.h"
#include "../physics/air_properties.h"
#include "../physics/conduction.h"
#include "../physics/constants.h"
#include "../physics/convection.h"
#include "../physics/powers.h"
#include "../physics/radiation.h"
#include "../physics/soil_water_uptake.h"
#include "../physiology/drinking.h"
#include "../physiology/metabolism_respiration.h"
#include "../physiology/water_potential.h"

// the substrate conductivity of the environment, else the parameter
static f64 substrate_conductance_at(const Animal *animal, const Conditions *conditions, const BodyGeometry *geometry)
{
    const f64 conductivity = isnan(conditions->substrate_conductivity_W_m_K)
                                 ? animal->parameters.substrate_conductivity_W_m_K
                                 : conditions->substrate_conductivity_W_m_K;
    return substrate_to_core_conductance(&animal->parameters, &animal->options, geometry, conductivity);
}

static void set_body_inputs_from_budget(const Parameters *pars, const EnergyBudget *budget, const DebFlows *rates,
                                        BodyInputs *inputs)
{
    const MassBalance *balance = &budget->mass_balance;
    const f64 oxygen_W = -rates->mass.oxygen_mol * millilitres_per_mol_gas * 20.1;
    const f64 food_dry_g = -rates->mass.food_mol * balance->molar_mass_food;
    const f64 faeces_dry_g = rates->mass.faeces_mol * balance->molar_mass_faeces;
    const f64 urine_dry_g = rates->mass.nitrogen_waste_mol * balance->molar_mass_nitrogen_waste;
    const f64 water_g = food_dry_g * (1.0 / pars->deb_d_X - 1.0) + rates->mass.water_mol * grams_per_mol_water -
                        faeces_dry_g * pars->deb_faeces_water / (1.0 - pars->deb_faeces_water) -
                        urine_dry_g * pars->deb_urine_water / (1.0 - pars->deb_urine_water);
    // CO2 produced / O2 consumed (the parameter when no oxygen is consumed)
    const f64 quotient = rates->mass.oxygen_mol < 0.0 ? rates->mass.carbon_dioxide_mol / -rates->mass.oxygen_mol
                                                      : pars->respiratory_quotient;
    inputs->heat_reference_W = rates->mass.heat_J / seconds_per_day;
    inputs->oxygen_reference_W = oxygen_W / seconds_per_day;
    inputs->water_reference_kg_s = water_g * kilograms_per_gram / seconds_per_day;
    inputs->respiratory_quotient = quotient;
}

static StateLayout state_layout(bool energy_budget, bool drinking_at_rate, bool shell, bool limbs)
{
    StateLayout layout = {};
    layout.body_mass = 1;
    layout.evaporation = 2;
    layout.eyes = 3;
    layout.respiration = 4;
    layout.uptake = 5;
    layout.urination = 6;
    layout.deb_time = -1;
    layout.drinking = -1;
    layout.shell = -1;
    layout.limbs = -1;
    layout.size = 7;
    if (energy_budget)
        layout.deb_time = (s64)(layout.size++);
    if (drinking_at_rate)
        layout.drinking = (s64)(layout.size++);
    if (shell)
        layout.shell = (s64)(layout.size++);
    if (limbs)
        layout.limbs = (s64)(layout.size++);
    return layout;
}

static NodeTemperatures node_temperatures_in_state(const Animal *animal, const StateLayout *layout, const f64 *state)
{
    NodeTemperatures nodes = no_node_temperatures;
    if (animal->has_shell && layout->shell >= 0)
        nodes.shell_C = state[layout->shell];
    if (animal->has_limbs && layout->limbs >= 0)
        nodes.limbs_C = state[layout->limbs];
    return nodes;
}

// m_b c_b (W/K), flow in g/(kg s) of standard mass (Tracy 1982 Eq. 9)
static f64 blood_conductance(const Animal *animal, const Parameters *pars, f64 flow_g_kg_s)
{
    return flow_g_kg_s / 1000.0 * animal->standard_mass_kg * pars->blood_specific_heat_J_kg_K;
}

static void scale_skin(SkinBalanceInputs *in, f64 share, bool eyes)
{
    AbsorbedRadiation *radiation = &in->radiation;
    radiation->solar_direct_W *= share;
    radiation->solar_scattered_W *= share;
    radiation->solar_reflected_W *= share;
    radiation->longwave_sky_W *= share;
    radiation->longwave_ground_W *= share;
    radiation->total_W *= share;
    in->emission_factor *= share;
    in->exposed_area *= share;
    in->evaporation.wet_area_m2 *= share;
    if (!eyes)
        in->evaporation.eyes_area_m2 = 0.0;
    in->core_to_skin_conductance *= share;
}

// the submerged skin's path: w K_inner and h_w A_w in series
static f64 water_path(const SkinBalanceInputs *water_inputs, f64 temperature_skin_water_C, f64 water_share,
                      f64 inner_W_K)
{
    const f64 to_water_skin = water_heat_transfer_coefficient(
                                  water_inputs->water_properties, water_inputs->water_length, temperature_skin_water_C,
                                  water_inputs->temperature_water_C, water_inputs->water_speed_m_s) *
                              water_inputs->submerged_area;
    return 1.0 / (1.0 / (water_share * inner_W_K) + 1.0 / to_water_skin);
}

static Fluxes fluxes(const Animal *animal, const BodyInputs *inputs, const Conditions *conditions,
                     f64 time_since_contact_s, f64 temperature_core_C, f64 body_mass_kg, const Posture *posture,
                     bool with_time_constant, const SkinGuess *skin_guess, const NodeTemperatures *node_temperatures)
{
    const SkinGuess no_guess = no_skin_guess;
    const NodeTemperatures no_nodes = no_node_temperatures;
    if (!skin_guess)
        skin_guess = &no_guess;
    if (!node_temperatures)
        node_temperatures = &no_nodes;
    const Parameters *pars = parameters_in(animal, posture);
    const BodyGeometry *body_geometry = geometry(animal, posture);
    Fluxes result; // not = {}: zeroing it at every evaluation is measurable
    result.temperature_core_C = temperature_core_C;
    result.body_mass_g = body_mass_kg / kilograms_per_gram;
    result.hydration = body_mass_kg / animal->standard_mass_kg;
    // Psi(theta): Eq. 19 or the specific hydration
    result.water_potential_J_kg = water_potential(pars, &animal->options, result.hydration);

    const AirState air =
        air_state(conditions->temperature_air_C, conditions->humidity_air_percent, conditions->pressure_Pa);

    result.temperature_shell_C = NAN;
    result.temperature_limbs_C = NAN;
    result.temperature_shell_rate_K_s = 0.0;
    result.temperature_limbs_rate_K_s = 0.0;
    result.core_to_shell_W = 0.0;
    result.blood_to_shell_W = 0.0;
    result.core_to_limbs_W = 0.0;
    result.blood_to_limbs_W = 0.0;
    result.limbs_surface = {};
    const f64 shell_C = animal->has_shell
                            ? (isnan(node_temperatures->shell_C) ? temperature_core_C : node_temperatures->shell_C)
                            : temperature_core_C;
    const f64 limbs_C = animal->has_limbs
                            ? (isnan(node_temperatures->limbs_C) ? temperature_core_C : node_temperatures->limbs_C)
                            : temperature_core_C;
    if (animal->has_shell)
        result.temperature_shell_C = shell_C;
    if (animal->has_limbs)
        result.temperature_limbs_C = limbs_C;
    const bool layered = animal->has_shell || animal->has_limbs || pars->blood_flow_heating_g_kg_s > 0.0 ||
                         pars->blood_flow_cooling_g_kg_s > 0.0;

    // ---- exposed skin: Eq. 6 solved for T_s ----
    SkinBalanceInputs skin_inputs = prepare_skin_balance(pars, &animal->options, body_geometry, conditions, &air,
                                                         temperature_core_C, result.water_potential_J_kg);
    // limbs: A_l = f_l (A_s + A_v) from the exposed skin; torso keeps (A_s - A_l) / A_s of its
    // terms, limbs A_l / A_s (eyes with the torso); limbs are cylinders at T_l
    SkinBalanceInputs limb_inputs; // only with limbs (not = {}: costly per evaluation)
    if (animal->has_limbs)
    {
        const f64 limb_area = pars->appendage_area_fraction * body_geometry->total_area_m2;
        const f64 limb_share = limb_area / body_geometry->exposed_area_m2, torso_share = 1.0 - limb_share;
        limb_inputs = skin_inputs;
        scale_skin(&skin_inputs, torso_share, true);
        scale_skin(&limb_inputs, limb_share, false);
        limb_inputs.submerged_area = skin_inputs.submerged_area * limb_area / body_geometry->total_area_m2;
        skin_inputs.submerged_area -= limb_inputs.submerged_area;
        limb_inputs.water_length = pars->appendage_diameter_m;
        limb_inputs.convection =
            prepare_limb_convection(pars, &animal->options, pars->appendage_diameter_m, conditions, &air);
        // tissue K_t and blood K_bl (heating flow when T_l > T_c, else cooling)
        limb_inputs.temperature_core_C = temperature_core_C;
        limb_inputs.core_to_skin_conductance = pars->appendage_tissue_conductance_W_K;
        limb_inputs.blood_heating_W_K = blood_conductance(animal, pars, pars->blood_flow_appendage_heating_g_kg_s);
        limb_inputs.blood_cooling_W_K = blood_conductance(animal, pars, pars->blood_flow_appendage_cooling_g_kg_s);
    }
    // with a shell at x (0 core, 1 skin): K_csh = K_cs / x, K_shs = K_cs / (1 - x), in series K_cs;
    // blood flow goes to the node next to the core (shell, else skin)
    const f64 core_to_skin_conductance = skin_inputs.core_to_skin_conductance;
    if (animal->has_shell)
    {
        skin_inputs.temperature_core_C = shell_C;
        skin_inputs.core_to_skin_conductance = core_to_skin_conductance / (1.0 - pars->shell_position);
    }
    else
    {
        skin_inputs.blood_heating_W_K = blood_conductance(animal, pars, pars->blood_flow_heating_g_kg_s);
        skin_inputs.blood_cooling_W_K = blood_conductance(animal, pars, pars->blood_flow_cooling_g_kg_s);
    }
    // by_medium, w = A_w / (A_w + A_s,air): submerged skin w (K + K_b) (T_in - T_sw) + h_w A_w (T_w - T_sw) = 0,
    // air skin share 1 - w in Eq. 6; T_s = (1 - w) T_sa + w T_sw
    SkinBalanceInputs water_inputs; // only by_medium (not = {}: costly per evaluation)
    const bool by_medium = animal->options.skin_regions == SkinRegions_by_medium && skin_inputs.in_water &&
                           skin_inputs.submerged_area > 0.0 && skin_inputs.exposed_area > 0.0;
    const f64 water_share =
        by_medium ? skin_inputs.submerged_area / (skin_inputs.submerged_area + skin_inputs.exposed_area) : 0.0;
    if (by_medium)
    {
        water_inputs = skin_inputs;
        water_inputs.radiation = {};
        if (skin_inputs.submerged_solar_share > 0.0)
        {
            AbsorbedRadiation *air_side = &skin_inputs.radiation;
            AbsorbedRadiation *water_side = &water_inputs.radiation;
            const f64 share = skin_inputs.submerged_solar_share;
            water_side->solar_direct_W = share * air_side->solar_direct_W;
            water_side->solar_scattered_W = share * air_side->solar_scattered_W;
            water_side->solar_reflected_W = share * air_side->solar_reflected_W;
            water_side->total_W =
                water_side->solar_direct_W + water_side->solar_scattered_W + water_side->solar_reflected_W;
            air_side->solar_direct_W -= water_side->solar_direct_W;
            air_side->solar_scattered_W -= water_side->solar_scattered_W;
            air_side->solar_reflected_W -= water_side->solar_reflected_W;
            air_side->total_W -= water_side->total_W;
        }
        water_inputs.emission_factor = 0.0;
        water_inputs.exposed_area = 0.0;
        water_inputs.evaporation.wet_area_m2 = 0.0;
        water_inputs.evaporation.eyes_area_m2 = 0.0;
        water_inputs.core_to_skin_conductance *= water_share;
        water_inputs.blood_heating_W_K *= water_share;
        water_inputs.blood_cooling_W_K *= water_share;
        skin_inputs.submerged_area = 0.0;
        skin_inputs.core_to_skin_conductance *= 1.0 - water_share;
        skin_inputs.blood_heating_W_K *= 1.0 - water_share;
        skin_inputs.blood_cooling_W_K *= 1.0 - water_share;
    }
    result.skin = solve_skin_balance(&skin_inputs, skin_guess);
    const f64 temperature_skin_air_C = result.skin.temperature_skin_C;
    f64 temperature_skin_water_C = NAN;
    if (by_medium)
    {
        const SkinBalance water = solve_skin_balance(&water_inputs, 0);
        temperature_skin_water_C = water.temperature_skin_C;
        result.skin.temperature_skin_C =
            (1.0 - water_share) * temperature_skin_air_C + water_share * temperature_skin_water_C;
        result.skin.core_to_skin_W += water.core_to_skin_W;
        result.skin.blood_to_skin_W += water.blood_to_skin_W;
        if (skin_inputs.submerged_solar_share > 0.0)
        {
            result.skin.radiation_absorbed_W += water.radiation_absorbed_W;
            result.skin.radiation.solar_direct_W += water.radiation.solar_direct_W;
            result.skin.radiation.solar_scattered_W += water.radiation.solar_scattered_W;
            result.skin.radiation.solar_reflected_W += water.radiation.solar_reflected_W;
            result.skin.radiation.total_W += water.radiation.total_W;
        }
        result.skin.water_to_skin_W = water.water_to_skin_W;
    }
    result.temperature_skin_C = result.skin.temperature_skin_C;

    // ---- core, Eq. 7 ----
    f64 oxygen_demand_W; // as metabolic heat at 20.1 J/ml O2
    f64 respiratory_quotient = pars->respiratory_quotient;
    result.temperature_correction = NAN;
    result.food_water_kg_s = 0.0;
    if (inputs->budget && inputs->carrying_embryo)
    {
        result.temperature_correction = temperature_correction(inputs->budget, temperature_core_C);
        result.metabolism_W = animal->options.metabolism == Metabolism_none
                                  ? 0.0
                                  : metabolic_heat(pars, temperature_core_C, result.body_mass_g);
        oxygen_demand_W = result.metabolism_W;
    }
    else if (inputs->budget)
    {
        result.temperature_correction = temperature_correction(inputs->budget, temperature_core_C);
        result.food_water_kg_s = inputs->water_reference_kg_s * result.temperature_correction;
        const bool on = animal->options.metabolism == Metabolism_deb;
        result.metabolism_W = on ? inputs->heat_reference_W * result.temperature_correction : 0.0;
        oxygen_demand_W = on ? inputs->oxygen_reference_W * result.temperature_correction : 0.0;
        respiratory_quotient = inputs->respiratory_quotient;
    }
    else
    {
        result.metabolism_W = animal->options.metabolism == Metabolism_allometric
                                  ? metabolic_heat(pars, temperature_core_C, result.body_mass_g)
                                  : 0.0;
        oxygen_demand_W = result.metabolism_W;
    }
    const Respiration breathing =
        respiration(pars, oxygen_demand_W, respiratory_quotient, temperature_core_C, conditions, &air);
    result.respiration_W = breathing.heat_W;
    const f64 substrate_conductance = substrate_conductance_at(animal, conditions, body_geometry);
    result.substrate_to_core_W = substrate_conductance * (conditions->temperature_substrate_C - temperature_core_C);
    const f64 heat_capacity = body_mass_kg * pars->specific_heat_J_kg_K; // m c_p (Tracy: W c_p)
    if (!layered)
    {
        result.core_to_skin_W =
            body_geometry->core_to_skin_conductance_W_K * (temperature_core_C - result.temperature_skin_C);
        // Eq. 7 (heat_water_balance.h): m c_p dT_c/dt = K_vc (T_v - T_c) + M - K_cs (T_c - T_s) - L V (rho_l - rho_a)
        result.temperature_core_rate_K_s =
            (result.substrate_to_core_W + result.metabolism_W - result.core_to_skin_W - result.respiration_W) /
            heat_capacity;
        result.temperature_body_rate_K_s = result.temperature_core_rate_K_s;
    }
    else
    {
        // Tracy 1982 Figs. 4 and 6; Eq. 8: q_st = m_l c_l dt/dtau; Eq. 9: q_b(1,2) = m_b c_b (t_1 - t_2).
        // Masses: shell f_sh m, limbs f_l m, core the rest; all c_p.
        //   shell: f_sh m c_p dT_sh/dt = (K_csh + K_b) (T_c - T_sh) - K_shs (T_sh - T_s)
        //   limbs: f_l m c_p dT_l/dt = (K_t + K_bl) (T_c - T_l) + Q_abs,l - eps sigma F A_l T_l^4
        //            - h_c,l A_l (T_l - T_a) - L h_D,l A_l (rho_l - rho_a) (+ h_w A_w,l (T_w - T_l))
        //   core:  (1 - f_sh - f_l) m c_p dT_c/dt = K_vc (T_v - T_c) + M - (heat to the shell, or
        //            to the skin) - (K_t + K_bl) (T_c - T_l) - L V (rho_l - rho_a)
        // without a shell: (K_cs + K_b) (T_c - T_s) to the skin
        f64 core_out_W;
        result.core_to_skin_W = result.skin.core_to_skin_W; // from the inner node (core or shell)
        if (animal->has_shell)
        {
            const f64 blood_shell = blood_conductance(animal, pars,
                                                      shell_C > temperature_core_C ? pars->blood_flow_heating_g_kg_s
                                                                                   : pars->blood_flow_cooling_g_kg_s);
            result.blood_to_shell_W = blood_shell * (temperature_core_C - shell_C);
            result.core_to_shell_W = core_to_skin_conductance / pars->shell_position * (temperature_core_C - shell_C) +
                                     result.blood_to_shell_W;
            result.temperature_shell_rate_K_s =
                (result.core_to_shell_W - result.skin.core_to_skin_W) / (pars->shell_mass_fraction * heat_capacity);
            core_out_W = result.core_to_shell_W;
        }
        else
        {
            result.blood_to_shell_W = result.skin.blood_to_skin_W;
            core_out_W = result.skin.core_to_skin_W;
        }
        if (animal->has_limbs)
        {
            result.limbs_surface = evaluate_skin_balance(&limb_inputs, limbs_C);
            result.core_to_limbs_W = result.limbs_surface.core_to_skin_W;
            result.blood_to_limbs_W = result.limbs_surface.blood_to_skin_W;
            const f64 limbs_net = result.limbs_surface.radiation_absorbed_W + result.limbs_surface.core_to_skin_W +
                                  result.limbs_surface.water_to_skin_W - result.limbs_surface.longwave_emitted_W -
                                  result.limbs_surface.convection_W - result.limbs_surface.evaporation_W;
            result.temperature_limbs_rate_K_s = limbs_net / (pars->appendage_mass_fraction * heat_capacity);
        }
        const f64 core_fraction = 1.0 - (animal->has_shell ? pars->shell_mass_fraction : 0.0) -
                                  (animal->has_limbs ? pars->appendage_mass_fraction : 0.0);
        result.temperature_core_rate_K_s = (result.substrate_to_core_W + result.metabolism_W - core_out_W -
                                            result.core_to_limbs_W - result.respiration_W) /
                                           (core_fraction * heat_capacity);
        // sum_i m_i c_p dT_i/dt = m c_p dT/dt: the external flows only (internal ones cancel)
        const f64 limbs_external =
            animal->has_limbs ? result.limbs_surface.radiation_absorbed_W + result.limbs_surface.water_to_skin_W -
                                    result.limbs_surface.longwave_emitted_W - result.limbs_surface.convection_W -
                                    result.limbs_surface.evaporation_W
                              : 0.0;
        result.temperature_body_rate_K_s = (result.substrate_to_core_W + result.metabolism_W -
                                            result.skin.core_to_skin_W + limbs_external - result.respiration_W) /
                                           heat_capacity;
    }

    // ---- water, Eq. 1 ----
    result.evaporation_kg_s =
        result.skin.evaporation_kg_s + result.limbs_surface.evaporation_kg_s; // m_a, Eq. 3 (torso and limbs)
    result.eyes_kg_s = result.skin.eyes_kg_s;
    result.respiration_kg_s = breathing.water_kg_s; // m_o
    // m_s, Eq. 2 and Appendix I
    const SoilUptake soil = soil_water_uptake(pars, &animal->options, body_geometry, conditions, time_since_contact_s,
                                              result.water_potential_J_kg, temperature_core_C);
    result.uptake_kg_s = soil.uptake_kg_s;
    result.uptake_equilibrium_kg_s = soil.uptake_equilibrium_kg_s;
    result.soil_conductivity_kg_s_per_m3 = soil.soil_conductivity_kg_s_per_m3;
    result.soil_diffusivity_m2_s = soil.soil_diffusivity_m2_s;
    // m_d = a r W min(1, (1 - theta) / 0.01)
    result.drinking_kg_s = inputs->drinking ? drinking_kg_s(pars, conditions->drinking_water_available,
                                                            result.hydration, animal->standard_mass_kg)
                                            : 0.0;
    const f64 net_gain = result.uptake_kg_s + result.food_water_kg_s - result.evaporation_kg_s - result.eyes_kg_s -
                         result.respiration_kg_s + result.drinking_kg_s;
    // Tracy: m_u = max(0, m_s - m_a - m_o) when theta >= 1, else 0
    result.urination_kg_s = (pars->urination && result.hydration >= 1.0 && net_gain > 0.0) ? net_gain : 0.0;
    // Eq. 1 (heat_water_balance.h): m_st = dm/dt = m_s - m_a - m_u - m_o (+ m_d)
    result.storage_kg_s = net_gain - result.urination_kg_s;

    // ---- time constant (output only) ----
    //   tau = m c_p / [K_vc + (1/K_cs + 1/G_s)^-1]
    //   G_s = 4 epsilon sigma F A_s T_s^3 + h_c A_s + d(q_evap)/dT_s (+ h_w A_w), linearised at T_s
    result.time_constant_s = NAN;
    if (!with_time_constant)
        return result;
    const f64 ts = temperature_skin_air_C;
    const f64 radiative = 4.0 * pars->longwave_emissivity * stefan_boltzmann_constant * pars->view_factor *
                          body_geometry->exposed_area_m2 * cube(celsius_to_kelvin(ts));
    const f64 convective = result.skin.convection.heat_transfer_coefficient * body_geometry->exposed_area_m2;
    const f64 step = 0.01;
    const f64 evaporative =
        (evaluate_skin_balance(&skin_inputs, ts + step).evaporation_W - result.skin.evaporation_W) / step;
    const f64 to_water =
        skin_inputs.in_water
            ? water_heat_transfer_coefficient(skin_inputs.water_properties, skin_inputs.water_length, ts,
                                              skin_inputs.temperature_water_C, skin_inputs.water_speed_m_s) *
                  skin_inputs.submerged_area
            : 0.0;
    const f64 skin_to_air =
        (skin_inputs.in_water || animal->has_limbs ? skin_inputs.exposed_area / body_geometry->exposed_area_m2 : 1.0) *
            (radiative + convective) +
        maximum(evaporative, 0.0) + to_water;
    // by_medium: the submerged skin is a second path, in parallel with the air skin
    const f64 air_share = 1.0 - water_share;
    if (!layered)
    {
        const f64 core_to_air =
            (by_medium ? 1.0 / (1.0 / (air_share * body_geometry->core_to_skin_conductance_W_K) + 1.0 / skin_to_air) +
                             water_path(&water_inputs, temperature_skin_water_C, water_share,
                                        body_geometry->core_to_skin_conductance_W_K)
                       : 1.0 / (1.0 / body_geometry->core_to_skin_conductance_W_K + 1.0 / skin_to_air)) +
            substrate_conductance;
        result.time_constant_s = heat_capacity / core_to_air;
        return result;
    }
    // with nodes: the whole body as one, paths torso, limbs and substrate in parallel
    f64 inner = 0.0; // core to skin, W/K (whole torso, before the by_medium share)
    if (animal->has_shell)
    {
        const f64 blood_shell = blood_conductance(animal, pars,
                                                  shell_C > temperature_core_C ? pars->blood_flow_heating_g_kg_s
                                                                               : pars->blood_flow_cooling_g_kg_s);
        inner = 1.0 / (1.0 / (core_to_skin_conductance / pars->shell_position + blood_shell) +
                       1.0 / (core_to_skin_conductance / (1.0 - pars->shell_position)));
    }
    else
    {
        inner = core_to_skin_conductance + blood_conductance(animal, pars,
                                                             ts > temperature_core_C ? pars->blood_flow_heating_g_kg_s
                                                                                     : pars->blood_flow_cooling_g_kg_s);
    }
    f64 core_to_air = (by_medium ? 1.0 / (1.0 / (air_share * inner) + 1.0 / skin_to_air) +
                                       water_path(&water_inputs, temperature_skin_water_C, water_share, inner)
                                 : 1.0 / (1.0 / inner + 1.0 / skin_to_air)) +
                      substrate_conductance;
    if (animal->has_limbs)
    {
        const f64 tl = limbs_C;
        const f64 limb_radiative = 4.0 * pars->longwave_emissivity * stefan_boltzmann_constant * pars->view_factor *
                                   limb_inputs.exposed_area * cube(celsius_to_kelvin(tl));
        const f64 limb_convective =
            result.limbs_surface.convection.heat_transfer_coefficient * limb_inputs.exposed_area;
        const f64 limb_evaporative =
            (evaluate_skin_balance(&limb_inputs, tl + step).evaporation_W - result.limbs_surface.evaporation_W) / step;
        const f64 limb_water =
            limb_inputs.in_water
                ? water_heat_transfer_coefficient(limb_inputs.water_properties, limb_inputs.water_length, tl,
                                                  limb_inputs.temperature_water_C, limb_inputs.water_speed_m_s) *
                      limb_inputs.submerged_area
                : 0.0;
        const f64 limb_to_air = limb_radiative + limb_convective + maximum(limb_evaporative, 0.0) + limb_water;
        const f64 core_to_limbs =
            limb_inputs.core_to_skin_conductance +
            (tl > temperature_core_C ? limb_inputs.blood_heating_W_K : limb_inputs.blood_cooling_W_K);
        if (core_to_limbs > 0.0 && limb_to_air > 0.0)
            core_to_air += 1.0 / (1.0 / core_to_limbs + 1.0 / limb_to_air);
    }
    result.time_constant_s = heat_capacity / core_to_air;
    return result;
}

struct NodeRate
{
    const Animal *animal;
    const BodyInputs *inputs;
    const Conditions *conditions;
    f64 time_since_contact_s, temperature_core_C, body_mass_kg;
    const Posture *posture;
    const NodeTemperatures *node_temperatures;
    SkinGuess *skin; // the T_s of the previous trial
};

static Fluxes node_trial(NodeRate *node_rate, const NodeTemperatures *trial)
{
    const Fluxes fluxes_now = fluxes(node_rate->animal, node_rate->inputs, node_rate->conditions,
                                     node_rate->time_since_contact_s, node_rate->temperature_core_C,
                                     node_rate->body_mass_kg, node_rate->posture, false, node_rate->skin, trial);
    *node_rate->skin = guess_from(&fluxes_now.skin);
    return fluxes_now;
}

static f64 limbs_rate(void *data, f64 limbs)
{
    NodeRate *node_rate = (NodeRate *)data;
    NodeTemperatures trial = *node_rate->node_temperatures;
    trial.limbs_C = limbs;
    return node_trial(node_rate, &trial).temperature_limbs_rate_K_s;
}

static f64 shell_rate(void *data, f64 shell)
{
    NodeRate *node_rate = (NodeRate *)data;
    NodeTemperatures trial = *node_rate->node_temperatures;
    trial.shell_C = shell;
    return node_trial(node_rate, &trial).temperature_shell_rate_K_s;
}

static Fluxes fluxes_nodes_steady(const Animal *animal, const BodyInputs *inputs, const Conditions *conditions,
                                  f64 time_since_contact_s, f64 temperature_core_C, f64 body_mass_kg,
                                  const Posture *posture, bool with_time_constant)
{
    NodeTemperatures nodes = no_node_temperatures;
    const f64 water = isnan(conditions->temperature_water_C) ? temperature_core_C : conditions->temperature_water_C;
    const f64 lower = minimum(minimum(minimum(temperature_core_C, conditions->temperature_air_C),
                                      conditions->temperature_substrate_C),
                              water) -
                      40.0;
    const f64 upper = maximum(maximum(maximum(temperature_core_C, conditions->temperature_air_C),
                                      conditions->temperature_substrate_C),
                              water) +
                      40.0;
    SkinGuess skin = no_skin_guess;
    NodeRate rate = {animal,  inputs, conditions, time_since_contact_s, temperature_core_C, body_mass_kg,
                     posture, &nodes, &skin};
    // the limbs depend on the core only
    if (animal->has_limbs)
        nodes.limbs_C = find_root_secant(limbs_rate, &rate, temperature_core_C, NAN, 1.0, lower, upper, 1e-8, 0);
    if (animal->has_shell)
        nodes.shell_C = find_root_secant(shell_rate, &rate, temperature_core_C, NAN, 1.0, lower, upper, 1e-8, 0);
    return fluxes(animal, inputs, conditions, time_since_contact_s, temperature_core_C, body_mass_kg, posture,
                  with_time_constant, &skin, &nodes);
}

static void body_derivatives(const Animal *animal, const BodyInputs *inputs, const StateLayout *layout,
                             const Conditions *conditions, f64 time_since_contact_s, const f64 *state,
                             const Posture *posture, f64 *rates, SkinGuess *skin_guess)
{
    const NodeTemperatures nodes = node_temperatures_in_state(animal, layout, state);
    const Fluxes fluxes_now = fluxes(animal, inputs, conditions, time_since_contact_s, state[layout->temperature_core],
                                     state[layout->body_mass], posture, false, skin_guess, &nodes);
    *skin_guess = guess_from(&fluxes_now.skin);
    for (u64 i = 0; i < layout->size; ++i)
        rates[i] = 0.0;
    if (inputs->budget && layout->deb_time >= 0)
        rates[layout->deb_time] = fluxes_now.temperature_correction / seconds_per_day;
    if (layout->drinking >= 0)
        rates[layout->drinking] = fluxes_now.drinking_kg_s;
    rates[layout->temperature_core] = fluxes_now.temperature_core_rate_K_s;
    rates[layout->body_mass] = fluxes_now.storage_kg_s;
    rates[layout->evaporation] = fluxes_now.evaporation_kg_s;
    rates[layout->eyes] = fluxes_now.eyes_kg_s;
    rates[layout->respiration] = fluxes_now.respiration_kg_s;
    rates[layout->uptake] = fluxes_now.uptake_kg_s;
    rates[layout->urination] = fluxes_now.urination_kg_s;
    if (animal->has_shell && layout->shell >= 0)
        rates[layout->shell] = fluxes_now.temperature_shell_rate_K_s;
    if (animal->has_limbs && layout->limbs >= 0)
        rates[layout->limbs] = fluxes_now.temperature_limbs_rate_K_s;
}

struct CoreRate
{
    const Animal *animal;
    const BodyInputs *inputs;
    const Conditions *conditions;
    f64 time_since_contact_s, mass_kg;
    const Posture *posture;
    bool with_steady_nodes;
    SkinGuess *skin;
};

static f64 core_rate(void *data, f64 core)
{
    CoreRate *rate_data = (CoreRate *)data;
    const Fluxes fluxes_now =
        rate_data->with_steady_nodes
            ? fluxes_nodes_steady(rate_data->animal, rate_data->inputs, rate_data->conditions,
                                  rate_data->time_since_contact_s, core, rate_data->mass_kg, rate_data->posture, false)
            : fluxes(rate_data->animal, rate_data->inputs, rate_data->conditions, rate_data->time_since_contact_s, core,
                     rate_data->mass_kg, rate_data->posture, false, rate_data->skin, 0);
    *rate_data->skin = guess_from(&fluxes_now.skin);
    return fluxes_now.temperature_core_rate_K_s;
}

static Fluxes fluxes_at_steady_state(const Animal *animal, const BodyInputs *inputs, const Conditions *conditions,
                                     f64 hydration, f64 time_since_contact_s, const Posture *posture,
                                     f64 temperature_core_guess_C)
{
    const f64 mass = hydration * animal->standard_mass_kg;
    const bool nodes = animal->has_shell || animal->has_limbs;
    SkinGuess skin = no_skin_guess;
    CoreRate rate = {animal, inputs, conditions, time_since_contact_s, mass, posture, nodes, &skin};
    const f64 guess = isfinite(temperature_core_guess_C) ? temperature_core_guess_C : conditions->temperature_air_C;
    const f64 core =
        find_root_secant(core_rate, &rate, guess, NAN, 1.0, minimum(guess, conditions->temperature_air_C) - 40.0,
                         maximum(guess, conditions->temperature_air_C) + 40.0, 1e-8, 0);
    return nodes ? fluxes_nodes_steady(animal, inputs, conditions, time_since_contact_s, core, mass, posture, true)
                 : fluxes(animal, inputs, conditions, time_since_contact_s, core, mass, posture, true, &skin, 0);
}

struct CoreBalance
{
    const Animal *animal;
    const Conditions *conditions;
    const Parameters *parameters;
    const BodyGeometry *geometry;
    f64 mass_g;
    const AirState *air;
    f64 temperature_skin_C;
};

static f64 core_balance(void *data, f64 core)
{
    const CoreBalance *balance_data = (const CoreBalance *)data;
    const f64 metabolism = balance_data->animal->options.metabolism == Metabolism_none
                               ? 0.0
                               : metabolic_heat(balance_data->parameters, core, balance_data->mass_g);
    const f64 substrate_conductance =
        substrate_conductance_at(balance_data->animal, balance_data->conditions, balance_data->geometry);
    return substrate_conductance * (balance_data->conditions->temperature_substrate_C - core) + metabolism -
           balance_data->geometry->core_to_skin_conductance_W_K * (core - balance_data->temperature_skin_C) -
           respiration(balance_data->parameters, metabolism, balance_data->parameters->respiratory_quotient, core,
                       balance_data->conditions, balance_data->air)
               .heat_W;
}

static f64 core_from_skin(const Animal *animal, const Conditions *conditions, f64 temperature_skin_C, f64 hydration,
                          const Posture *posture)
{
    const Parameters *pars = parameters_in(animal, posture);
    const BodyGeometry *body_geometry = geometry(animal, posture);
    const f64 mass_g = hydration * animal->standard_mass_kg / kilograms_per_gram;
    const AirState air =
        air_state(conditions->temperature_air_C, conditions->humidity_air_percent, conditions->pressure_Pa);
    // K_vc (T_v - T_c) + M(T_c) - K_cs (T_c - T_s) - L V (rho_l - rho_a) = 0
    CoreBalance balance = {animal, conditions, pars, body_geometry, mass_g, &air, temperature_skin_C};
    return find_root(core_balance, &balance, temperature_skin_C - 20.0, temperature_skin_C + 20.0, 1e-10);
}
