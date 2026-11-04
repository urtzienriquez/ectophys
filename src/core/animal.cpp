#include "animal.h"
#include "types.h"
#include "errors.h"

#include <assert.h>
#include <math.h>

#include "../numerics/root_finding.h"
#include "../physics/air_properties.h"
#include "../physics/conduction.h"
#include "../physics/constants.h"
#include "../physics/powers.h"
#include "../physics/soil_water_uptake.h"
#include "../physiology/drinking.h"
#include "../physiology/metabolism_respiration.h"
#include "../physiology/water_potential.h"

static void compute_geometries(Animal *animal, f64 standard_mass_g)
{
    for (u64 state = 0; state < animal->options.body_state_count; ++state)
    {
        for (u32 orientation = 0; orientation < Orientation_count; ++orientation)
        {
            Posture posture = {};
            posture.orientation = (Orientation)orientation;
            posture.body_state = state;
            const BodyGeometry g =
                compute_body_geometry(&animal->state_parameters[state], &animal->options, standard_mass_g, &posture);
            // the limbs take their area from the exposed skin
            if (animal->has_limbs && !(animal->parameters.appendage_area_fraction * g.total_area < g.exposed_area))
            {
                fail("appendage_area_fraction leaves no exposed skin to the torso in body state %s",
                     animal->options.body_states[state].name);
                return;
            }
            animal->geometries[state * Orientation_count + orientation] = g;
        }
    }
}

// the substrate conductivity of the environment, else the parameter
static f64 substrate_conductance_at(const Animal *animal, const Conditions *c, const BodyGeometry *g)
{
    const f64 conductivity = isnan(c->substrate_conductivity_W_m_K) ? animal->parameters.substrate_conductivity_W_m_K
                                                                    : c->substrate_conductivity_W_m_K;
    return substrate_to_core_conductance(&animal->parameters, &animal->options, g, conductivity);
}

static Animal make_animal(const Parameters *parameters, f64 standard_mass_g)
{
    Animal animal = {};
    animal.parameters = *parameters;
    animal.options = resolve_options(parameters);
    animal.default_posture = default_posture(parameters, &animal.options);
    animal.standard_mass_kg = standard_mass_g * kilograms_per_gram;
    for (u64 state_index = 0; state_index < animal.options.body_state_count; ++state_index)
    {
        const BodyState *state = &animal.options.body_states[state_index];
        Parameters p = *parameters;
        if (!isnan(state->solar_absorptivity))
            p.solar_absorptivity = state->solar_absorptivity;
        if (!isnan(state->skin_resistance_s_m))
            p.skin_resistance_s_m = state->skin_resistance_s_m;
        if (!isnan(state->skin_wet_fraction))
            p.skin_wet_fraction = state->skin_wet_fraction;
        animal.state_parameters[state_index] = p;
    }
    animal.has_shell = animal.options.thermal_layers == ThermalLayers_core_shell;
    animal.has_limbs = animal.options.appendages == Appendages_limbs;
    compute_geometries(&animal, standard_mass_g);
    return animal;
}

static void set_standard_mass(Animal *animal, f64 standard_mass_g)
{
    animal->standard_mass_kg = standard_mass_g * kilograms_per_gram;
    compute_geometries(animal, standard_mass_g);
}

static const BodyGeometry *geometry(const Animal *animal, const Posture *posture)
{
    assert(posture->body_state < animal->options.body_state_count);
    return &animal->geometries[posture->body_state * Orientation_count + posture->orientation];
}

static const Parameters *parameters_in(const Animal *animal, const Posture *posture)
{
    assert(posture->body_state < animal->options.body_state_count);
    return &animal->state_parameters[posture->body_state];
}

static Posture posture_like(const Animal *animal, const Posture *posture, const Animal *other)
{
    Posture like = animal->default_posture;
    like.orientation = posture->orientation;
    assert(posture->body_state < other->options.body_state_count);
    const char *name = other->options.body_states[posture->body_state].name;
    for (u64 i = 0; i < animal->options.body_state_count; ++i)
    {
        if (same_text(animal->options.body_states[i].name, name))
            like.body_state = i;
    }
    return like;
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

static BodyNodes nodes_in(const Animal *animal, const StateLayout *layout, const f64 *state)
{
    BodyNodes nodes = no_body_nodes;
    if (animal->has_shell && layout->shell >= 0)
        nodes.shell_C = state[layout->shell];
    if (animal->has_limbs && layout->limbs >= 0)
        nodes.limbs_C = state[layout->limbs];
    return nodes;
}

// m_b c_b (W/K), flow in g/(kg s) of standard mass (Tracy 1982 Eq. 9)
static f64 blood_conductance(const Animal *animal, const Parameters *p, f64 flow_g_kg_s)
{
    return flow_g_kg_s / 1000.0 * animal->standard_mass_kg * p->blood_specific_heat_J_kg_K;
}

static void scale_skin(SkinBalanceInputs *in, f64 share, bool eyes)
{
    AbsorbedRadiation *r = &in->radiation;
    r->solar_direct *= share;
    r->solar_scattered *= share;
    r->solar_reflected *= share;
    r->longwave_sky *= share;
    r->longwave_ground *= share;
    r->total *= share;
    in->emission_factor *= share;
    in->exposed_area *= share;
    in->evaporation.wet_area *= share;
    if (!eyes)
        in->evaporation.eyes_area = 0.0;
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

static Fluxes fluxes(const Animal *animal, const BodyInputs *inputs, const Conditions *c, f64 time_since_contact_s,
                     f64 temperature_core_C, f64 body_mass_kg, const Posture *posture, bool with_time_constant,
                     const SkinGuess *skin_guess, const BodyNodes *nodes)
{
    const SkinGuess no_guess = no_skin_guess;
    const BodyNodes no_nodes = no_body_nodes;
    if (!skin_guess)
        skin_guess = &no_guess;
    if (!nodes)
        nodes = &no_nodes;
    const Parameters *p = parameters_in(animal, posture);
    const BodyGeometry *g = geometry(animal, posture);
    Fluxes f; // not = {}: zeroing it at every evaluation is measurable
    f.temperature_core_C = temperature_core_C;
    f.body_mass_g = body_mass_kg / kilograms_per_gram;
    f.hydration = body_mass_kg / animal->standard_mass_kg;
    // Psi(theta): Eq. 19 or the specific hydration
    f.water_potential_J_kg = water_potential(p, &animal->options, f.hydration);

    const AirState air = air_state(c->temperature_air_C, c->humidity_air_percent, c->pressure_Pa);

    f.temperature_shell_C = NAN;
    f.temperature_limbs_C = NAN;
    f.temperature_shell_rate_K_s = 0.0;
    f.temperature_limbs_rate_K_s = 0.0;
    f.core_to_shell_W = 0.0;
    f.blood_to_shell_W = 0.0;
    f.core_to_limbs_W = 0.0;
    f.blood_to_limbs_W = 0.0;
    f.limbs = {};
    const f64 shell_C =
        animal->has_shell ? (isnan(nodes->shell_C) ? temperature_core_C : nodes->shell_C) : temperature_core_C;
    const f64 limbs_C =
        animal->has_limbs ? (isnan(nodes->limbs_C) ? temperature_core_C : nodes->limbs_C) : temperature_core_C;
    if (animal->has_shell)
        f.temperature_shell_C = shell_C;
    if (animal->has_limbs)
        f.temperature_limbs_C = limbs_C;
    const bool layered = animal->has_shell || animal->has_limbs || p->blood_flow_heating_g_kg_s > 0.0 ||
                         p->blood_flow_cooling_g_kg_s > 0.0;

    // ---- exposed skin: Eq. 6 solved for T_s ----
    SkinBalanceInputs skin_inputs =
        prepare_skin_balance(p, &animal->options, g, c, &air, temperature_core_C, f.water_potential_J_kg);
    // limbs: A_l = f_l (A_s + A_v) from the exposed skin; torso keeps (A_s - A_l) / A_s of its
    // terms, limbs A_l / A_s (eyes with the torso); limbs are cylinders at T_l
    SkinBalanceInputs limb_inputs; // only with limbs (not = {}: costly per evaluation)
    if (animal->has_limbs)
    {
        const f64 limb_area = p->appendage_area_fraction * g->total_area;
        const f64 limb_share = limb_area / g->exposed_area, torso_share = 1.0 - limb_share;
        limb_inputs = skin_inputs;
        scale_skin(&skin_inputs, torso_share, true);
        scale_skin(&limb_inputs, limb_share, false);
        limb_inputs.submerged_area = skin_inputs.submerged_area * limb_area / g->total_area;
        skin_inputs.submerged_area -= limb_inputs.submerged_area;
        limb_inputs.water_length = p->appendage_diameter_m;
        limb_inputs.convection = prepare_limb_convection(p, &animal->options, p->appendage_diameter_m, c, &air);
        // tissue K_t and blood K_bl (heating flow when T_l > T_c, else cooling)
        limb_inputs.temperature_core_C = temperature_core_C;
        limb_inputs.core_to_skin_conductance = p->appendage_tissue_conductance_W_K;
        limb_inputs.blood_heating_W_K = blood_conductance(animal, p, p->blood_flow_appendage_heating_g_kg_s);
        limb_inputs.blood_cooling_W_K = blood_conductance(animal, p, p->blood_flow_appendage_cooling_g_kg_s);
    }
    // with a shell at x (0 core, 1 skin): K_csh = K_cs / x, K_shs = K_cs / (1 - x), in series K_cs;
    // blood flow goes to the node next to the core (shell, else skin)
    const f64 core_to_skin_conductance = skin_inputs.core_to_skin_conductance;
    if (animal->has_shell)
    {
        skin_inputs.temperature_core_C = shell_C;
        skin_inputs.core_to_skin_conductance = core_to_skin_conductance / (1.0 - p->shell_position);
    }
    else
    {
        skin_inputs.blood_heating_W_K = blood_conductance(animal, p, p->blood_flow_heating_g_kg_s);
        skin_inputs.blood_cooling_W_K = blood_conductance(animal, p, p->blood_flow_cooling_g_kg_s);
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
            water_side->solar_direct = share * air_side->solar_direct;
            water_side->solar_scattered = share * air_side->solar_scattered;
            water_side->solar_reflected = share * air_side->solar_reflected;
            water_side->total = water_side->solar_direct + water_side->solar_scattered + water_side->solar_reflected;
            air_side->solar_direct -= water_side->solar_direct;
            air_side->solar_scattered -= water_side->solar_scattered;
            air_side->solar_reflected -= water_side->solar_reflected;
            air_side->total -= water_side->total;
        }
        water_inputs.emission_factor = 0.0;
        water_inputs.exposed_area = 0.0;
        water_inputs.evaporation.wet_area = 0.0;
        water_inputs.evaporation.eyes_area = 0.0;
        water_inputs.core_to_skin_conductance *= water_share;
        water_inputs.blood_heating_W_K *= water_share;
        water_inputs.blood_cooling_W_K *= water_share;
        skin_inputs.submerged_area = 0.0;
        skin_inputs.core_to_skin_conductance *= 1.0 - water_share;
        skin_inputs.blood_heating_W_K *= 1.0 - water_share;
        skin_inputs.blood_cooling_W_K *= 1.0 - water_share;
    }
    f.skin = solve_skin_balance(&skin_inputs, skin_guess);
    const f64 temperature_skin_air_C = f.skin.temperature_skin_C;
    f64 temperature_skin_water_C = NAN;
    if (by_medium)
    {
        const SkinBalance water = solve_skin_balance(&water_inputs, 0);
        temperature_skin_water_C = water.temperature_skin_C;
        f.skin.temperature_skin_C =
            (1.0 - water_share) * temperature_skin_air_C + water_share * temperature_skin_water_C;
        f.skin.core_to_skin_W += water.core_to_skin_W;
        f.skin.blood_to_skin_W += water.blood_to_skin_W;
        if (skin_inputs.submerged_solar_share > 0.0)
        {
            f.skin.radiation_absorbed_W += water.radiation_absorbed_W;
            f.skin.radiation.solar_direct += water.radiation.solar_direct;
            f.skin.radiation.solar_scattered += water.radiation.solar_scattered;
            f.skin.radiation.solar_reflected += water.radiation.solar_reflected;
            f.skin.radiation.total += water.radiation.total;
        }
        f.skin.water_to_skin_W = water.water_to_skin_W;
    }
    f.temperature_skin_C = f.skin.temperature_skin_C;

    // ---- core, Eq. 7 ----
    f64 oxygen_demand_W; // as metabolic heat at 20.1 J/ml O2
    f64 respiratory_quotient = p->respiratory_quotient;
    f.temperature_correction = NAN;
    f.food_water_kg_s = 0.0;
    if (inputs->budget && inputs->carried)
    {
        f.temperature_correction = temperature_correction(inputs->budget, temperature_core_C);
        f.metabolism_W =
            animal->options.metabolism == Metabolism_none ? 0.0 : metabolic_heat(p, temperature_core_C, f.body_mass_g);
        oxygen_demand_W = f.metabolism_W;
    }
    else if (inputs->budget)
    {
        f.temperature_correction = temperature_correction(inputs->budget, temperature_core_C);
        f.food_water_kg_s = inputs->water_reference_kg_s * f.temperature_correction;
        const bool on = animal->options.metabolism == Metabolism_deb;
        f.metabolism_W = on ? inputs->heat_reference_W * f.temperature_correction : 0.0;
        oxygen_demand_W = on ? inputs->oxygen_reference_W * f.temperature_correction : 0.0;
        respiratory_quotient = inputs->respiratory_quotient;
    }
    else
    {
        f.metabolism_W = animal->options.metabolism == Metabolism_allometric
                             ? metabolic_heat(p, temperature_core_C, f.body_mass_g)
                             : 0.0;
        oxygen_demand_W = f.metabolism_W;
    }
    const Respiration breathing = respiration(p, oxygen_demand_W, respiratory_quotient, temperature_core_C, c, &air);
    f.respiration_W = breathing.heat_W;
    const f64 substrate_conductance = substrate_conductance_at(animal, c, g);
    f.substrate_to_core_W = substrate_conductance * (c->temperature_substrate_C - temperature_core_C);
    const f64 heat_capacity = body_mass_kg * p->specific_heat_J_kg_K; // m c_p (Tracy: W c_p)
    if (!layered)
    {
        f.core_to_skin_W = g->core_to_skin_conductance * (temperature_core_C - f.temperature_skin_C);
        // Eq. 7 (animal.h): m c_p dT_c/dt = K_vc (T_v - T_c) + M - K_cs (T_c - T_s) - L V (rho_l - rho_a)
        f.temperature_core_rate_K_s =
            (f.substrate_to_core_W + f.metabolism_W - f.core_to_skin_W - f.respiration_W) / heat_capacity;
        f.temperature_body_rate_K_s = f.temperature_core_rate_K_s;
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
        f.core_to_skin_W = f.skin.core_to_skin_W; // from the inner node (core or shell)
        if (animal->has_shell)
        {
            const f64 blood_shell = blood_conductance(
                animal, p, shell_C > temperature_core_C ? p->blood_flow_heating_g_kg_s : p->blood_flow_cooling_g_kg_s);
            f.blood_to_shell_W = blood_shell * (temperature_core_C - shell_C);
            f.core_to_shell_W =
                core_to_skin_conductance / p->shell_position * (temperature_core_C - shell_C) + f.blood_to_shell_W;
            f.temperature_shell_rate_K_s =
                (f.core_to_shell_W - f.skin.core_to_skin_W) / (p->shell_mass_fraction * heat_capacity);
            core_out_W = f.core_to_shell_W;
        }
        else
        {
            f.blood_to_shell_W = f.skin.blood_to_skin_W;
            core_out_W = f.skin.core_to_skin_W;
        }
        if (animal->has_limbs)
        {
            f.limbs = evaluate_skin_balance(&limb_inputs, limbs_C);
            f.core_to_limbs_W = f.limbs.core_to_skin_W;
            f.blood_to_limbs_W = f.limbs.blood_to_skin_W;
            const f64 limbs_net = f.limbs.radiation_absorbed_W + f.limbs.core_to_skin_W + f.limbs.water_to_skin_W -
                                  f.limbs.longwave_emitted_W - f.limbs.convection_W - f.limbs.evaporation_W;
            f.temperature_limbs_rate_K_s = limbs_net / (p->appendage_mass_fraction * heat_capacity);
        }
        const f64 core_fraction = 1.0 - (animal->has_shell ? p->shell_mass_fraction : 0.0) -
                                  (animal->has_limbs ? p->appendage_mass_fraction : 0.0);
        f.temperature_core_rate_K_s =
            (f.substrate_to_core_W + f.metabolism_W - core_out_W - f.core_to_limbs_W - f.respiration_W) /
            (core_fraction * heat_capacity);
        // sum_i m_i c_p dT_i/dt = m c_p dT/dt: the external flows only (internal ones cancel)
        const f64 limbs_external = animal->has_limbs
                                       ? f.limbs.radiation_absorbed_W + f.limbs.water_to_skin_W -
                                             f.limbs.longwave_emitted_W - f.limbs.convection_W - f.limbs.evaporation_W
                                       : 0.0;
        f.temperature_body_rate_K_s =
            (f.substrate_to_core_W + f.metabolism_W - f.skin.core_to_skin_W + limbs_external - f.respiration_W) /
            heat_capacity;
    }

    // ---- water, Eq. 1 ----
    f.evaporation_kg_s = f.skin.evaporation_kg_s + f.limbs.evaporation_kg_s; // m_a, Eq. 3 (torso and limbs)
    f.eyes_kg_s = f.skin.eyes_kg_s;
    f.respiration_kg_s = breathing.water_kg_s; // m_o
    // m_s, Eq. 2 and Appendix I
    const SoilUptake soil =
        soil_water_uptake(p, &animal->options, g, c, time_since_contact_s, f.water_potential_J_kg, temperature_core_C);
    f.uptake_kg_s = soil.uptake_kg_s;
    f.uptake_equilibrium_kg_s = soil.uptake_equilibrium_kg_s;
    f.soil_conductivity_kg_s_m3 = soil.soil_conductivity_kg_s_m3;
    f.soil_diffusivity_m2_s = soil.soil_diffusivity_m2_s;
    // m_d = a r W min(1, (1 - theta) / 0.01)
    f.drinking_kg_s =
        inputs->drinking ? drinking_kg_s(p, c->drinking_water_available, f.hydration, animal->standard_mass_kg) : 0.0;
    const f64 net_gain =
        f.uptake_kg_s + f.food_water_kg_s - f.evaporation_kg_s - f.eyes_kg_s - f.respiration_kg_s + f.drinking_kg_s;
    // Tracy: m_u = max(0, m_s - m_a - m_o) when theta >= 1, else 0
    f.urination_kg_s = (p->urination && f.hydration >= 1.0 && net_gain > 0.0) ? net_gain : 0.0;
    // Eq. 1 (animal.h): m_st = dm/dt = m_s - m_a - m_u - m_o (+ m_d)
    f.storage_kg_s = net_gain - f.urination_kg_s;

    // ---- time constant (output only) ----
    //   tau = m c_p / [K_vc + (1/K_cs + 1/G_s)^-1]
    //   G_s = 4 epsilon sigma F A_s T_s^3 + h_c A_s + d(q_evap)/dT_s (+ h_w A_w), linearised at T_s
    f.time_constant_s = NAN;
    if (!with_time_constant)
        return f;
    const f64 ts = temperature_skin_air_C;
    const f64 radiative = 4.0 * p->longwave_emissivity * stefan_boltzmann_constant * p->view_factor * g->exposed_area *
                          cube(celsius_to_kelvin(ts));
    const f64 convective = f.skin.convection.heat_transfer_coefficient * g->exposed_area;
    const f64 step = 0.01;
    const f64 evaporative =
        (evaluate_skin_balance(&skin_inputs, ts + step).evaporation_W - f.skin.evaporation_W) / step;
    const f64 to_water =
        skin_inputs.in_water
            ? water_heat_transfer_coefficient(skin_inputs.water_properties, skin_inputs.water_length, ts,
                                              skin_inputs.temperature_water_C, skin_inputs.water_speed_m_s) *
                  skin_inputs.submerged_area
            : 0.0;
    const f64 skin_to_air =
        (skin_inputs.in_water || animal->has_limbs ? skin_inputs.exposed_area / g->exposed_area : 1.0) *
            (radiative + convective) +
        maximum(evaporative, 0.0) + to_water;
    // by_medium: the submerged skin is a second path, in parallel with the air skin
    const f64 air_share = 1.0 - water_share;
    if (!layered)
    {
        const f64 core_to_air =
            (by_medium
                 ? 1.0 / (1.0 / (air_share * g->core_to_skin_conductance) + 1.0 / skin_to_air) +
                       water_path(&water_inputs, temperature_skin_water_C, water_share, g->core_to_skin_conductance)
                 : 1.0 / (1.0 / g->core_to_skin_conductance + 1.0 / skin_to_air)) +
            substrate_conductance;
        f.time_constant_s = heat_capacity / core_to_air;
        return f;
    }
    // with nodes: the whole body as one, paths torso, limbs and substrate in parallel
    f64 inner = 0.0; // core to skin, W/K (whole torso, before the by_medium share)
    if (animal->has_shell)
    {
        const f64 blood_shell = blood_conductance(
            animal, p, shell_C > temperature_core_C ? p->blood_flow_heating_g_kg_s : p->blood_flow_cooling_g_kg_s);
        inner = 1.0 / (1.0 / (core_to_skin_conductance / p->shell_position + blood_shell) +
                       1.0 / (core_to_skin_conductance / (1.0 - p->shell_position)));
    }
    else
    {
        inner = core_to_skin_conductance + blood_conductance(animal, p,
                                                             ts > temperature_core_C ? p->blood_flow_heating_g_kg_s
                                                                                     : p->blood_flow_cooling_g_kg_s);
    }
    f64 core_to_air = (by_medium ? 1.0 / (1.0 / (air_share * inner) + 1.0 / skin_to_air) +
                                       water_path(&water_inputs, temperature_skin_water_C, water_share, inner)
                                 : 1.0 / (1.0 / inner + 1.0 / skin_to_air)) +
                      substrate_conductance;
    if (animal->has_limbs)
    {
        const f64 tl = limbs_C;
        const f64 limb_radiative = 4.0 * p->longwave_emissivity * stefan_boltzmann_constant * p->view_factor *
                                   limb_inputs.exposed_area * cube(celsius_to_kelvin(tl));
        const f64 limb_convective = f.limbs.convection.heat_transfer_coefficient * limb_inputs.exposed_area;
        const f64 limb_evaporative =
            (evaluate_skin_balance(&limb_inputs, tl + step).evaporation_W - f.limbs.evaporation_W) / step;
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
    f.time_constant_s = heat_capacity / core_to_air;
    return f;
}

struct NodeRate
{
    const Animal *animal;
    const BodyInputs *inputs;
    const Conditions *c;
    f64 time_since_contact_s, temperature_core_C, body_mass_kg;
    const Posture *posture;
    const BodyNodes *nodes;
    SkinGuess *skin; // the T_s of the previous trial
};

static Fluxes node_trial(NodeRate *r, const BodyNodes *trial)
{
    const Fluxes f = fluxes(r->animal, r->inputs, r->c, r->time_since_contact_s, r->temperature_core_C, r->body_mass_kg,
                            r->posture, false, r->skin, trial);
    *r->skin = guess_from(&f.skin);
    return f;
}

static f64 limbs_rate(void *data, f64 limbs)
{
    NodeRate *r = (NodeRate *)data;
    BodyNodes trial = *r->nodes;
    trial.limbs_C = limbs;
    return node_trial(r, &trial).temperature_limbs_rate_K_s;
}

static f64 shell_rate(void *data, f64 shell)
{
    NodeRate *r = (NodeRate *)data;
    BodyNodes trial = *r->nodes;
    trial.shell_C = shell;
    return node_trial(r, &trial).temperature_shell_rate_K_s;
}

static Fluxes fluxes_nodes_steady(const Animal *animal, const BodyInputs *inputs, const Conditions *c,
                                  f64 time_since_contact_s, f64 temperature_core_C, f64 body_mass_kg,
                                  const Posture *posture, bool with_time_constant)
{
    BodyNodes nodes = no_body_nodes;
    const f64 water = isnan(c->temperature_water_C) ? temperature_core_C : c->temperature_water_C;
    const f64 lower =
        minimum(minimum(minimum(temperature_core_C, c->temperature_air_C), c->temperature_substrate_C), water) - 40.0;
    const f64 upper =
        maximum(maximum(maximum(temperature_core_C, c->temperature_air_C), c->temperature_substrate_C), water) + 40.0;
    SkinGuess skin = no_skin_guess;
    NodeRate rate = {animal, inputs, c, time_since_contact_s, temperature_core_C, body_mass_kg, posture, &nodes, &skin};
    // the limbs depend on the core only
    if (animal->has_limbs)
        nodes.limbs_C = find_root_secant(limbs_rate, &rate, temperature_core_C, NAN, 1.0, lower, upper, 1e-8, 0);
    if (animal->has_shell)
        nodes.shell_C = find_root_secant(shell_rate, &rate, temperature_core_C, NAN, 1.0, lower, upper, 1e-8, 0);
    return fluxes(animal, inputs, c, time_since_contact_s, temperature_core_C, body_mass_kg, posture,
                  with_time_constant, &skin, &nodes);
}

static void derivatives(const Animal *animal, const BodyInputs *inputs, const StateLayout *layout, const Conditions *c,
                        f64 time_since_contact_s, const f64 *state, const Posture *posture, f64 *rates,
                        SkinGuess *skin_guess)
{
    const BodyNodes nodes = nodes_in(animal, layout, state);
    const Fluxes f = fluxes(animal, inputs, c, time_since_contact_s, state[layout->temperature_core],
                            state[layout->body_mass], posture, false, skin_guess, &nodes);
    *skin_guess = guess_from(&f.skin);
    for (u64 i = 0; i < layout->size; ++i)
        rates[i] = 0.0;
    if (inputs->budget && layout->deb_time >= 0)
        rates[layout->deb_time] = f.temperature_correction / seconds_per_day;
    if (layout->drinking >= 0)
        rates[layout->drinking] = f.drinking_kg_s;
    rates[layout->temperature_core] = f.temperature_core_rate_K_s;
    rates[layout->body_mass] = f.storage_kg_s;
    rates[layout->evaporation] = f.evaporation_kg_s;
    rates[layout->eyes] = f.eyes_kg_s;
    rates[layout->respiration] = f.respiration_kg_s;
    rates[layout->uptake] = f.uptake_kg_s;
    rates[layout->urination] = f.urination_kg_s;
    if (animal->has_shell && layout->shell >= 0)
        rates[layout->shell] = f.temperature_shell_rate_K_s;
    if (animal->has_limbs && layout->limbs >= 0)
        rates[layout->limbs] = f.temperature_limbs_rate_K_s;
}

struct CoreRate
{
    const Animal *animal;
    const BodyInputs *inputs;
    const Conditions *c;
    f64 time_since_contact_s, mass_kg;
    const Posture *posture;
    bool nodes;
    SkinGuess *skin;
};

static f64 core_rate(void *data, f64 core)
{
    CoreRate *r = (CoreRate *)data;
    const Fluxes f = r->nodes ? fluxes_nodes_steady(r->animal, r->inputs, r->c, r->time_since_contact_s, core,
                                                    r->mass_kg, r->posture, false)
                              : fluxes(r->animal, r->inputs, r->c, r->time_since_contact_s, core, r->mass_kg,
                                       r->posture, false, r->skin, 0);
    *r->skin = guess_from(&f.skin);
    return f.temperature_core_rate_K_s;
}

static Fluxes steady_state(const Animal *animal, const BodyInputs *inputs, const Conditions *c, f64 hydration,
                           f64 time_since_contact_s, const Posture *posture, f64 temperature_core_guess_C)
{
    const f64 mass = hydration * animal->standard_mass_kg;
    const bool nodes = animal->has_shell || animal->has_limbs;
    SkinGuess skin = no_skin_guess;
    CoreRate rate = {animal, inputs, c, time_since_contact_s, mass, posture, nodes, &skin};
    const f64 guess = isfinite(temperature_core_guess_C) ? temperature_core_guess_C : c->temperature_air_C;
    const f64 core = find_root_secant(core_rate, &rate, guess, NAN, 1.0, minimum(guess, c->temperature_air_C) - 40.0,
                                      maximum(guess, c->temperature_air_C) + 40.0, 1e-8, 0);
    return nodes ? fluxes_nodes_steady(animal, inputs, c, time_since_contact_s, core, mass, posture, true)
                 : fluxes(animal, inputs, c, time_since_contact_s, core, mass, posture, true, &skin, 0);
}

struct CoreBalance
{
    const Animal *animal;
    const Conditions *c;
    const Parameters *p;
    const BodyGeometry *g;
    f64 mass_g;
    const AirState *air;
    f64 temperature_skin_C;
};

static f64 core_balance(void *data, f64 core)
{
    const CoreBalance *b = (const CoreBalance *)data;
    const f64 metabolism =
        b->animal->options.metabolism == Metabolism_none ? 0.0 : metabolic_heat(b->p, core, b->mass_g);
    const f64 substrate_conductance = substrate_conductance_at(b->animal, b->c, b->g);
    return substrate_conductance * (b->c->temperature_substrate_C - core) + metabolism -
           b->g->core_to_skin_conductance * (core - b->temperature_skin_C) -
           respiration(b->p, metabolism, b->p->respiratory_quotient, core, b->c, b->air).heat_W;
}

static f64 core_from_skin(const Animal *animal, const Conditions *c, f64 temperature_skin_C, f64 hydration,
                          const Posture *posture)
{
    const Parameters *p = parameters_in(animal, posture);
    const BodyGeometry *g = geometry(animal, posture);
    const f64 mass_g = hydration * animal->standard_mass_kg / kilograms_per_gram;
    const AirState air = air_state(c->temperature_air_C, c->humidity_air_percent, c->pressure_Pa);
    // K_vc (T_v - T_c) + M(T_c) - K_cs (T_c - T_s) - L V (rho_l - rho_a) = 0
    CoreBalance balance = {animal, c, p, g, mass_g, &air, temperature_skin_C};
    return find_root(core_balance, &balance, temperature_skin_C - 20.0, temperature_skin_C + 20.0, 1e-10);
}
