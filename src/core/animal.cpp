#include "animal.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "../numerics/root_finding.h"
#include "../physics/air_properties.h"
#include "../physics/conduction.h"
#include "../physics/constants.h"
#include "../physics/soil_water_uptake.h"
#include "../physiology/drinking.h"
#include "../physiology/metabolism_respiration.h"
#include "../physiology/water_potential.h"

namespace ectophys
{

namespace
{

int orientation_index(Orientation orientation)
{
    return orientation == Orientation::normal_to_sun ? 0 : orientation == Orientation::parallel_to_sun ? 1 : 2;
}

// the geometry of every body state and orientation at a standard mass
void compute_geometries(Animal *animal, double standard_mass_g)
{
    for (size_t state = 0; state < animal->geometries.size(); ++state)
    {
        for (Orientation orientation : {Orientation::normal_to_sun, Orientation::parallel_to_sun, Orientation::average})
        {
            Posture posture = {};
            posture.orientation = orientation;
            posture.body_state = state;
            const BodyGeometry g =
                compute_body_geometry(&animal->state_parameters[state], &animal->options, standard_mass_g, &posture);
            // the limbs take appendage_area_fraction of the total area from the exposed skin
            if (animal->has_limbs && !(animal->parameters.appendage_area_fraction * g.total_area < g.exposed_area))
            {
                throw std::invalid_argument(
                    "appendage_area_fraction leaves no exposed skin to the torso in body state " +
                    animal->options.body_states[state].name);
            }
            animal->geometries[state][orientation_index(orientation)] = g;
        }
    }
}

// the conductance from the substrate to the core: the substrate conductivity of the
// environment, or the parameter where it is missing
double substrate_conductance_at(const Animal *animal, const Conditions *c, const BodyGeometry *g)
{
    const double conductivity = std::isnan(c->substrate_conductivity_W_m_K)
                                    ? animal->parameters.substrate_conductivity_W_m_K
                                    : c->substrate_conductivity_W_m_K;
    return substrate_to_core_conductance(&animal->parameters, &animal->options, g, conductivity);
}

} // namespace

Animal make_animal(const Parameters *parameters, double standard_mass_g)
{
    Animal animal = {};
    animal.parameters = *parameters;
    animal.options = resolve_options(parameters);
    animal.default_posture = default_posture(parameters, &animal.options);
    animal.standard_mass_kg = standard_mass_g * kilograms_per_gram;
    // the parameters of each body state: the physiological values it replaces
    for (const BodyState &state : animal.options.body_states)
    {
        Parameters p = *parameters;
        if (!std::isnan(state.solar_absorptivity))
            p.solar_absorptivity = state.solar_absorptivity;
        if (!std::isnan(state.skin_resistance_s_m))
            p.skin_resistance_s_m = state.skin_resistance_s_m;
        if (!std::isnan(state.skin_wet_fraction))
            p.skin_wet_fraction = state.skin_wet_fraction;
        animal.state_parameters.push_back(p);
    }
    animal.geometries.resize(animal.options.body_states.size());
    animal.has_shell = animal.options.thermal_layers == ThermalLayers::core_shell;
    animal.has_limbs = animal.options.appendages == Appendages::limbs;
    compute_geometries(&animal, standard_mass_g);
    return animal;
}

void set_standard_mass(Animal *animal, double standard_mass_g)
{
    animal->standard_mass_kg = standard_mass_g * kilograms_per_gram;
    compute_geometries(animal, standard_mass_g);
}

const BodyGeometry *geometry(const Animal *animal, const Posture *posture)
{
    if (posture->body_state >= animal->geometries.size())
        throw std::logic_error("a posture with an unknown body state");
    return &animal->geometries[posture->body_state][orientation_index(posture->orientation)];
}

const Parameters *parameters_in(const Animal *animal, const Posture *posture)
{
    if (posture->body_state >= animal->state_parameters.size())
        throw std::logic_error("a posture with an unknown body state");
    return &animal->state_parameters[posture->body_state];
}

Posture posture_like(const Animal *animal, const Posture *posture, const Animal *other)
{
    Posture like = animal->default_posture;
    like.orientation = posture->orientation;
    const std::string &name = other->options.body_states.at(posture->body_state).name;
    for (size_t i = 0; i < animal->options.body_states.size(); ++i)
    {
        if (animal->options.body_states[i].name == name)
            like.body_state = i;
    }
    return like;
}

StateLayout state_layout(bool energy_budget, bool drinking_at_rate, bool shell, bool limbs)
{
    StateLayout layout = {};
    if (energy_budget)
        layout.deb_time = static_cast<long>(layout.size++);
    if (drinking_at_rate)
        layout.drinking = static_cast<long>(layout.size++);
    if (shell)
        layout.shell = static_cast<long>(layout.size++);
    if (limbs)
        layout.limbs = static_cast<long>(layout.size++);
    return layout;
}

BodyNodes nodes_in(const Animal *animal, const StateLayout *layout, const double *state)
{
    BodyNodes nodes = {};
    if (animal->has_shell && layout->shell >= 0)
        nodes.shell_C = state[layout->shell];
    if (animal->has_limbs && layout->limbs >= 0)
        nodes.limbs_C = state[layout->limbs];
    return nodes;
}

Fluxes fluxes(const Animal *animal, const BodyInputs *inputs, const Conditions *c, double time_since_contact_s,
              double temperature_core_C, double body_mass_kg, const Posture *posture, bool with_time_constant,
              const SkinGuess *skin_guess, const BodyNodes *nodes)
{
    const SkinGuess no_guess{}; // not given: Eq. 6 solved from the inner node
    const BodyNodes no_nodes{}; // not given: at the core temperature
    if (!skin_guess)
        skin_guess = &no_guess;
    if (!nodes)
        nodes = &no_nodes;
    const Parameters &p = *parameters_in(animal, posture);
    const BodyGeometry &g = *geometry(animal, posture);
    Fluxes f; // not = {}: zeroing its 624 bytes at every evaluation costs a few % of a run
    f.temperature_core_C = temperature_core_C;
    f.body_mass_g = body_mass_kg / kilograms_per_gram;
    // hydration level: theta = m / W
    f.hydration = body_mass_kg / animal->standard_mass_kg;
    // body water potential Psi(theta): Eq. 19 or the specific hydration (water_potential.h)
    f.water_potential_J_kg = water_potential(&p, &animal->options, f.hydration);

    const AirState air = air_state(c->temperature_air_C, c->humidity_air_percent, c->pressure_Pa);

    // the other nodes: the shell and the limbs, at T_c where not known
    f.temperature_shell_C = std::numeric_limits<double>::quiet_NaN();
    f.temperature_limbs_C = std::numeric_limits<double>::quiet_NaN();
    f.temperature_shell_rate_K_s = 0.0;
    f.temperature_limbs_rate_K_s = 0.0;
    f.core_to_shell_W = 0.0;
    f.blood_to_shell_W = 0.0;
    f.core_to_limbs_W = 0.0;
    f.blood_to_limbs_W = 0.0;
    f.limbs = SkinBalance{};
    const double shell_C =
        animal->has_shell ? (std::isnan(nodes->shell_C) ? temperature_core_C : nodes->shell_C) : temperature_core_C;
    const double limbs_C =
        animal->has_limbs ? (std::isnan(nodes->limbs_C) ? temperature_core_C : nodes->limbs_C) : temperature_core_C;
    if (animal->has_shell)
        f.temperature_shell_C = shell_C;
    if (animal->has_limbs)
        f.temperature_limbs_C = limbs_C;
    // blood flow m_b c_b (W/K) for a flow per kg of body mass (g/(kg s)): m_b = flow W / 1000
    auto blood = [&](double flow_g_kg_s)
    { return flow_g_kg_s / 1000.0 * animal->standard_mass_kg * p.blood_specific_heat_J_kg_K; };
    const bool layered = animal->has_shell || animal->has_limbs || p.blood_flow_heating_g_kg_s > 0.0 ||
                         p.blood_flow_cooling_g_kg_s > 0.0;

    // ---- exposed skin: Eq. 6 solved for T_s (physics/skin_balance.h) ----
    SkinBalanceInputs skin_inputs =
        prepare_skin_balance(&p, &animal->options, &g, c, &air, temperature_core_C, f.water_potential_J_kg);
    // the limbs: appendage_area_fraction of the total area, taken from the exposed skin,
    // A_l = f_l (A_s + A_v); the torso keeps the share (A_s - A_l) / A_s of the radiation,
    // emission, convection, evaporation and core-to-skin conductance of the exposed skin, the
    // limbs A_l / A_s (the eyes stay with the torso). Their surface is at the limbs'
    // temperature (one node), as cylinders of appendage_diameter_m in the air.
    SkinBalanceInputs limb_inputs; // set and read only with limbs (not = {}: it would cost every evaluation)
    if (animal->has_limbs)
    {
        const double limb_area = p.appendage_area_fraction * g.total_area;
        const double limb_share = limb_area / g.exposed_area, torso_share = 1.0 - limb_share;
        limb_inputs = skin_inputs;
        auto scale = [](SkinBalanceInputs *in, double share, bool eyes)
        {
            AbsorbedRadiation &r = in->radiation;
            r.solar_direct *= share;
            r.solar_scattered *= share;
            r.solar_reflected *= share;
            r.longwave_sky *= share;
            r.longwave_ground *= share;
            r.total *= share;
            in->emission_factor *= share;
            in->exposed_area *= share;
            in->evaporation.wet_area *= share;
            if (!eyes)
                in->evaporation.eyes_area = 0.0;
            in->core_to_skin_conductance *= share;
        };
        scale(&skin_inputs, torso_share, true);
        scale(&limb_inputs, limb_share, false);
        // in water the submerged part of the limbs, f_sub A_l, exchanges heat with the water
        limb_inputs.submerged_area = skin_inputs.submerged_area * limb_area / g.total_area;
        skin_inputs.submerged_area -= limb_inputs.submerged_area;
        limb_inputs.water_length = p.appendage_diameter_m;
        limb_inputs.convection = prepare_limb_convection(&p, &animal->options, p.appendage_diameter_m, c, &air);
        // the limbs and the core: tissue conduction K_t and blood flow K_bl (heating while the
        // limbs are warmer than the core, cooling while they are cooler)
        limb_inputs.temperature_core_C = temperature_core_C;
        limb_inputs.core_to_skin_conductance = p.appendage_tissue_conductance_W_K;
        limb_inputs.blood_heating_W_K = blood(p.blood_flow_appendage_heating_g_kg_s);
        limb_inputs.blood_cooling_W_K = blood(p.blood_flow_appendage_cooling_g_kg_s);
    }
    // the inner node of the skin: the core, or the shell; with the shell the core-to-skin
    // conductance K_cs is split at the shell node (shell_position x, 0 core to 1 skin) into
    // K_csh = K_cs / x (core to shell) and K_shs = K_cs / (1 - x) (shell to skin), in series
    // K_cs again; blood flow goes to the outer node next to the core (the shell, else the skin)
    const double core_to_skin_conductance = skin_inputs.core_to_skin_conductance;
    if (animal->has_shell)
    {
        skin_inputs.temperature_core_C = shell_C;
        skin_inputs.core_to_skin_conductance = core_to_skin_conductance / (1.0 - p.shell_position);
    }
    else
    {
        skin_inputs.blood_heating_W_K = blood(p.blood_flow_heating_g_kg_s);
        skin_inputs.blood_cooling_W_K = blood(p.blood_flow_cooling_g_kg_s);
    }
    // the skin by medium (skin_regions = by_medium): at the water surface the submerged skin
    // A_w is a surface of its own with the share w = A_w / (A_w + A_s,air) of the conductance K
    // from the inner node (K_cs, or K_shs with the shell) and of the blood flow K_b, in balance
    // with the water only,
    //   w (K + K_b) (T_in - T_sw) + h_w A_w (T_w - T_sw) = 0,
    // and the skin in the air has the share 1 - w in Eq. 6 without the water term; with
    // water_light = attenuated the submerged skin also absorbs the sunlight under water (the
    // share submerged_solar_share of the solar terms). The skin temperature is their
    // area-weighted mean, T_s = (1 - w) T_sa + w T_sw.
    SkinBalanceInputs water_inputs; // set and read only by_medium (not = {}: it would cost every evaluation)
    const bool by_medium = animal->options.skin_regions == SkinRegions::by_medium && skin_inputs.in_water &&
                           skin_inputs.submerged_area > 0.0 && skin_inputs.exposed_area > 0.0;
    const double water_share =
        by_medium ? skin_inputs.submerged_area / (skin_inputs.submerged_area + skin_inputs.exposed_area) : 0.0;
    if (by_medium)
    {
        water_inputs = skin_inputs;
        water_inputs.radiation = AbsorbedRadiation{0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        if (skin_inputs.submerged_solar_share > 0.0)
        {
            AbsorbedRadiation &air_side = skin_inputs.radiation;
            AbsorbedRadiation &water_side = water_inputs.radiation;
            const double share = skin_inputs.submerged_solar_share;
            water_side.solar_direct = share * air_side.solar_direct;
            water_side.solar_scattered = share * air_side.solar_scattered;
            water_side.solar_reflected = share * air_side.solar_reflected;
            water_side.total = water_side.solar_direct + water_side.solar_scattered + water_side.solar_reflected;
            air_side.solar_direct -= water_side.solar_direct;
            air_side.solar_scattered -= water_side.solar_scattered;
            air_side.solar_reflected -= water_side.solar_reflected;
            air_side.total -= water_side.total;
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
    const double temperature_skin_air_C = f.skin.temperature_skin_C;
    double temperature_skin_water_C = std::numeric_limits<double>::quiet_NaN();
    if (by_medium)
    {
        const SkinBalance water = solve_skin_balance(&water_inputs);
        temperature_skin_water_C = water.temperature_skin_C;
        f.skin.temperature_skin_C =
            (1.0 - water_share) * temperature_skin_air_C + water_share * temperature_skin_water_C;
        f.skin.core_to_skin_W += water.core_to_skin_W;
        f.skin.blood_to_skin_W += water.blood_to_skin_W;
        if (skin_inputs.submerged_solar_share > 0.0)
        {
            // the radiation of the body: that of both skins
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
    // M(T_c, m) and the respiratory loss L V (rho_l - rho_a) (metabolism_respiration.h);
    // with the DEB model M = heat_ref c_T(T_c) and the oxygen demand oxygen_ref c_T(T_c)
    double oxygen_demand_W; // the oxygen consumed, as metabolic heat at 20.1 J/ml O2
    double respiratory_quotient = p.respiratory_quotient;
    f.temperature_correction = std::numeric_limits<double>::quiet_NaN();
    f.food_water_kg_s = 0.0;
    if (inputs->budget && inputs->carried)
    {
        // the mother of a viviparous embryo: her allometric metabolism (BodyInputs)
        f.temperature_correction = temperature_correction(inputs->budget, temperature_core_C);
        f.metabolism_W = animal->options.metabolism == Metabolism::none
                             ? 0.0
                             : metabolic_heat(&p, temperature_core_C, f.body_mass_g);
        oxygen_demand_W = f.metabolism_W;
    }
    else if (inputs->budget)
    {
        f.temperature_correction = temperature_correction(inputs->budget, temperature_core_C);
        f.food_water_kg_s = inputs->water_reference_kg_s * f.temperature_correction;
        const bool on = animal->options.metabolism == Metabolism::deb;
        f.metabolism_W = on ? inputs->heat_reference_W * f.temperature_correction : 0.0;
        oxygen_demand_W = on ? inputs->oxygen_reference_W * f.temperature_correction : 0.0;
        respiratory_quotient = inputs->respiratory_quotient;
    }
    else
    {
        f.metabolism_W = animal->options.metabolism == Metabolism::allometric
                             ? metabolic_heat(&p, temperature_core_C, f.body_mass_g)
                             : 0.0;
        oxygen_demand_W = f.metabolism_W;
    }
    const Respiration breathing = respiration(&p, oxygen_demand_W, respiratory_quotient, temperature_core_C, c, &air);
    f.respiration_W = breathing.heat_W;
    // ventral conduction from the substrate: K_vc (T_v - T_c)
    const double substrate_conductance = substrate_conductance_at(animal, c, &g);
    f.substrate_to_core_W = substrate_conductance * (c->temperature_substrate_C - temperature_core_C);
    const double heat_capacity = body_mass_kg * p.specific_heat_J_kg_K; // m c_p (Tracy: W c_p)
    if (!layered)
    {
        // dorsal conduction to the skin: K_cs (T_c - T_s)
        f.core_to_skin_W = g.core_to_skin_conductance * (temperature_core_C - f.temperature_skin_C);
        // Eq. 7, printed (p. 298) as K_vc (T_v - T_c) + M(T_c, W) = K_cs (T_c - T_s)
        // + L V (rho_l - rho_a) + W c_p dT_c/dt; here solved for the storage term, with the
        // current mass m for W (animal.h):
        //   m c_p dT_c/dt = K_vc (T_v - T_c) + M - K_cs (T_c - T_s) - L V (rho_l - rho_a)
        f.temperature_core_rate_K_s =
            (f.substrate_to_core_W + f.metabolism_W - f.core_to_skin_W - f.respiration_W) / heat_capacity;
        f.temperature_body_rate_K_s = f.temperature_core_rate_K_s;
    }
    else
    {
        // the nodes of Tracy (1982), Figs. 4 and 6: each stores heat, m_i c_i dT_i/dt (Eq. 8,
        // as printed: q_st = m_l c_l dt/dtau), the sum of the flows into it; blood carries
        // q_b(1,2) = m_b c_b (t_1 - t_2) (Eq. 9, as printed). Each node has the specific heat of
        // the body and its part of the body mass: the shell f_sh m, the limbs f_l m, the core
        // the rest.
        //   shell: f_sh m c_p dT_sh/dt = (K_csh + K_b) (T_c - T_sh) - K_shs (T_sh - T_s)
        //   limbs: f_l m c_p dT_l/dt = (K_t + K_bl) (T_c - T_l) + Q_abs,l - eps sigma F A_l T_l^4
        //            - h_c,l A_l (T_l - T_a) - L h_D,l A_l (rho_l - rho_a) (+ h_w A_w,l (T_w - T_l))
        //   core:  (1 - f_sh - f_l) m c_p dT_c/dt = K_vc (T_v - T_c) + M - (heat to the shell, or
        //            to the skin) - (K_t + K_bl) (T_c - T_l) - L V (rho_l - rho_a)
        // without a shell the core's heat to the skin is (K_cs + K_b) (T_c - T_s), with K_b of
        // heating or cooling by the sign of T_s - T_c
        double core_out_W;
        f.core_to_skin_W = f.skin.core_to_skin_W; // from the inner node (core or shell) into the skin
        if (animal->has_shell)
        {
            const double blood_shell =
                blood(shell_C > temperature_core_C ? p.blood_flow_heating_g_kg_s : p.blood_flow_cooling_g_kg_s);
            f.blood_to_shell_W = blood_shell * (temperature_core_C - shell_C);
            f.core_to_shell_W =
                core_to_skin_conductance / p.shell_position * (temperature_core_C - shell_C) + f.blood_to_shell_W;
            f.temperature_shell_rate_K_s =
                (f.core_to_shell_W - f.skin.core_to_skin_W) / (p.shell_mass_fraction * heat_capacity);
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
            const double limbs_net = f.limbs.radiation_absorbed_W + f.limbs.core_to_skin_W + f.limbs.water_to_skin_W -
                                     f.limbs.longwave_emitted_W - f.limbs.convection_W - f.limbs.evaporation_W;
            f.temperature_limbs_rate_K_s = limbs_net / (p.appendage_mass_fraction * heat_capacity);
        }
        const double core_fraction = 1.0 - (animal->has_shell ? p.shell_mass_fraction : 0.0) -
                                     (animal->has_limbs ? p.appendage_mass_fraction : 0.0);
        f.temperature_core_rate_K_s =
            (f.substrate_to_core_W + f.metabolism_W - core_out_W - f.core_to_limbs_W - f.respiration_W) /
            (core_fraction * heat_capacity);
        // the whole body: the sum of the storage of its nodes, sum_i m_i c_p dT_i/dt = m c_p dT/dt
        // with T its mass-weighted mean temperature, is the heat it gains from the environment
        // (the internal flows cancel): the substrate, metabolism and respiration, the skin of the
        // torso (minus the heat its inner node gives it) and the limbs' surface
        const double limbs_external = animal->has_limbs ? f.limbs.radiation_absorbed_W + f.limbs.water_to_skin_W -
                                                             f.limbs.longwave_emitted_W - f.limbs.convection_W -
                                                             f.limbs.evaporation_W
                                                       : 0.0;
        f.temperature_body_rate_K_s =
            (f.substrate_to_core_W + f.metabolism_W - f.skin.core_to_skin_W + limbs_external - f.respiration_W) /
            heat_capacity;
    }

    // ---- water, Eq. 1 ----
    f.evaporation_kg_s = f.skin.evaporation_kg_s + f.limbs.evaporation_kg_s; // m_a, Eq. 3 (torso and limbs)
    f.eyes_kg_s = f.skin.eyes_kg_s;
    f.respiration_kg_s = breathing.water_kg_s; // m_o
    // m_s, Eq. 2 and Appendix I (soil_water_uptake.h)
    const SoilUptake soil = soil_water_uptake(&p, &animal->options, &g, c, time_since_contact_s, f.water_potential_J_kg,
                                              temperature_core_C);
    f.uptake_kg_s = soil.uptake_kg_s;
    f.uptake_equilibrium_kg_s = soil.uptake_equilibrium_kg_s;
    f.soil_conductivity_kg_s_m3 = soil.soil_conductivity_kg_s_m3;
    f.soil_diffusivity_m2_s = soil.soil_diffusivity_m2_s;
    // m_d = a r W min(1, (1 - theta) / 0.01) while drinking (physiology/drinking.h)
    f.drinking_kg_s =
        inputs->drinking ? drinking_kg_s(&p, c->drinking_water_available, f.hydration, animal->standard_mass_kg) : 0.0;
    // the net gain before urination: m_s - m_a - m_eyes - m_o (m_s with the food water of the
    // DEB model and the water drunk)
    const double net_gain =
        f.uptake_kg_s + f.food_water_kg_s - f.evaporation_kg_s - f.eyes_kg_s - f.respiration_kg_s + f.drinking_kg_s;
    // no urination until fully hydrated and uptake exceeds losses (Tracy):
    //   m_u = max(0, m_s - m_a - m_o) when theta >= 1, else 0
    f.urination_kg_s = (p.urination && f.hydration >= 1.0 && net_gain > 0.0) ? net_gain : 0.0;
    // Eq. 1, printed (p. 294) as m_s = m_a + m_u + m_o + m_st; here solved for the storage,
    // the change of body mass (animal.h):
    //   m_st = dm/dt = m_s - m_a - m_u - m_o (+ m_d)
    f.storage_kg_s = net_gain - f.urination_kg_s;

    // ---- time constant (output only) ----
    //   tau = m c_p / [K_vc + (1/K_cs + 1/G_s)^-1],
    //   G_s = 4 epsilon sigma F A_s T_s^3 + h_c A_s + d(q_evap)/dT_s (+ h_w A_w in water),
    // the conductance from the core to the environment linearised at T_s (the radiation and
    // convection terms only over the part of the skin in air)
    f.time_constant_s = std::numeric_limits<double>::quiet_NaN();
    if (!with_time_constant)
        return f;
    const double ts = temperature_skin_air_C;
    const double radiative = 4.0 * p.longwave_emissivity * stefan_boltzmann_constant * p.view_factor * g.exposed_area *
                             std::pow(celsius_to_kelvin(ts), 3);
    const double convective = f.skin.convection.heat_transfer_coefficient * g.exposed_area;
    // d(q_evap)/dT_s by a forward difference of 0.01 C
    const double step = 0.01;
    const double evaporative =
        (evaluate_skin_balance(&skin_inputs, ts + step).evaporation_W - f.skin.evaporation_W) / step;
    const double to_water =
        skin_inputs.in_water
            ? water_heat_transfer_coefficient(skin_inputs.water_properties, skin_inputs.water_length, ts,
                                              skin_inputs.temperature_water_C, skin_inputs.water_speed_m_s) *
                  skin_inputs.submerged_area
            : 0.0;
    const double skin_to_air =
        (skin_inputs.in_water || animal->has_limbs ? skin_inputs.exposed_area / g.exposed_area : 1.0) *
            (radiative + convective) +
        std::max(evaporative, 0.0) + to_water;
    // with the skin by medium, the submerged skin is a second path: w K (or the inner
    // conductance below) and h_w A_w in series, in parallel with the skin in the air
    auto water_path = [&](double inner_W_K)
    {
        if (!by_medium)
            return 0.0;
        const double to_water_skin =
            water_heat_transfer_coefficient(water_inputs.water_properties, water_inputs.water_length,
                                            temperature_skin_water_C, water_inputs.temperature_water_C,
                                            water_inputs.water_speed_m_s) *
            water_inputs.submerged_area;
        return 1.0 / (1.0 / (water_share * inner_W_K) + 1.0 / to_water_skin);
    };
    const double air_share = 1.0 - water_share;
    if (!layered)
    {
        const double core_to_air =
            (by_medium ? 1.0 / (1.0 / (air_share * g.core_to_skin_conductance) + 1.0 / skin_to_air) +
                             water_path(g.core_to_skin_conductance)
                       : 1.0 / (1.0 / g.core_to_skin_conductance + 1.0 / skin_to_air)) +
            substrate_conductance;
        f.time_constant_s = heat_capacity / core_to_air;
        return f;
    }
    // with nodes, the time constant of the whole body as one: its heat capacity over the
    // conductance from the core to the environment through the torso (core to shell, shell
    // to skin and skin to the air in series, with the blood flow of the moment) and the
    // limbs (core to limbs and limbs to the air in series), and to the substrate
    double inner = 0.0; // core to the skin (W/K), the whole torso's (before the share by medium)
    if (animal->has_shell)
    {
        const double blood_shell =
            blood(shell_C > temperature_core_C ? p.blood_flow_heating_g_kg_s : p.blood_flow_cooling_g_kg_s);
        inner = 1.0 / (1.0 / (core_to_skin_conductance / p.shell_position + blood_shell) +
                       1.0 / (core_to_skin_conductance / (1.0 - p.shell_position)));
    }
    else
    {
        inner = core_to_skin_conductance +
                blood(ts > temperature_core_C ? p.blood_flow_heating_g_kg_s : p.blood_flow_cooling_g_kg_s);
    }
    double core_to_air = (by_medium ? 1.0 / (1.0 / (air_share * inner) + 1.0 / skin_to_air) + water_path(inner)
                                    : 1.0 / (1.0 / inner + 1.0 / skin_to_air)) +
                         substrate_conductance;
    if (animal->has_limbs)
    {
        const double tl = limbs_C;
        const double limb_radiative = 4.0 * p.longwave_emissivity * stefan_boltzmann_constant * p.view_factor *
                                      limb_inputs.exposed_area * std::pow(celsius_to_kelvin(tl), 3);
        const double limb_convective = f.limbs.convection.heat_transfer_coefficient * limb_inputs.exposed_area;
        const double limb_evaporative =
            (evaluate_skin_balance(&limb_inputs, tl + step).evaporation_W - f.limbs.evaporation_W) / step;
        const double limb_water =
            limb_inputs.in_water
                ? water_heat_transfer_coefficient(limb_inputs.water_properties, limb_inputs.water_length, tl,
                                                  limb_inputs.temperature_water_C, limb_inputs.water_speed_m_s) *
                      limb_inputs.submerged_area
                : 0.0;
        const double limb_to_air = limb_radiative + limb_convective + std::max(limb_evaporative, 0.0) + limb_water;
        const double core_to_limbs =
            limb_inputs.core_to_skin_conductance +
            (tl > temperature_core_C ? limb_inputs.blood_heating_W_K : limb_inputs.blood_cooling_W_K);
        if (core_to_limbs > 0.0 && limb_to_air > 0.0)
            core_to_air += 1.0 / (1.0 / core_to_limbs + 1.0 / limb_to_air);
    }
    f.time_constant_s = heat_capacity / core_to_air;
    return f;
}

Fluxes fluxes_nodes_steady(const Animal *animal, const BodyInputs *inputs, const Conditions *c,
                           double time_since_contact_s, double temperature_core_C, double body_mass_kg,
                           const Posture *posture, bool with_time_constant)
{
    BodyNodes nodes = {};
    // the bracket of the node temperatures: 40 C around the core, air, substrate and water
    const double water = std::isnan(c->temperature_water_C) ? temperature_core_C : c->temperature_water_C;
    const double lower = std::min({temperature_core_C, c->temperature_air_C, c->temperature_substrate_C, water}) - 40.0;
    const double upper = std::max({temperature_core_C, c->temperature_air_C, c->temperature_substrate_C, water}) + 40.0;
    // each trial temperature of a node solves the skin balance from the T_s of the previous trial
    SkinGuess skin = {};
    auto node_rate = [&](BodyNodes trial, double Fluxes::*rate)
    {
        const Fluxes f = fluxes(animal, inputs, c, time_since_contact_s, temperature_core_C, body_mass_kg, posture,
                                false, &skin, &trial);
        skin = guess_from(&f.skin);
        return f.*rate;
    };
    // the limbs depend on the core only: dT_l/dt = 0 for this T_c, searched from T_c
    if (animal->has_limbs)
    {
        auto limbs_rate = [&](double limbs)
        {
            BodyNodes trial = nodes;
            trial.limbs_C = limbs;
            return node_rate(trial, &Fluxes::temperature_limbs_rate_K_s);
        };
        nodes.limbs_C = find_root_secant(limbs_rate, temperature_core_C, std::numeric_limits<double>::quiet_NaN(), 1.0,
                                         lower, upper, 1e-8);
    }
    // the shell: dT_sh/dt = 0, with the skin solved at each trial shell temperature
    if (animal->has_shell)
    {
        auto shell_rate = [&](double shell)
        {
            BodyNodes trial = nodes;
            trial.shell_C = shell;
            return node_rate(trial, &Fluxes::temperature_shell_rate_K_s);
        };
        nodes.shell_C = find_root_secant(shell_rate, temperature_core_C, std::numeric_limits<double>::quiet_NaN(), 1.0,
                                         lower, upper, 1e-8);
    }
    return fluxes(animal, inputs, c, time_since_contact_s, temperature_core_C, body_mass_kg, posture,
                  with_time_constant, &skin, &nodes);
}

void derivatives(const Animal *animal, const BodyInputs *inputs, const StateLayout *layout, const Conditions *c,
                 double time_since_contact_s, const double *state, const Posture *posture, double *rates,
                 SkinGuess *skin_guess)
{
    const BodyNodes nodes = nodes_in(animal, layout, state);
    const Fluxes f = fluxes(animal, inputs, c, time_since_contact_s, state[layout->temperature_core],
                            state[layout->body_mass], posture, false, skin_guess, &nodes);
    *skin_guess = guess_from(&f.skin);
    // d/dt of the state: dT_c/dt (Eq. 7), dm/dt = m_st (Eq. 1), and every water pathway
    // (and with the DEB model d tau / dt = c_T, in physiological days per second)
    std::fill(rates, rates + layout->size, 0.0);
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

Fluxes steady_state(const Animal *animal, const BodyInputs *inputs, const Conditions *c, double hydration,
                    double time_since_contact_s, const Posture *posture, double temperature_core_guess_C)
{
    const double mass = hydration * animal->standard_mass_kg;
    // the T_c at which Eq. 7 gives dT_c/dt = 0 (with a shell or limbs, those at their own
    // steady state for each trial T_c), searched by secant steps from the guess, or from the
    // air temperature, within 40 C of the air temperature and the guess (wider if needed);
    // each trial solves the skin balance from the T_s of the previous one
    const bool nodes = animal->has_shell || animal->has_limbs;
    SkinGuess skin = {};
    auto rate = [&](double core)
    {
        const Fluxes f = nodes
                             ? fluxes_nodes_steady(animal, inputs, c, time_since_contact_s, core, mass, posture, false)
                             : fluxes(animal, inputs, c, time_since_contact_s, core, mass, posture, false, &skin);
        skin = guess_from(&f.skin);
        return f.temperature_core_rate_K_s;
    };
    const double guess = std::isfinite(temperature_core_guess_C) ? temperature_core_guess_C : c->temperature_air_C;
    const double core = find_root_secant(rate, guess, std::numeric_limits<double>::quiet_NaN(), 1.0,
                                         std::min(guess, c->temperature_air_C) - 40.0,
                                         std::max(guess, c->temperature_air_C) + 40.0, 1e-8);
    return nodes ? fluxes_nodes_steady(animal, inputs, c, time_since_contact_s, core, mass, posture)
                 : fluxes(animal, inputs, c, time_since_contact_s, core, mass, posture, true, &skin);
}

double core_from_skin(const Animal *animal, const Conditions *c, double temperature_skin_C, double hydration,
                      const Posture *posture)
{
    const Parameters &p = *parameters_in(animal, posture);
    const BodyGeometry &g = *geometry(animal, posture);
    const double mass_g = hydration * animal->standard_mass_kg / kilograms_per_gram;
    const AirState air = air_state(c->temperature_air_C, c->humidity_air_percent, c->pressure_Pa);
    // Eq. 7 at steady state with T_s given, solved for T_c:
    //   K_vc (T_v - T_c) + M(T_c) - K_cs (T_c - T_s) - L V (rho_l - rho_a) = 0
    auto balance = [&](double core) {
        const double metabolism =
            animal->options.metabolism == Metabolism::none ? 0.0 : metabolic_heat(&p, core, mass_g);
        const double substrate_conductance = substrate_conductance_at(animal, c, &g);
        return substrate_conductance * (c->temperature_substrate_C - core) + metabolism -
               g.core_to_skin_conductance * (core - temperature_skin_C) -
               respiration(&p, metabolism, p.respiratory_quotient, core, c, &air).heat_W;
    };
    return find_root(balance, temperature_skin_C - 20.0, temperature_skin_C + 20.0, 1e-10);
}

} // namespace ectophys
