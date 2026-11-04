// The coupled water and energy model of Tracy (1976), for any of the body shapes of
// body/geometry.h.
//
// State (integrated in time):
//   core temperature T_c (C)
//   body mass m (kg); the hydration level is theta = m / W, W the standard mass
//   cumulative water exchanged by each pathway (kg)
//
// Core energy balance, Tracy Eq. 7, as printed (p. 298):
//   1/2 J [2 pi A_v A_c / (A_c - A_v)]^(1/2) k_t (T_v - T_c) + M(T_c, W)
//     = J [2 pi A_c A_s / (A_s - A_c)]^(1/2) k_t (T_c - T_s) + L V (rho_l - rho_a)
//       + [W c_p (dT_c/dt)]
// evaluated (animal.cpp) solved for the storage term:
//   m c_p dT_c/dt = K_vc (T_v - T_c) + M(T_c, m) - K_cs (T_c - T_s) - L V (rho_l - rho_a)
// with T_s from the energy balance of the exposed skin, Eq. 6 (solved at every
// evaluation, physics/skin_balance.h). Differences from the printed form: the heat
// capacity uses the current body mass m, not the standard mass W; K_cs and K_vc can also
// be those of uniform_heat_generation (physics/conduction.h); Tracy gives no formulation
// of M and L V (rho_l - rho_a) (he neglects both): the metabolism is that of Andrews and
// Pough (1985) and the respiration that of NicheMapR's ectotherm model
// (physiology/metabolism_respiration.h); c_p, which Tracy does not give, is that of
// NicheMapR's ectotherm model.
//
// With thermal_layers = core_shell the body has a shell, a node with a heat capacity of its
// own between the core and the skin, and with appendages = limbs a node for the limbs
// (Tracy 1982, Figs. 4 and 6; animal.cpp); blood flow carries heat from the core to the
// shell (or to the skin) and to the limbs (Tracy 1982, Eq. 9).
//
// Water balance, Tracy Eq. 1, as printed (p. 294):
//   m_s = m_a + m_u + m_o + m_st
// and the storage, Eq. 4 (p. 295):
//   m_st = W (d theta_frog / d Psi_frog) (d Psi_frog / dt)
// evaluated with Eq. 1 solved for the storage, integrated as the change of body mass:
//   dm/dt = m_st = m_s - m_a - m_u - m_o (+ m_d)
// so Eq. 4 is not needed: the hydration theta = m / W, and the water potential from it
// (Eq. 19), follow from the integrated mass. m_o includes respiratory and ocular water
// loss. With the DEB model m_s also includes the water of food and metabolism less that
// of faeces and urine, and while the animal drinks (drinking = "rate",
// physiology/drinking.h) the water it drinks, m_d.

#ifndef ECTOPHYS_CORE_ANIMAL_H
#define ECTOPHYS_CORE_ANIMAL_H

#include "types.h"

#include <math.h>
#include <vector>

#include "../body/geometry.h"
#include "options.h"
#include "../deb/energy_budget.h"
#include "../io/environment.h"
#include "../io/parameters.h"
#include "../physics/skin_balance.h"

// The temperatures of the nodes of the body other than the core (Tracy 1982, Figs. 4 and
// 6): the shell (thermal_layers = core_shell) and the limbs (appendages = limbs). NaN: not
// known, taken at the core temperature (a body of uniform temperature).
struct BodyNodes
{
    f64 shell_C;
    f64 limbs_C;
};

// the nodes not given: at the core temperature
const BodyNodes no_body_nodes = {NAN, NAN};

// Everything the model computes at one moment; the output columns are these quantities
// (water in g/min instead of kg/s).
struct Fluxes
{
    f64 temperature_core_C;        // T_c
    f64 temperature_skin_C;        // T_s
    f64 body_mass_g;               // m
    f64 hydration;                 // theta = m / W
    f64 water_potential_J_kg;      // Psi
    SkinBalance skin;              // the terms of Eq. 6, h_c, h_D, Q_abs components
    f64 metabolism_W;              // M
    f64 respiration_W;             // L V (rho_l - rho_a)
    f64 substrate_to_core_W;       // K_vc (T_v - T_c), Eq. 7 ventral conduction
    f64 core_to_skin_W;            // K_cs (T_c - T_s), Eq. 7 dorsal conduction
    f64 temperature_core_rate_K_s; // dT_c/dt
    // the rate of the mean temperature of the body, all the heat it gains from the
    // environment over its whole heat capacity (dT_c/dt for a body of one node)
    f64 temperature_body_rate_K_s;
    f64 evaporation_kg_s;          // m_a (skin)
    f64 eyes_kg_s;                 // eyes
    f64 respiration_kg_s;          // m_o (respiratory)
    f64 uptake_kg_s;               // m_s
    f64 food_water_kg_s;           // DEB: food and metabolic water less that of faeces and urine (0 without)
    f64 drinking_kg_s;             // m_d, the water drunk (0 when not drinking)
    f64 uptake_equilibrium_kg_s;   // m_eq
    f64 soil_conductivity_kg_s_m3; // k_soil used
    f64 soil_diffusivity_m2_s;     // D used
    f64 urination_kg_s;            // m_u
    f64 storage_kg_s;              // m_st = dm/dt
    f64 time_constant_s;           // tau = m c_p / (core-to-environment conductance), NaN if skipped
    f64 temperature_correction;    // c_T(T_c) of the DEB model, NaN without it
    // the other nodes (NaN, or 0 for the heat flows, when the body has none)
    f64 temperature_shell_C;        // T_sh (core_shell)
    f64 temperature_shell_rate_K_s; // dT_sh/dt
    f64 core_to_shell_W;            // (K_csh + K_b) (T_c - T_sh), tissue and blood
    f64 blood_to_shell_W;           // K_b (T_c - T_sh) or, without a shell, K_b (T_c - T_s): the blood's part
    f64 temperature_limbs_C;        // T_l (limbs)
    f64 temperature_limbs_rate_K_s; // dT_l/dt
    f64 core_to_limbs_W;            // (K_t + K_bl) (T_c - T_l)
    f64 blood_to_limbs_W;           // K_bl (T_c - T_l)
    SkinBalance limbs;              // the energy balance of the limbs' surface, at T_l
};

// The animal: what its parameters fix, computed once when it is made, and the geometry
// again when its standard mass changes (with the energy budget). Plain data; the functions
// below work on it. Several animals (the stages of a life cycle) are several of these.
struct Animal
{
    Parameters parameters;
    ModelOptions options;    // the formulations chosen by the text parameters
    Posture default_posture; // the posture of the parameters
    // per body state (options.body_states): the parameters, with the physiological values
    // of the state (solar_absorptivity, skin_resistance_s_m, skin_wet_fraction), and the
    // geometry in each orientation (one vector, state by state)
    std::vector<Parameters> state_parameters;
    std::vector<BodyGeometry> geometries; // [state * Orientation_count + orientation]
    f64 standard_mass_kg;                 // W
    bool has_shell;                       // thermal_layers = core_shell
    bool has_limbs;                       // appendages = limbs
};

static Animal make_animal(const Parameters *parameters, f64 standard_mass_g);
// a new standard mass (the energy budget grows the body): the geometry of every posture
static void set_standard_mass(Animal *animal, f64 standard_mass_g);
// the body geometry, and the parameters, in a posture
static const BodyGeometry *geometry(const Animal *animal, const Posture *posture);
static const Parameters *parameters_in(const Animal *animal, const Posture *posture);
// the posture of an animal closest to one of another animal (of a life cycle): the same
// orientation, and the body state of the same name, or its usual one
static Posture posture_like(const Animal *animal, const Posture *posture, const Animal *other);

// What the body brings to an evaluation besides its temperature and mass, which a run
// changes from hour to hour.
// The DEB model (deb): the metabolic heat and oxygen consumption are those of the energy
// budget at T_ref, multiplied at each core temperature by its c_T:
//   M = heat_ref c_T(T_c);  the respiration supplies O2 = oxygen_ref c_T(T_c)
// (oxygen as the equivalent metabolic heat, 20.1 J/ml O2, which respiration() uses); the
// water gained with food and metabolism, less that lost with faeces and urine,
// water_ref c_T(T_c) (kg/s), enters Eq. 1; the respiration exhales the CO2 of the budget
// (its respiratory quotient, mol CO2 / mol O2).
// Drinking (drinking = "rate"): whether the animal drinks in the coming hour (it is
// thirsty, physiology/drinking.h).
struct BodyInputs
{
    const EnergyBudget *budget; // none: the metabolism of the parameters
    f64 heat_reference_W;
    f64 oxygen_reference_W;
    f64 water_reference_kg_s;
    f64 respiratory_quotient;
    bool drinking;
    // the body is the mother of a viviparous embryo (energy_budget.h, carried_by_mother()): her
    // allometric metabolism (none with metabolism = none), not that of the embryo's budget, and
    // no water of its food or metabolism; c_T is still that of the budget
    bool carried;
};

// no energy budget, not drinking, a respiratory quotient of 0.8
static BodyInputs default_body_inputs()
{
    BodyInputs inputs = {};
    inputs.respiratory_quotient = 0.8;
    return inputs;
}

// Where each state is in the vector of the integration (-1: not in this run). Every run
// has the core temperature T_c (C), the body mass m (kg; the hydration level is
// theta = m / W) and the water exchanged by each pathway since the start (kg); with the
// energy budget the physiological time since its last update, d tau / dt = c_T(T_c) (days
// at T_ref per day); drinking at a rate, the water drunk (kg); with a shell or limbs (in
// any stage), their temperatures (C).
struct StateLayout
{
    s64 temperature_core, body_mass;
    s64 evaporation, eyes, respiration, uptake, urination; // totals
    s64 deb_time, drinking, shell, limbs;
    u64 size;
};
static StateLayout state_layout(bool energy_budget, bool drinking_at_rate, bool shell, bool limbs);
// the temperatures of the shell and the limbs in a state, for an animal that has them
static BodyNodes nodes_in(const Animal *animal, const StateLayout *layout, const f64 *state);

// Everything at one moment.
// with_time_constant = false skips the time constant (not needed to integrate)
// skin_guess: where to start solving Eq. 6 for T_s (physics/skin_balance.h; none: from
// the inner node)
// nodes: the temperatures of the shell and limbs, when the body has them (NaN: at T_c)
static Fluxes fluxes(const Animal *animal, const BodyInputs *inputs, const Conditions *conditions,
                     f64 time_since_contact_s, f64 temperature_core_C, f64 body_mass_kg, const Posture *posture,
                     bool with_time_constant, const SkinGuess *skin_guess, const BodyNodes *nodes);
// The same with the shell and the limbs at their steady state for this core temperature.
static Fluxes fluxes_nodes_steady(const Animal *animal, const BodyInputs *inputs, const Conditions *conditions,
                                  f64 time_since_contact_s, f64 temperature_core_C, f64 body_mass_kg,
                                  const Posture *posture, bool with_time_constant);
// The rates of every state of the layout (the right-hand side of the integration), from the
// state and into the rates, each of layout.size values. skin_guess: on entry where to start
// solving Eq. 6, on return the T_s found (and the slope there), for the next evaluation.
static void derivatives(const Animal *animal, const BodyInputs *inputs, const StateLayout *layout,
                        const Conditions *conditions, f64 time_since_contact_s, const f64 *state,
                        const Posture *posture, f64 *rates, SkinGuess *skin_guess);

// T_c at which dT_c/dt = 0 for fixed hydration (Tracy's steady-state predictions),
// searched from a guess (NaN: the air temperature), for example the T_c of the moment.
// The soil uptake is evaluated at the given time since contact (infinite = equilibrium).
static Fluxes steady_state(const Animal *animal, const BodyInputs *inputs, const Conditions *conditions, f64 hydration,
                           f64 time_since_contact_s, const Posture *posture, f64 temperature_core_guess_C);
// T_c from Eq. 7 at steady state with a given (measured) skin temperature
// (Tracy's Table 3 "dissection" of the core balance).
static f64 core_from_skin(const Animal *animal, const Conditions *conditions, f64 temperature_skin_C, f64 hydration,
                          const Posture *posture);

#endif
