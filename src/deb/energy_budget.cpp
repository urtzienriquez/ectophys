#include "energy_budget.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <assert.h>
#include <string.h>

#include "../base/arena.h"
#include "../numerics/ode_solver.h"
#include "../numerics/root_finding.h"
#include "../physics/constants.h"

enum DebVariable : u32
{
    DebVariable_reserve,
    DebVariable_length,
    DebVariable_maturity,
    DebVariable_reproduction,
    DebVariable_ageing,
    DebVariable_hazard,
    DebVariable_survival,
    DebVariable_batch,
    DebVariable_count
};
enum DebPower : u32
{
    DebPower_mobilisation,
    DebPower_somatic,
    DebPower_maturity_maintenance,
    DebPower_growth,
    DebPower_allocation,
    DebPower_count
};

// the start states are integrated without the batch buffer (empty there)
const u32 integrated_variable_count = DebVariable_batch;
struct StateWithBatch
{
    f64 y[DebVariable_count];
};
static StateWithBatch state_with_batch(const f64 *integrated)
{
    StateWithBatch result = {};
    memcpy(result.y, integrated, integrated_variable_count * sizeof(f64));
    return result;
}

// physiological days; the fastest rate, v / L, is of the order of days even for a hatchling
const f64 max_step_d = 1.0 / 24.0;

static void check_positive(f64 value, const char *name)
{
    if (!(value > 0.0))
    {
        fail("%s must be positive", name);
    }
}

static void check_fraction(f64 value, const char *name)
{
    if (!(value > 0.0 && value < 1.0))
    {
        fail("%s must be between 0 and 1", name);
    }
}

// DEB covariation rules (Kooijman 2010, section 8.2), zoom factor z: {p_Am}, {p_Xm} times z;
// maturity levels times z^3; a given E_0 times z^4; intensive parameters unchanged
static Parameters zoomed(const Parameters *given)
{
    if (given->deb_zoom == 1.0)
    {
        return *given;
    }
    if (!(given->deb_zoom > 0.0) || !isfinite(given->deb_zoom))
    {
        fail("deb_zoom must be positive");
        return {};
    }
    Parameters pars = *given;
    const f64 z = given->deb_zoom, z3 = z * z * z;
    pars.deb_p_Am *= z;
    pars.deb_p_Xm *= z;
    pars.deb_E_Hb *= z3;
    pars.deb_E_Hj *= z3;
    pars.deb_E_Hc *= z3;
    pars.deb_E_Hp *= z3;
    pars.deb_E_0 *= z3 * z;
    pars.deb_young_birth_maturity_J *= z3;
    return pars;
}

struct DebRates
{
    f64 d[DebVariable_count];
    f64 power[DebPower_count];
    bool buffer_exhausted; // the batch drew the buffer's gain alone
};

static Allocation allocation(const EnergyBudget *budget, f64 maturity_J, f64 temperature_C)
{
    const Parameters *pars = &budget->parameters;
    if (budget->model == DebModel_std || maturity_J < pars->deb_E_Hb || maturity_J >= pars->deb_E_Hj)
    {
        return budget->standard;
    }
    // romoli, from birth (Gosner 25) to the end of the climax (46)
    Allocation allocation_rule = budget->standard;
    allocation_rule.climax = maturity_J >= pars->deb_E_Hc;
    if (pars->deb_b_N != 0.0)
    {
        // Romoli et al. 2025, Eq. 6: kappa(T) = 1 / (1 + (1 - kappa) / kappa exp(-b_N (T_ref - T) / T_ref))
        const f64 t = celsius_to_kelvin(temperature_C);
        allocation_rule.kappa = 1.0 / (1.0 + (1.0 - pars->deb_kap) / pars->deb_kap *
                                                 exp(-pars->deb_b_N * (pars->deb_T_ref - t) / pars->deb_T_ref));
        allocation_rule.investment_ratio = pars->deb_E_G / (allocation_rule.kappa * budget->reserve_density_max);
        allocation_rule.length_max_cm = allocation_rule.kappa * pars->deb_p_Am / pars->deb_p_M;
    }
    return allocation_rule;
}

static DebRates deb_derivatives(const EnergyBudget *budget, const f64 *y, f64 assimilation_J_d, DebStage stage,
                                f64 correction, const Allocation *allocation_rule, const BatchFilling *filling)
{
    const Parameters *pars = &budget->parameters;
    // an embryo does not heat itself: no {p_T} or L_T before birth (DEBtool's get_lb)
    const bool embryo = stage == DebStage_embryo;
    const f64 heating_J_cm2_d = embryo ? 0.0 : pars->deb_p_T; // {p_T}
    const f64 em = budget->reserve_density_max, g = allocation_rule->investment_ratio,
              lm = allocation_rule->length_max_cm, lt = embryo ? 0.0 : budget->length_heating_cm;
    const f64 v = pars->deb_v, kappa = allocation_rule->kappa;
    const f64 reserve = maximum(y[DebVariable_reserve], 0.0), length = maximum(y[DebVariable_length], 0.0);
    const f64 l2 = length * length, l3 = l2 * length;
    DebRates rates = {};
    // Eq. 2.12 times L^3 (energy_budget.h): p_C = L^2 E [E_m] v (g + (L + L_T) / L_m) / (E + g [E_m] L^3)
    const f64 denominator = reserve + g * em * l3;
    const f64 mobilisation_per_l2 = denominator > 0.0 ? reserve * em * v * (g + (length + lt) / lm) / denominator : 0.0;
    const f64 mobilisation = mobilisation_per_l2 * l2;
    // Eqs. 2.17, 2.19: p_S = [p_M] L^3 + {p_T} L^2;  p_J = k_J min(E_H, E_H^p)
    const f64 somatic = pars->deb_p_M * l3 + heating_J_cm2_d * l2;
    const bool adult = stage == DebStage_adult;
    const f64 maturity_maintenance = pars->deb_k_J * (adult ? pars->deb_E_Hp : maximum(y[DebVariable_maturity], 0.0));
    const f64 growth = kappa * mobilisation - somatic;
    const f64 allocation = (1.0 - kappa) * mobilisation - maturity_maintenance;
    rates.d[DebVariable_reserve] = assimilation_J_d - mobilisation;
    f64 from_buffer = 0.0, burnt = 0.0; // paid from E_R or by burning structure
    if (allocation_rule->climax)
    {
        // romoli climax (Romoli et al. Eqs. 1-4), p_G = kappa p_C - p_S:
        //   p_L = (E p_G / [E_G] + V p_C) / (E + [E_G] kappa_V V)
        //   dE/dt = -p_C + kappa_V [E_G] p_L,  dV/dt = p_G / [E_G] - p_L
        const f64 recycled =
            (reserve * growth / pars->deb_E_G + l3 * mobilisation) / (reserve + pars->deb_E_G * pars->deb_kap_V * l3);
        rates.d[DebVariable_reserve] += pars->deb_kap_V * pars->deb_E_G * recycled;
        rates.d[DebVariable_length] = length > 0.0 ? (growth / pars->deb_E_G - recycled) / (3.0 * l2) : 0.0;
        if (growth > 0.0)
        {
            rates.power[DebPower_growth] = growth;
        }
    }
    else if (growth >= 0.0)
    {
        // Eq. 2.21 as the kappa rule: dL/dt = (kappa p_C - p_S) / (3 [E_G] L^2)
        rates.d[DebVariable_length] =
            (kappa * mobilisation_per_l2 - pars->deb_p_M * length - heating_J_cm2_d) / (3.0 * pars->deb_E_G);
        rates.power[DebPower_growth] = growth;
    }
    else if (adult && (y[DebVariable_reproduction] > 0.0 || y[DebVariable_batch] > 0.0))
    {
        from_buffer = -growth;
    }
    else
    {
        burnt = -growth;
    }
    if (adult)
    {
        // deficits paid from the reproduction buffer, then from the batch buffer
        const bool buffer = y[DebVariable_reproduction] > 0.0, batch = y[DebVariable_batch] > 0.0;
        const DebVariable paying = buffer || !batch ? DebVariable_reproduction : DebVariable_batch;
        if (allocation < 0.0 && !buffer && !batch)
        {
            burnt -= allocation;
        }
        else if (allocation >= 0.0)
        {
            // dE_R/dt = kappa_R p_R; (1 - kappa_R) p_R is dissipated
            rates.d[DebVariable_reproduction] = pars->deb_kap_R * allocation;
        }
        f64 deficit = from_buffer + (allocation < 0.0 && (buffer || batch) ? -allocation : 0.0);
        // a buffer pays at most what it holds over the step; the rest of the deficit is burnt
        // from structure, as when it is empty
        if (filling->step_d > 0.0 && deficit > y[paying] / filling->step_d)
        {
            burnt += deficit - y[paying] / filling->step_d;
            deficit = y[paying] / filling->step_d;
        }
        rates.d[paying] -= deficit;
        if (filling->on)
        {
            const BatchInputs inputs = {kappa,
                                        em,
                                        v,
                                        g,
                                        pars->deb_p_M / pars->deb_E_G,
                                        pars->deb_k_J * pars->deb_E_Hp,
                                        length,
                                        y[DebVariable_reproduction],
                                        allocation,
                                        filling->season_fraction,
                                        filling->step_d};
            const BatchDraw draw = batch_draw(&budget->reproduction, &inputs);
            // the draw leaves the reproduction buffer at least empty over the step
            const f64 left_J =
                y[DebVariable_reproduction] + filling->step_d * (rates.d[DebVariable_reproduction] - draw.rate_J_d);
            const f64 draw_J_d = filling->step_d > 0.0 && left_J < 0.0
                                     ? maximum(draw.rate_J_d + left_J / filling->step_d, 0.0)
                                     : draw.rate_J_d;
            rates.d[DebVariable_reproduction] -= draw_J_d;
            rates.d[DebVariable_batch] += draw_J_d;
            rates.buffer_exhausted = draw.buffer_exhausted || draw_J_d < draw.rate_J_d;
        }
    }
    else
    {
        rates.d[DebVariable_maturity] = allocation; // negative: rejuvenation
    }
    if (burnt > 0.0 && length > 0.0)
    {
        // an adult can grow and burn structure in the same step
        rates.d[DebVariable_length] += -burnt / (budget->mass_balance.structure_energy_J_cm3 * 3.0 * l2);
    }
    // Eq. 6.2 in physiological time (energy_budget.h), r = 3 (dL/dt) / L
    if (stage >= DebStage_juvenile && length > 0.0)
    {
        const f64 c = maximum(correction, 1.0e-12);
        const f64 specific_growth = 3.0 * rates.d[DebVariable_length] / length;
        const f64 e = reserve / (em * l3);
        const f64 q = y[DebVariable_ageing], h = y[DebVariable_hazard];
        const f64 lm_ageing = budget->standard.length_max_cm;
        rates.d[DebVariable_ageing] =
            (q * (l3 / (lm_ageing * lm_ageing * lm_ageing)) * pars->deb_s_G + pars->deb_h_a * c * c) * e *
                (v / length - specific_growth) -
            specific_growth * q;
        rates.d[DebVariable_hazard] = q / c - specific_growth * h;
        rates.d[DebVariable_survival] = -h * y[DebVariable_survival] / c;
    }
    rates.power[DebPower_mobilisation] = mobilisation;
    rates.power[DebPower_somatic] = somatic;
    rates.power[DebPower_maturity_maintenance] = maturity_maintenance;
    rates.power[DebPower_allocation] = allocation;
    return rates;
}

// Mean p_A (J/d) over tau physiological days; updates the stomach.
static f64 assimilation_and_stomach(const EnergyBudget *budget, DebState *state, f64 tau, bool foraging, f64 food_f,
                                    f64 *eaten_J)
{
    const Parameters *pars = &budget->parameters;
    const f64 l2 = state->length_cm * state->length_cm;
    if (!pars->deb_gut)
    {
        // Eq. 2.3: p_A = {p_Am} f L^2
        const f64 assimilation = (foraging ? pars->deb_p_Am * food_f * l2 : 0.0);
        *eaten_J = assimilation / pars->deb_kap_X * tau;
        return assimilation;
    }
    // ingestion I, processing D, capacity [E_sm] L^3: the content changes at I - D until full
    // (eats only what is processed) or empty (processes what is eaten)
    const f64 ingestion = (foraging ? pars->deb_p_Xm * food_f * l2 : 0.0);
    const f64 processing = pars->deb_p_Am * l2 / pars->deb_kap_X;
    const f64 capacity = pars->deb_E_sm * l2 * state->length_cm;
    const f64 content = minimum(maximum(state->stomach_J, 0.0), capacity);
    const f64 net = ingestion - processing;
    f64 processed;
    if (net >= 0.0)
    {
        processed = processing * tau;
        const f64 to_full = net > 0.0 ? (capacity - content) / net : tau;
        if (to_full < tau)
        {
            *eaten_J = ingestion * to_full + processing * (tau - to_full);
            state->stomach_J = capacity;
        }
        else
        {
            *eaten_J = ingestion * tau;
            state->stomach_J = content + net * tau;
        }
    }
    else
    {
        *eaten_J = ingestion * tau;
        const f64 to_empty = content / -net;
        if (to_empty < tau)
        {
            processed = processing * to_empty + ingestion * (tau - to_empty);
            state->stomach_J = 0.0;
        }
        else
        {
            processed = processing * tau;
            state->stomach_J = content + net * tau;
        }
    }
    return pars->deb_kap_X * processed / tau;
}

// What deb_derivatives is given, held over a Runge-Kutta step (p_A constant over it).
struct DebStepInputs
{
    f64 assimilation;
    DebStage stage;
    f64 correction;
    const Allocation *allocation_rule;
    const BatchFilling *filling;
};

// One classical Runge-Kutta step of h days: y advanced, and the energy of each power over the
// step in power (0: not wanted); returns the rates at the start (k1).
static DebRates runge_kutta_step(const EnergyBudget *budget, const DebStepInputs *in, f64 h, f64 *y, f64 *power)
{
    f64 stage_y[DebVariable_count];
    const DebRates k1 =
        deb_derivatives(budget, y, in->assimilation, in->stage, in->correction, in->allocation_rule, in->filling);
    for (u64 i = 0; i < DebVariable_count; ++i)
    {
        stage_y[i] = y[i] + 0.5 * h * k1.d[i];
    }
    const DebRates k2 =
        deb_derivatives(budget, stage_y, in->assimilation, in->stage, in->correction, in->allocation_rule, in->filling);
    for (u64 i = 0; i < DebVariable_count; ++i)
    {
        stage_y[i] = y[i] + 0.5 * h * k2.d[i];
    }
    const DebRates k3 =
        deb_derivatives(budget, stage_y, in->assimilation, in->stage, in->correction, in->allocation_rule, in->filling);
    for (u64 i = 0; i < DebVariable_count; ++i)
    {
        stage_y[i] = y[i] + h * k3.d[i];
    }
    const DebRates k4 =
        deb_derivatives(budget, stage_y, in->assimilation, in->stage, in->correction, in->allocation_rule, in->filling);
    for (u64 i = 0; i < DebVariable_count; ++i)
    {
        y[i] += h / 6.0 * (k1.d[i] + 2.0 * k2.d[i] + 2.0 * k3.d[i] + k4.d[i]);
    }
    if (power)
    {
        for (u64 i = 0; i < DebPower_count; ++i)
        {
            power[i] = h / 6.0 * (k1.power[i] + 2.0 * k2.power[i] + 2.0 * k3.power[i] + k4.power[i]);
        }
    }
    return k1;
}

// The embryo of a pregnancy over tau physiological days of the mother (classical Runge-Kutta).
static void develop_young(const EnergyBudget *budget, DebState *state, f64 tau)
{
    const s32 steps = maximum(1, (s32)(ceil(tau / max_step_d - 1.0e-9)));
    const f64 h = tau / steps;
    const DebStepInputs embryo = {0.0, DebStage_embryo, 1.0, &budget->standard, &no_batch_filling};
    for (s32 k = 0; k < steps; ++k)
    {
        f64 y[DebVariable_count] = {
            state->young_reserve_J, state->young_length_cm, state->young_maturity_J, 0.0, 0.0, 0.0, 1.0, 0.0};
        runge_kutta_step(budget, &embryo, h, y, 0);
        state->young_reserve_J = maximum(y[DebVariable_reserve], 0.0);
        state->young_length_cm = maximum(y[DebVariable_length], 0.0);
        state->young_maturity_J = y[DebVariable_maturity];
    }
}

// the embryo, at T_ref without food (data: the EnergyBudget)
static void embryo_rates(void *data, f64, const f64 *y, f64 *dydt)
{
    const EnergyBudget *budget = (const EnergyBudget *)data;
    const DebRates rates =
        deb_derivatives(budget, state_with_batch(y).y, 0.0, DebStage_embryo, 1.0, &budget->standard, &no_batch_filling);
    memcpy(dydt, rates.d, integrated_variable_count * sizeof(f64));
}
static f64 unborn(void *data, const f64 *y)
{
    const EnergyBudget *budget = (const EnergyBudget *)data;
    return budget->parameters.deb_E_Hb - y[DebVariable_maturity];
}

// The solver of the life before a run (the egg to birth, birth to puberty), in days at T_ref,
// with the absolute tolerance of each state.
static SolverOptions development_solver_options(const f64 *absolute_tolerance)
{
    SolverOptions options = default_solver_options();
    for (u64 i = 0; i < integrated_variable_count; ++i)
    {
        options.relative_tolerance[i] = 1.0e-10;
    }
    memcpy(options.absolute_tolerance, absolute_tolerance, integrated_variable_count * sizeof(f64));
    options.initial_step = 1.0e-3;
    options.max_step = 5.0;
    options.min_step = 1.0e-12;
    return options;
}

// An egg of reserve E_0 integrated to birth (Dormand-Prince): the state at birth in `born`;
// false if it is never born.
static bool integrate_egg(const EnergyBudget *budget, f64 egg_reserve_J, f64 *born)
{
    const f64 tolerance[integrated_variable_count] = {
        1.0e-10 * egg_reserve_J, 1.0e-12, 1.0e-10 * budget->parameters.deb_E_Hb, 1.0, 1.0, 1.0, 1.0};
    const SolverOptions options = development_solver_options(tolerance);
    const f64 egg[integrated_variable_count] = {egg_reserve_J, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0};
    OdeIntegrator embryo =
        make_ode_integrator(embryo_rates, unborn, (void *)budget, egg, integrated_variable_count, 0.0, &options);
    const bool is_born = advance_to(&embryo, 1.0e5) == IntegrationOutcome_event && !failed();
    memcpy(born, embryo.state, integrated_variable_count * sizeof(f64));
    return is_born;
}

// e at birth of an egg of reserve E_0, 0 if never born
static f64 reserve_density_at_birth(const EnergyBudget *budget, f64 egg_reserve_J)
{
    f64 y[integrated_variable_count];
    if (!integrate_egg(budget, egg_reserve_J, y))
    {
        return 0.0;
    }
    return y[DebVariable_reserve] /
           (budget->reserve_density_max * y[DebVariable_length] * y[DebVariable_length] * y[DebVariable_length]);
}

static DebState born_from_egg(const EnergyBudget *budget)
{
    f64 y[integrated_variable_count];
    if (!integrate_egg(budget, budget->egg_reserve_J, y))
    {
        fail("DEB: the egg never reaches birth (deb_E_0 too small)");
        return {};
    }
    DebState state = default_deb_state();
    state.reserve_J = y[DebVariable_reserve];
    state.length_cm = y[DebVariable_length];
    state.maturity_J = budget->parameters.deb_E_Hb;
    return state;
}

struct Juvenile
{
    const EnergyBudget *budget;
    f64 assimilation_per_l2, reference_C;
};
static void juvenile_rates(void *data, f64, const f64 *y, f64 *dydt)
{
    const Juvenile *juvenile = (const Juvenile *)data;
    // romoli: no food in the climax
    const Allocation allocation_rule = allocation(juvenile->budget, y[DebVariable_maturity], juvenile->reference_C);
    const f64 assimilation =
        allocation_rule.climax ? 0.0 : juvenile->assimilation_per_l2 * y[DebVariable_length] * y[DebVariable_length];
    const DebRates rates = deb_derivatives(juvenile->budget, state_with_batch(y).y, assimilation, DebStage_juvenile,
                                           1.0, &allocation_rule, &no_batch_filling);
    memcpy(dydt, rates.d, integrated_variable_count * sizeof(f64));
}
static f64 immature(void *data, const f64 *y)
{
    const Juvenile *juvenile = (const Juvenile *)data;
    return juvenile->budget->parameters.deb_E_Hp - y[DebVariable_maturity];
}

// Birth to puberty at constant food, foraging all the time, at T_ref.
static DebState grown_to_puberty(const EnergyBudget *budget)
{
    const Parameters *pars = &budget->parameters;
    const DebState birth = born_from_egg(budget);
    if (failed())
    {
        return {};
    }
    const f64 assimilation_per_l2 = pars->deb_p_Am * budget->constant_food_f;
    const f64 reference_C = pars->deb_T_ref - celsius_to_kelvin(0.0);
    Juvenile juvenile_data = {budget, assimilation_per_l2, reference_C};
    const f64 tolerance[integrated_variable_count] = {
        1.0e-10 * budget->egg_reserve_J, 1.0e-12, 1.0e-10 * pars->deb_E_Hp, 1.0, 1.0e-20, 1.0e-16, 1.0e-12};
    const SolverOptions options = development_solver_options(tolerance);
    const f64 born[integrated_variable_count] = {
        birth.reserve_J, birth.length_cm, birth.maturity_J, 0.0, 0.0, 0.0, 1.0};
    OdeIntegrator juvenile =
        make_ode_integrator(juvenile_rates, immature, &juvenile_data, born, integrated_variable_count, 0.0, &options);
    if (advance_to(&juvenile, 1.0e6) != IntegrationOutcome_event)
    {
        fail("DEB: puberty is never reached at the food of deb_f and deb_X");
        return {};
    }
    if (failed())
    {
        return {};
    }
    const f64 *y = juvenile.state;
    DebState state = default_deb_state();
    state.reserve_J = y[DebVariable_reserve];
    state.length_cm = y[DebVariable_length];
    state.maturity_J = pars->deb_E_Hp;
    state.ageing_acceleration = y[DebVariable_ageing];
    state.hazard_per_d = y[DebVariable_hazard];
    state.survival = y[DebVariable_survival];
    return state;
}

// e at birth from an egg of reserve E_0, minus the target
struct EggExcess
{
    const EnergyBudget *budget;
    f64 target;
};

static f64 egg_excess(void *data, f64 egg_reserve_J)
{
    const EggExcess *egg_excess = (const EggExcess *)data;
    return reserve_density_at_birth(egg_excess->budget, egg_reserve_J) - egg_excess->target;
}

static EnergyBudget make_energy_budget(const Parameters *unzoomed)
{
    EnergyBudget budget = {};
    budget.parameters = zoomed(unzoomed);
    budget.mass_balance = make_mass_balance(&budget.parameters);
    const Parameters *pars = &budget.parameters;
    check_positive(pars->deb_p_Am, "deb_p_Am");
    check_positive(pars->deb_v, "deb_v");
    check_positive(pars->deb_p_M, "deb_p_M");
    check_positive(pars->deb_E_G, "deb_E_G");
    check_positive(pars->deb_E_Hb, "deb_E_Hb");
    check_positive(pars->deb_del_M, "deb_del_M");
    check_fraction(pars->deb_kap, "deb_kap");
    check_fraction(pars->deb_kap_X, "deb_kap_X");
    if (!(pars->deb_kap_R > 0.0 && pars->deb_kap_R <= 1.0))
    {
        fail("deb_kap_R must be in (0, 1]");
        return {};
    }
    if (!(pars->deb_E_Hp > pars->deb_E_Hb))
    {
        fail("deb_E_Hp must exceed deb_E_Hb");
        return {};
    }
    // f > 1 is allowed (e.g. f = 1.29 in Romoli et al. 2025)
    if (!(pars->deb_f >= 0.0 && isfinite(pars->deb_f)))
    {
        fail("deb_f must be at least 0 and finite");
        return {};
    }
    if (!(pars->deb_X >= 0.0))
    {
        fail("deb_X (food density) must be at least 0 (inf = unlimited)");
        return {};
    }
    if (!(pars->deb_K > 0.0))
    {
        fail("deb_K (half-saturation coefficient) must be positive");
        return {};
    }
    budget.constant_food_f = functional_response(pars, pars->deb_X);
    if (pars->deb_clutch_size < 1.0)
    {
        fail("deb_clutch_size must be at least 1");
        return {};
    }
    budget.tempcorr_old = choose_option("deb_c_T", pars->deb_c_T, temperature_correction_names,
                                        TemperatureCorrection_count, "") == TemperatureCorrection_tempcorr_old;
    if (failed())
    {
        return {};
    }
    budget.ageing_death = (AgeingDeath)choose_option("deb_ageing_death", pars->deb_ageing_death, ageing_death_names,
                                                     AgeingDeath_count, "");
    if (failed())
    {
        return {};
    }
    budget.reproduction = make_reproduction_rules(pars);
    // the setting deb: none (no budget) or a model
    budget.model = (DebModel)choose_option("deb", pars->deb_model, deb_model_names, DebModel_count, "none, ");
    if (failed())
    {
        return {};
    }
    if (budget.model == DebModel_romoli)
    {
        if (!(pars->deb_E_Hb < pars->deb_E_Hc && pars->deb_E_Hc < pars->deb_E_Hj && pars->deb_E_Hj < pars->deb_E_Hp))
        {
            fail("deb = romoli needs deb_E_Hb < deb_E_Hc < deb_E_Hj < deb_E_Hp");
            return {};
        }
        if (!(pars->deb_kap_V > 0.0 && pars->deb_kap_V <= 1.0))
        {
            fail("deb_kap_V must be in (0, 1]");
            return {};
        }
        if (!isfinite(pars->deb_b_N))
        {
            fail("deb_b_N must be finite");
            return {};
        }
    }
    budget.reserve_density_max = pars->deb_p_Am / pars->deb_v;
    budget.length_heating_cm = pars->deb_p_T / pars->deb_p_M;
    budget.standard = {pars->deb_kap, pars->deb_E_G / (pars->deb_kap * budget.reserve_density_max),
                       pars->deb_kap * pars->deb_p_Am / pars->deb_p_M, false};

    // the egg search integrates the embryo: parameters must be valid first
    if (failed())
    {
        return {};
    }
    budget.egg_reserve_J = pars->deb_E_0;
    if (budget.egg_reserve_J <= 0.0)
    {
        // E_0 giving e_b = f (maternal effect, Kooijman 2010 section 2.6.2), by Brent from a bracket
        // whose lower end, E_H^b / (1 - kappa), cannot reach birth
        const f64 target = maximum(budget.constant_food_f, 1.0e-3);
        EggExcess excess = {&budget, target};
        f64 lower = pars->deb_E_Hb / (1.0 - pars->deb_kap), upper = 2.0 * lower;
        f64 f_lower = egg_excess(&excess, lower), f_upper = egg_excess(&excess, upper);
        for (u64 i = 0; i < 60 && f_upper < 0.0; ++i)
        {
            lower = upper;
            f_lower = f_upper;
            upper *= 2.0;
            f_upper = egg_excess(&excess, upper);
        }
        if (!(f_upper >= 0.0) || isnan(f_lower)) // no bracket, or a NaN (never a bracket)
        {
            fail("DEB: no egg reserve E_0 reaches birth with these parameters");
            return {};
        }
        budget.egg_reserve_J = brent_root(egg_excess, &excess, lower, f_lower, upper, f_upper, 1.0e-10 * upper);
    }
    else if (!(reserve_density_at_birth(&budget, budget.egg_reserve_J) > 0.0))
    {
        fail("DEB: an egg of deb_E_0 = %g J never reaches birth", pars->deb_E_0);
        return {};
    }
    return budget;
}

// T_L and T_H terms of c_T, exp(T_AL / T - T_AL / T_L) and exp(T_AH / T_H - T_AH / T); 0 without them
static f64 decline_below(const Parameters *pars, f64 temperature)
{
    return pars->deb_T_AL > 0.0 ? exp(pars->deb_T_AL / temperature - pars->deb_T_AL / pars->deb_T_L) : 0.0;
}
static f64 decline_above(const Parameters *pars, f64 temperature)
{
    return pars->deb_T_AH > 0.0 ? exp(pars->deb_T_AH / pars->deb_T_H - pars->deb_T_AH / temperature) : 0.0;
}

static f64 temperature_correction(const EnergyBudget *budget, f64 temperature_C)
{
    const Parameters *pars = &budget->parameters;
    const f64 t = celsius_to_kelvin(temperature_C);
    const f64 reference = pars->deb_T_ref;
    const f64 arrhenius = exp(pars->deb_T_A / reference - pars->deb_T_A / t);
    if (budget->tempcorr_old)
    {
        // Eqs. 1.2-1.3: c_T = exp(T_A / T_ref - T_A / T) s'(T_ref) / s'(T),  s' = 1 + below + above
        return arrhenius * (1.0 + decline_below(pars, reference) + decline_above(pars, reference)) /
               (1.0 + decline_below(pars, t) + decline_above(pars, t));
    }
    // tempcorr: only the below term at or under T_ref, only the above term over it
    return t <= reference ? arrhenius * (1.0 + decline_below(pars, reference)) / (1.0 + decline_below(pars, t))
                          : arrhenius * (1.0 + decline_above(pars, reference)) / (1.0 + decline_above(pars, t));
}

static DebStage deb_stage(const EnergyBudget *budget, const DebState *state)
{
    const f64 maturity = stage_maturity(state);
    if (maturity < budget->parameters.deb_E_Hb)
    {
        return DebStage_embryo;
    }
    return maturity < budget->parameters.deb_E_Hp ? DebStage_juvenile : DebStage_adult;
}

static DebFlows advance_energy_budget(const EnergyBudget *budget, DebState *state, f64 tau_d, bool foraging,
                                      f64 correction, f64 food_f, f64 temperature_C)
{
    const Parameters *pars = &budget->parameters;
    DebFlows total = {};
    if (!(tau_d > 0.0))
    {
        return total;
    }
    state->buffer_exhausted = false;
    // the litter is still the mother's
    const f64 reserve_start = state->reserve_J + state->reproduction_J + state->batch_J + state->litter_J;
    const f64 structure_start = state->length_cm * state->length_cm * state->length_cm;
    const s32 steps = maximum(1, (s32)(ceil(tau_d / max_step_d - 1.0e-9)));
    const f64 h = tau_d / steps;
    for (s32 k = 0; k < steps; ++k)
    {
        state->maturity_reached_J = maximum(state->maturity_reached_J, state->maturity_J);
        const DebStage stage_now = deb_stage(budget, state);
        const Allocation allocation_rule = allocation(budget, stage_maturity(state), temperature_C);
        f64 eaten = 0.0;
        const f64 assimilation = stage_now == DebStage_embryo || allocation_rule.climax
                                     ? 0.0
                                     : assimilation_and_stomach(budget, state, h, foraging, food_f, &eaten);
        f64 y[DebVariable_count] = {
            state->reserve_J,           state->length_cm,    state->maturity_J, state->reproduction_J,
            state->ageing_acceleration, state->hazard_per_d, state->survival,   state->batch_J};
        const BatchFilling filling = {has_batch(budget) && state->in_season && stage_now == DebStage_adult &&
                                          !state->pregnant,
                                      state->season_fraction, h};
        if (state->pregnant)
        {
            develop_young(budget, state, h);
        }
        const DebStepInputs inputs = {assimilation, stage_now, correction, &allocation_rule, &filling};
        f64 power[DebPower_count];
        const DebRates k1 = runge_kutta_step(budget, &inputs, h, y, power);
        state->reserve_J = maximum(y[DebVariable_reserve], 0.0);
        state->length_cm = maximum(y[DebVariable_length], 0.0);
        state->maturity_J = y[DebVariable_maturity];
        state->reproduction_J = maximum(y[DebVariable_reproduction], 0.0);
        state->ageing_acceleration = maximum(y[DebVariable_ageing], 0.0);
        state->hazard_per_d = maximum(y[DebVariable_hazard], 0.0);
        state->survival = minimum(maximum(y[DebVariable_survival], 0.0), 1.0);
        state->batch_J = maximum(y[DebVariable_batch], 0.0);
        if (k1.buffer_exhausted)
        {
            state->buffer_exhausted = true;
        }
        // the season fraction (lambda) over real time, tau / c
        reduce_season_fraction(&budget->reproduction, state, h / maximum(correction, 1.0e-12));
        start_pregnancy_if_ready(&budget->reproduction, state, budget->egg_reserve_J,
                                 deb_stage(budget, state) == DebStage_adult);
        // puberty within the step: maturation beyond E_H^p goes to the buffer (kappa_R)
        if (stage_now == DebStage_juvenile && state->maturity_J > pars->deb_E_Hp)
        {
            state->reproduction_J += pars->deb_kap_R * (state->maturity_J - pars->deb_E_Hp);
            state->maturity_J = pars->deb_E_Hp;
        }
        state->maturity_reached_J = maximum(state->maturity_reached_J, state->maturity_J);
        total.assimilation_J += assimilation * h;
        total.food_eaten_J += eaten;
        total.mobilisation_J += power[DebPower_mobilisation];
        total.somatic_maintenance_J += power[DebPower_somatic];
        total.maturity_maintenance_J += power[DebPower_maturity_maintenance];
        total.growth_J += power[DebPower_growth];
        total.allocation_J += power[DebPower_allocation];
    }
    if (deb_stage(budget, state) >= DebStage_juvenile && state->length_cm > 0.0 &&
        state->reserve_J < 0.1 * budget->reserve_density_max * state->length_cm * state->length_cm * state->length_cm)
    {
        state->starved = true;
    }
    total.reserve_change_J =
        state->reserve_J + state->reproduction_J + state->batch_J + state->litter_J - reserve_start;
    total.structure_change_cm3 = state->length_cm * state->length_cm * state->length_cm - structure_start;
    total.mass =
        mass_fluxes(&budget->mass_balance, total.assimilation_J, total.reserve_change_J, total.structure_change_cm3);
    return total;
}

static DebFlows deb_flows_per_day(const EnergyBudget *budget, const DebState *state, bool foraging, f64 food_f,
                                  f64 temperature_C)
{
    const Parameters *pars = &budget->parameters;
    const DebStage stage_now = deb_stage(budget, state);
    const Allocation allocation_rule = allocation(budget, stage_maturity(state), temperature_C);
    const f64 l2 = state->length_cm * state->length_cm;
    f64 assimilation = 0.0, eaten = 0.0;
    if (stage_now >= DebStage_juvenile && !allocation_rule.climax)
    {
        if (!pars->deb_gut)
        {
            assimilation = (foraging ? pars->deb_p_Am * food_f * l2 : 0.0);
            eaten = assimilation / pars->deb_kap_X;
        }
        else
        {
            const f64 ingestion = (foraging ? pars->deb_p_Xm * food_f * l2 : 0.0);
            const f64 processing = pars->deb_p_Am * l2 / pars->deb_kap_X;
            const f64 capacity = pars->deb_E_sm * l2 * state->length_cm;
            const bool has_food = state->stomach_J > 0.0 || ingestion >= processing;
            assimilation = pars->deb_kap_X * (has_food ? processing : ingestion);
            eaten = state->stomach_J >= capacity ? minimum(ingestion, processing) : ingestion;
        }
    }
    // the batch filling only moves energy between buffers: the rates do not change
    const f64 y[DebVariable_count] = {
        state->reserve_J,           state->length_cm,    state->maturity_J, state->reproduction_J,
        state->ageing_acceleration, state->hazard_per_d, state->survival,   state->batch_J};
    const DebRates rates =
        deb_derivatives(budget, y, assimilation, stage_now, 1.0, &allocation_rule, &no_batch_filling);
    DebFlows step = {};
    step.assimilation_J = assimilation;
    step.food_eaten_J = eaten;
    step.mobilisation_J = rates.power[DebPower_mobilisation];
    step.somatic_maintenance_J = rates.power[DebPower_somatic];
    step.maturity_maintenance_J = rates.power[DebPower_maturity_maintenance];
    step.growth_J = rates.power[DebPower_growth];
    step.allocation_J = rates.power[DebPower_allocation];
    step.reserve_change_J =
        rates.d[DebVariable_reserve] + rates.d[DebVariable_reproduction] + rates.d[DebVariable_batch];
    step.structure_change_cm3 = 3.0 * l2 * rates.d[DebVariable_length];
    step.mass =
        mass_fluxes(&budget->mass_balance, step.assimilation_J, step.reserve_change_J, step.structure_change_cm3);
    return step;
}

static DebFlows advance_budget_step(const EnergyBudget *budget, DebState *state, f64 day_of_year,
                                    f64 temperature_season_C, f64 hours, f64 tau_d, bool foraging, f64 correction,
                                    f64 food_f, f64 temperature_C, bool can_spawn)
{
    update_breeding_season(&budget->reproduction, state, day_of_year, temperature_season_C, hours);
    const DebFlows flows = advance_energy_budget(budget, state, tau_d, foraging, correction, food_f, temperature_C);
    if (can_spawn)
    {
        spawn(budget, state);
    }
    return flows;
}

static bool spawn(const EnergyBudget *budget, DebState *state)
{
    return spawn(&budget->reproduction, state, budget->egg_reserve_J, deb_stage(budget, state) == DebStage_adult);
}

static DebMasses deb_masses(const EnergyBudget *budget, const DebState *state)
{
    const Parameters *pars = &budget->parameters;
    const MassBalance *balance = &budget->mass_balance;
    DebMasses masses = {};
    // structure at body density, reserve at water density (Add-my-Pet)
    masses.structure_g = pars->body_density_kg_m3 / 1000.0 * state->length_cm * state->length_cm * state->length_cm;
    // reserve and buffers: E / mu_E w_E / d_E; stomach: E_s / mu_X w_X / d_X
    masses.reserve_g = state->reserve_J / pars->deb_mu_E * balance->molar_mass_reserve / pars->deb_d_E;
    masses.reproduction_g = (state->reproduction_J + state->batch_J + state->litter_J) / pars->deb_mu_E *
                            balance->molar_mass_reserve / pars->deb_d_E;
    masses.stomach_g = state->stomach_J / pars->deb_mu_X * balance->molar_mass_food / pars->deb_d_X;
    masses.total_g = masses.structure_g + masses.reserve_g + masses.reproduction_g + masses.stomach_g;
    return masses;
}

static DebState initial_deb_state(const EnergyBudget *budget)
{
    const Parameters *pars = &budget->parameters;
    DebState state = default_deb_state();
    state.season_fraction = budget->reproduction.season_fraction;
    const DebStart start = (DebStart)choose_option("deb_start", pars->deb_start, deb_start_names, DebStart_count, "");
    if (failed())
    {
        return {};
    }
    switch (start)
    {
        case DebStart_egg:
        {
            state.reserve_J = budget->egg_reserve_J;
            return state;
        }
        case DebStart_birth:
        {
            state = born_from_egg(budget);
            break;
        }
        case DebStart_puberty:
        {
            state = grown_to_puberty(budget);
            break;
        }
        case DebStart_given:
        {
            check_positive(pars->deb_structure_initial_cm3, "deb_structure_initial_cm3");
            state.length_cm = cbrt(pars->deb_structure_initial_cm3);
            state.reserve_J =
                pars->deb_reserve_scaled_initial * budget->reserve_density_max * pars->deb_structure_initial_cm3;
            state.maturity_J = pars->deb_maturity_initial_J;
            state.reproduction_J = pars->deb_reproduction_initial_J;
            break;
        }
        case DebStart_count:
        {
            assert(false && "not a deb_start");
            break;
        }
    }
    state.stomach_J = pars->deb_stomach_initial_J;
    state.season_fraction = budget->reproduction.season_fraction;
    return state;
}
