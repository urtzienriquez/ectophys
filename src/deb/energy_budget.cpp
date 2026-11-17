#include "energy_budget.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <assert.h>
#include <string.h>

#include "../numerics/ode_solver.h"
#include "../numerics/root_finding.h"
#include "../physics/constants.h"
#include "../physics/powers.h"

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
    DebPower_recycling,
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

// NicheMapR's meal rate, {p_Xm} = 10 {p_Am} / kappa_X (the default of deb_p_Xm)
const f64 meal_rate_per_mean_maximum = 10.0;

// DEB covariation rules (Kooijman 2010, section 8.2), zoom factor z: {p_Am} and {p_Xm} times z (K too,
// in functional_response: each stage's own); maturity levels times z^3; a given E_0 times z^4;
// intensive parameters unchanged
static Parameters zoomed(const Parameters *given)
{
    Parameters pars = *given;
    const f64 z = given->deb_zoom, z3 = z * z * z;
    pars.deb_p_Am *= z;
    pars.deb_p_Xm =
        given->deb_p_Xm > 0.0 ? given->deb_p_Xm * z : meal_rate_per_mean_maximum * pars.deb_p_Am / pars.deb_kap_X;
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

// The allocation of a kappa: kappa, g = [E_G] / (kappa [E_m]) and L_m = kappa {p_Am} / [p_M]
// (the standard one, and Romoli's kappa(T)).
static AllocationRule allocation_of_kappa(const Parameters *pars, f64 reserve_density_max, f64 kappa, bool climax)
{
    return AllocationRule{kappa, pars->deb_E_G / (kappa * reserve_density_max), kappa * pars->deb_p_Am / pars->deb_p_M,
                          climax};
}

static AllocationRule make_allocation_rule(const EnergyBudget *budget, f64 maturity_J, f64 temperature_C)
{
    const Parameters *pars = &budget->parameters;
    if (budget->model == DebModel_std || maturity_J < pars->deb_E_Hb || maturity_J >= pars->deb_E_Hj)
    {
        return budget->standard;
    }
    // romoli, from birth (Gosner 25) to the end of the climax (46)
    AllocationRule allocation_rule = budget->standard;
    allocation_rule.climax = maturity_J >= pars->deb_E_Hc;
    if (pars->deb_b_N != 0.0)
    {
        // Romoli et al. 2025, Eq. 6: kappa(T) = 1 / (1 + (1 - kappa) / kappa exp(-b_N (T_ref - T) / T_ref))
        const f64 t = celsius_to_kelvin(temperature_C);
        const f64 kappa = 1.0 / (1.0 + (1.0 - pars->deb_kap) / pars->deb_kap *
                                           exp(-pars->deb_b_N * (pars->deb_T_ref - t) / pars->deb_T_ref));
        allocation_rule = allocation_of_kappa(pars, budget->reserve_density_max, kappa, allocation_rule.climax);
    }
    return allocation_rule;
}

// step_d: the length of the step the rates are for, over which a buffer pays at most what it holds
// (0: the rates of a moment, not capped)
static DebRates deb_derivatives(const EnergyBudget *budget, const f64 *y, f64 assimilation_J_d, BudgetPhase stage,
                                f64 correction, const AllocationRule *allocation_rule, const BatchFilling *filling,
                                f64 step_d)
{
    const Parameters *pars = &budget->parameters;
    // an embryo does not heat itself: no {p_T} or L_T before birth (DEBtool's get_lb)
    const bool embryo = stage == BudgetPhase_embryo;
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
    const bool adult = stage == BudgetPhase_adult;
    const f64 maturity_maintenance = pars->deb_k_J * (adult ? pars->deb_E_Hp : maximum(y[DebVariable_maturity], 0.0));
    const f64 growth = kappa * mobilisation - somatic;
    const f64 allocation = (1.0 - kappa) * mobilisation - maturity_maintenance;
    rates.d[DebVariable_reserve] = assimilation_J_d - mobilisation;
    f64 burnt = 0.0; // paid by burning structure
    if (allocation_rule->climax)
    {
        // romoli climax (Romoli et al. Eqs. 1-4), p_G = kappa p_C - p_S:
        //   p_L = (E p_G / [E_G] + V p_C) / (E + [E_G] kappa_V V)
        //   dE/dt = -p_C + kappa_V [E_G] p_L,  dV/dt = p_G / [E_G] - p_L
        const f64 recycled =
            (reserve * growth / pars->deb_E_G + l3 * mobilisation) / (reserve + pars->deb_E_G * pars->deb_kap_V * l3);
        rates.power[DebPower_recycling] = pars->deb_kap_V * pars->deb_E_G * recycled;
        rates.d[DebVariable_reserve] += rates.power[DebPower_recycling];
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
    else if (!adult)
    {
        burnt = -growth; // shrinking (an adult pays from its buffers first, below)
    }
    f64 unpaid_maturity_maintenance = 0.0;
    if (adult)
    {
        // deficits paid from the reproduction buffer, then from the batch buffer, each at most what it
        // holds over the step; somatic maintenance first (it has priority); what the buffers cannot pay
        // of somatic maintenance is burnt from structure (shrinking), of maturity maintenance is not paid:
        // it is facultative, and shrinking pays somatic maintenance only (Kooijman 2010, sections
        // 2.5.3 and 4.1.4; paid from structure, it would shrink the animal faster as p_C falls with L)
        const DebVariable buffers[] = {DebVariable_reproduction, DebVariable_batch};
        f64 somatic_deficit = growth < 0.0 ? -growth : 0.0;
        f64 maturity_deficit = allocation < 0.0 ? -allocation : 0.0;
        for (u64 i = 0; i < array_count(buffers); ++i)
        {
            const DebVariable paying = buffers[i];
            const f64 held_J = maximum(y[paying], 0.0);
            f64 available_J_d = held_J <= 0.0 ? 0.0 : step_d > 0.0 ? held_J / step_d : INFINITY;
            const f64 somatic_paid = minimum(somatic_deficit, available_J_d);
            available_J_d -= somatic_paid;
            const f64 maturity_paid = minimum(maturity_deficit, available_J_d);
            somatic_deficit -= somatic_paid;
            maturity_deficit -= maturity_paid;
            rates.d[paying] -= somatic_paid + maturity_paid;
        }
        burnt += somatic_deficit;
        unpaid_maturity_maintenance = maturity_deficit;
        if (allocation >= 0.0)
        {
            // dE_R/dt = kappa_R p_R; (1 - kappa_R) p_R is dissipated
            rates.d[DebVariable_reproduction] += pars->deb_kap_R * allocation;
        }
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
                                        step_d,
                                        rates.d[DebVariable_reproduction]};
            const BatchDraw draw = batch_draw(&budget->reproduction, &inputs);
            rates.d[DebVariable_reproduction] -= draw.rate_J_d;
            rates.d[DebVariable_batch] += draw.rate_J_d;
            rates.buffer_exhausted = draw.buffer_exhausted;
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
    // Eq. 6.2 in physiological time (energy_budget.h), r = 3 (dL/dt) / L, from fertilisation: from
    // L = 1e-4 L_m, where DEBtool's egg starts its q, h and S (get_tm; below it v / L - r is the
    // difference of two terms that grow without bound)
    if (length > 1.0e-4 * budget->standard.length_max_cm)
    {
        const f64 c = maximum(correction, 1.0e-12);
        const f64 specific_growth = 3.0 * rates.d[DebVariable_length] / length;
        const f64 e = scaled_reserve_density(budget, reserve, length);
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
    // as paid: p_C = p_S + p_G + p_J + allocation still holds while growing
    rates.power[DebPower_maturity_maintenance] = maturity_maintenance - unpaid_maturity_maintenance;
    rates.power[DebPower_allocation] = allocation + unpaid_maturity_maintenance;
    return rates;
}

// {p_Am} f L^2 (J/d), what the food eaten while foraging gives the reserve (Eq. 2.3; p_A without a stomach)
static f64 assimilation_of_food_eaten_J_d(const Parameters *pars, f64 length_cm, bool foraging, f64 food_f)
{
    const f64 surface_cm2 = length_cm * length_cm;
    return foraging ? pars->deb_p_Am * food_f * surface_cm2 : 0.0;
}

// The food eaten while foraging (J/d): without a stomach {p_Am} f L^2 / kappa_X (p_A = kappa_X p_X);
// into a stomach, at the meal rate {p_Xm} f L^2
static f64 ingestion_J_d(const EnergyBudget *budget, f64 length_cm, bool foraging, f64 food_f)
{
    const Parameters *pars = &budget->parameters;
    if (budget->feeding == Feeding_direct)
    {
        return assimilation_of_food_eaten_J_d(pars, length_cm, foraging, food_f) / pars->deb_kap_X;
    }
    const f64 surface_cm2 = length_cm * length_cm;
    return foraging ? pars->deb_p_Xm * food_f * surface_cm2 : 0.0;
}

// [E_sm] L^3 (J), the stomach's capacity
static f64 stomach_capacity_J(const Parameters *pars, f64 length_cm)
{
    return pars->deb_E_sm * length_cm * length_cm * length_cm;
}

// t_s = [E_sm] L kappa_X / {p_Am} (d), the mean time food stays in the stomach (Kooijman 2010, section 7.3.1)
static f64 stomach_residence_d(const Parameters *pars, f64 length_cm)
{
    return pars->deb_E_sm * length_cm * pars->deb_kap_X / pars->deb_p_Am;
}

// The food entering the stomach (J/d): the meal rate below its capacity; a full stomach takes in only
// what it empties, an overfull one (the animal shrank) nothing
static f64 stomach_intake_J_d(const Parameters *pars, const DebState *state, f64 ingestion_J_d)
{
    const f64 capacity_J = stomach_capacity_J(pars, state->length_cm);
    if (state->stomach_J < capacity_J)
    {
        return ingestion_J_d;
    }
    return state->stomach_J > capacity_J
               ? 0.0
               : minimum(ingestion_J_d, capacity_J / stomach_residence_d(pars, state->length_cm));
}

// x after t from x_0 tending to x* with time constant tau, dx/dt = (x* - x) / tau: the stomach's
// content tending to E_s* with its residence time t_s
static f64 exponential_approach(f64 start, f64 asymptote, f64 t, f64 time_constant)
{
    return asymptote + (start - asymptote) * exp(-t / time_constant);
}

// Feeding in meals (energy_budget.h): satiated at del_s1 of the stomach's capacity, hungry again below del_s0.
static void update_satiation(const Parameters *pars, DebState *state, f64 fullness)
{
    state->satiated = state->satiated ? fullness >= pars->deb_del_s0 : fullness >= pars->deb_del_s1;
}

// The book's stomach (feeding = stomach) after tau days from content_J; eaten_J the food eaten.
// dE_s/dt = {p_Xm} f L^2 - E_s / t_s (energy_budget.h), exactly, in phases: the content tends to
// E_s* = t_s {p_Xm} f L^2, but stays at most at the capacity (stomach_intake_J_d)
static f64 book_stomach_after(const Parameters *pars, f64 length_cm, f64 content_J, f64 ingestion, f64 tau,
                              f64 *eaten_J)
{
    const f64 residence_d = stomach_residence_d(pars, length_cm);
    const f64 capacity_J = stomach_capacity_J(pars, length_cm);
    const f64 content_tended_to_J = ingestion * residence_d;
    f64 time_left_d = tau;
    *eaten_J = 0.0;
    if (content_J > capacity_J) // overfull: it only empties, until it is back at its capacity
    {
        const f64 emptying_d = residence_d * log(content_J / capacity_J);
        content_J =
            emptying_d < time_left_d ? capacity_J : exponential_approach(content_J, 0.0, time_left_d, residence_d);
        time_left_d = maximum(time_left_d - emptying_d, 0.0);
    }
    if (content_tended_to_J > capacity_J && time_left_d > 0.0) // a meal fills it, then it eats what it empties
    {
        const f64 filling_d = residence_d * log((content_tended_to_J - content_J) / (content_tended_to_J - capacity_J));
        if (filling_d < time_left_d)
        {
            *eaten_J += ingestion * filling_d + capacity_J / residence_d * (time_left_d - filling_d);
            return capacity_J;
        }
    }
    if (time_left_d > 0.0)
    {
        *eaten_J += ingestion * time_left_d;
        content_J = exponential_approach(content_J, content_tended_to_J, time_left_d, residence_d);
    }
    return content_J;
}

// NicheMapR's stomach empties at the full rate {p_Am} L^2 / kappa_X while it holds food (J/d)
static f64 nichemapr_emptying_J_d(const Parameters *pars, f64 length_cm)
{
    return pars->deb_p_Am * length_cm * length_cm / pars->deb_kap_X;
}

// NicheMapR's stomach (feeding = stomach_nichemapr) after tau days from content_J; eaten_J the food
// eaten. The content changes at ingestion - emptying until full (it then eats what it empties) or
// empty (it empties what it eats); overfull (the animal shrank), it only empties until it is back at
// its capacity (stomach_intake_J_d).
static f64 nichemapr_stomach_after(const Parameters *pars, f64 length_cm, f64 content_J, f64 ingestion, f64 tau,
                                   f64 *eaten_J)
{
    const f64 emptying = nichemapr_emptying_J_d(pars, length_cm);
    const f64 capacity_J = stomach_capacity_J(pars, length_cm);
    f64 time_left_d = tau;
    if (content_J > capacity_J)
    {
        const f64 back_d = (content_J - capacity_J) / emptying;
        if (back_d >= time_left_d)
        {
            *eaten_J = 0.0;
            return content_J - emptying * time_left_d;
        }
        content_J = capacity_J;
        time_left_d -= back_d;
    }
    const f64 net = ingestion - emptying;
    const f64 limit_J = net > 0.0 ? capacity_J : 0.0;
    const f64 to_limit_d = net != 0.0 ? (limit_J - content_J) / net : INFINITY;
    if (to_limit_d >= time_left_d)
    {
        *eaten_J = ingestion * time_left_d;
        return content_J + net * time_left_d;
    }
    *eaten_J = ingestion * to_limit_d + minimum(ingestion, emptying) * (time_left_d - to_limit_d);
    return limit_J;
}

// Mean p_A (J/d) over tau physiological days, with L as at the start; updates the stomach and satiation.
static f64 assimilation_and_stomach(const EnergyBudget *budget, DebState *state, f64 tau, bool foraging, f64 food_f,
                                    f64 *eaten_J)
{
    const Parameters *pars = &budget->parameters;
    const f64 ingestion = ingestion_J_d(budget, state->length_cm, foraging, food_f);
    if (budget->feeding == Feeding_direct)
    {
        *eaten_J = ingestion * tau;
        return assimilation_of_food_eaten_J_d(pars, state->length_cm, foraging, food_f);
    }
    const f64 content_before_J = state->stomach_J;
    state->stomach_J = budget->feeding == Feeding_stomach_nichemapr
                           ? nichemapr_stomach_after(pars, state->length_cm, content_before_J, ingestion, tau, eaten_J)
                           : book_stomach_after(pars, state->length_cm, content_before_J, ingestion, tau, eaten_J);
    update_satiation(pars, state, state->stomach_J / stomach_capacity_J(pars, state->length_cm));
    const f64 emptied_J = *eaten_J - (state->stomach_J - content_before_J);
    return pars->deb_kap_X * emptied_J / tau;
}

// p_A at a moment (J/d), kappa_X times the food leaving the stomach: the book's in proportion to its
// content; NicheMapR's at the full rate while it holds food, and when empty what is eaten
static f64 stomach_assimilation_J_d(const EnergyBudget *budget, const DebState *state, f64 intake_J_d)
{
    const Parameters *pars = &budget->parameters;
    if (budget->feeding != Feeding_stomach_nichemapr)
    {
        return pars->deb_kap_X * state->stomach_J / stomach_residence_d(pars, state->length_cm);
    }
    const f64 full_rate = nichemapr_emptying_J_d(pars, state->length_cm);
    return pars->deb_kap_X * (state->stomach_J > 0.0 ? full_rate : minimum(intake_J_d, full_rate));
}

// What deb_derivatives is given, held over a Runge-Kutta step (p_A constant over it).
struct DebStepInputs
{
    f64 assimilation;
    BudgetPhase stage;
    f64 correction;
    const AllocationRule *allocation_rule;
    const BatchFilling *filling;
};

// One classical Runge-Kutta step of h days: y advanced, and the energy of each power over the
// step in power (0: not wanted); returns the rates at the start (k1).
static DebRates runge_kutta_step(const EnergyBudget *budget, const DebStepInputs *in, f64 h, f64 *y, f64 *power)
{
    f64 stage_y[DebVariable_count];
    const DebRates k1 =
        deb_derivatives(budget, y, in->assimilation, in->stage, in->correction, in->allocation_rule, in->filling, h);
    for (u64 i = 0; i < DebVariable_count; ++i)
    {
        stage_y[i] = y[i] + 0.5 * h * k1.d[i];
    }
    const DebRates k2 = deb_derivatives(budget, stage_y, in->assimilation, in->stage, in->correction,
                                        in->allocation_rule, in->filling, h);
    for (u64 i = 0; i < DebVariable_count; ++i)
    {
        stage_y[i] = y[i] + 0.5 * h * k2.d[i];
    }
    const DebRates k3 = deb_derivatives(budget, stage_y, in->assimilation, in->stage, in->correction,
                                        in->allocation_rule, in->filling, h);
    for (u64 i = 0; i < DebVariable_count; ++i)
    {
        stage_y[i] = y[i] + h * k3.d[i];
    }
    const DebRates k4 = deb_derivatives(budget, stage_y, in->assimilation, in->stage, in->correction,
                                        in->allocation_rule, in->filling, h);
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

// The state as the variables of the integration (DebVariable)
static void variables_of_state(const DebState *state, f64 *y)
{
    const f64 variables[DebVariable_count] = {
        state->reserve_J,           state->length_cm,    state->maturity_J, state->reproduction_J,
        state->ageing_acceleration, state->hazard_per_d, state->survival,   state->batch_J};
    memcpy(y, variables, sizeof(variables));
}

// The embryo of a pregnancy over tau physiological days of the mother (classical Runge-Kutta).
static void develop_young(const EnergyBudget *budget, DebState *state, f64 tau)
{
    // one step: the mother's step, at most max_step_d (advance_energy_budget)
    const DebStepInputs embryo = {0.0, BudgetPhase_embryo, 1.0, &budget->standard, &no_batch_filling};
    f64 y[DebVariable_count] = {
        state->young_reserve_J, state->young_length_cm, state->young_maturity_J, 0.0, 0.0, 0.0, 1.0, 0.0};
    runge_kutta_step(budget, &embryo, tau, y, 0);
    state->young_reserve_J = maximum(y[DebVariable_reserve], 0.0);
    state->young_length_cm = maximum(y[DebVariable_length], 0.0);
    state->young_maturity_J = y[DebVariable_maturity];
}

// An egg developing to a maturity: birth (E_H^b), or a viviparous young's birth maturity.
struct EggDevelopment
{
    const EnergyBudget *budget;
    f64 maturity_J;
};

// the embryo, at T_ref without food (data: an EggDevelopment)
static void embryo_rates(void *data, f64, const f64 *y, f64 *dydt)
{
    const EnergyBudget *budget = ((const EggDevelopment *)data)->budget;
    const DebRates rates = deb_derivatives(budget, state_with_batch(y).y, 0.0, BudgetPhase_embryo, 1.0,
                                           &budget->standard, &no_batch_filling, 0.0);
    memcpy(dydt, rates.d, integrated_variable_count * sizeof(f64));
}
// what an egg has left before it stops: the maturity to reach, or its reserve (an egg that
// cannot reach it stops when the reserve is gone, not after 1e5 days)
static f64 egg_development_left(void *data, const f64 *y)
{
    const EggDevelopment *development = (const EggDevelopment *)data;
    return minimum(development->maturity_J - y[DebVariable_maturity],
                   y[DebVariable_reserve] - 1.0e-6 * development->budget->parameters.deb_E_Hb);
}

// The solver of the life before a run (the egg to birth, birth to puberty), in days at T_ref; the
// absolute tolerances scaled by the egg's reserve and the maturity reached.
static SolverOptions development_solver_options(f64 egg_reserve_J, f64 maturity_J)
{
    SolverOptions options = default_solver_options();
    const f64 tolerance[integrated_variable_count] = {
        1.0e-10 * egg_reserve_J, 1.0e-12, 1.0e-10 * maturity_J, 1.0, 1.0e-12, 1.0e-10, 1.0e-12};
    for (u64 i = 0; i < integrated_variable_count; ++i)
    {
        options.relative_tolerance[i] = 1.0e-10;
        options.absolute_tolerance[i] = tolerance[i];
    }
    options.initial_step = 1.0e-3;
    options.max_step = 5.0;
    options.min_step = 1.0e-12;
    return options;
}

// An egg of reserve E_0 integrated to a maturity (Dormand-Prince): the state there in `reached`;
// false if it never reaches it.
static bool integrate_egg_to(const EnergyBudget *budget, f64 egg_reserve_J, f64 maturity_J, f64 *reached)
{
    const SolverOptions options = development_solver_options(egg_reserve_J, budget->parameters.deb_E_Hb);
    const f64 egg[integrated_variable_count] = {egg_reserve_J, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0};
    EggDevelopment development = {budget, maturity_J};
    OdeIntegrator embryo = make_ode_integrator(embryo_rates, egg_development_left, &development, egg,
                                               integrated_variable_count, 0.0, &options);
    const bool reaches = advance_to(&embryo, 1.0e5) == IntegrationOutcome_event && !failed() &&
                         embryo.state[DebVariable_maturity] >= maturity_J;
    memcpy(reached, embryo.state, integrated_variable_count * sizeof(f64));
    return reaches;
}

// An egg integrated to birth: the state at birth in `born`; false if it is never born.
static bool integrate_egg(const EnergyBudget *budget, f64 egg_reserve_J, f64 *born)
{
    return integrate_egg_to(budget, egg_reserve_J, budget->parameters.deb_E_Hb, born);
}

// e at birth of an egg of reserve E_0, 0 if never born
static f64 reserve_density_at_birth(const EnergyBudget *budget, f64 egg_reserve_J)
{
    f64 y[integrated_variable_count];
    if (!integrate_egg(budget, egg_reserve_J, y))
    {
        return 0.0;
    }
    return scaled_reserve_density(budget, y[DebVariable_reserve], y[DebVariable_length]);
}

// The state at the end of a development integrated as y (egg or juvenile), at the maturity it reached
static DebState developed_state(const f64 *y, f64 maturity_J)
{
    DebState state = default_deb_state();
    state.reserve_J = y[DebVariable_reserve];
    state.length_cm = y[DebVariable_length];
    state.maturity_J = maturity_J;
    state.ageing_acceleration = y[DebVariable_ageing]; // aged since fertilisation
    state.hazard_per_d = y[DebVariable_hazard];
    state.survival = y[DebVariable_survival];
    return state;
}

static DebState born_from_egg(const EnergyBudget *budget)
{
    f64 y[integrated_variable_count];
    if (!integrate_egg(budget, budget->egg_reserve_J, y))
    {
        // E_0 given is checked to reach birth; one found does, unless no egg is born at the food's f
        fail("DEB: the egg never reaches birth: no egg reserve E_0 gives a reserve density at birth of the "
             "food's f (deb_f, deb_X); the food is too poor for a run from the egg or birth");
        return {};
    }
    return developed_state(y, budget->parameters.deb_E_Hb);
}

struct Juvenile
{
    const EnergyBudget *budget;
    f64 assimilation_per_l2, reference_C;
};
static void juvenile_rates(void *data, f64, const f64 *y, f64 *dydt)
{
    const Juvenile *juvenile = (const Juvenile *)data;
    const AllocationRule allocation_rule =
        make_allocation_rule(juvenile->budget, y[DebVariable_maturity], juvenile->reference_C);
    const f64 assimilation = feeds(BudgetPhase_juvenile, &allocation_rule)
                                 ? juvenile->assimilation_per_l2 * y[DebVariable_length] * y[DebVariable_length]
                                 : 0.0;
    const DebRates rates = deb_derivatives(juvenile->budget, state_with_batch(y).y, assimilation, BudgetPhase_juvenile,
                                           1.0, &allocation_rule, &no_batch_filling, 0.0);
    memcpy(dydt, rates.d, integrated_variable_count * sizeof(f64));
}
static f64 maturity_short_of_puberty(void *data, const f64 *y)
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
    const SolverOptions options = development_solver_options(budget->egg_reserve_J, pars->deb_E_Hp);
    const f64 born[integrated_variable_count] = {birth.reserve_J,           birth.length_cm,    birth.maturity_J, 0.0,
                                                 birth.ageing_acceleration, birth.hazard_per_d, birth.survival};
    OdeIntegrator juvenile = make_ode_integrator(juvenile_rates, maturity_short_of_puberty, &juvenile_data, born,
                                                 integrated_variable_count, 0.0, &options);
    if (advance_to(&juvenile, 1.0e6) != IntegrationOutcome_event)
    {
        fail("DEB: puberty is never reached at the food of deb_f and deb_X");
        return {};
    }
    if (failed())
    {
        return {};
    }
    return developed_state(juvenile.state, pars->deb_E_Hp);
}

// e at birth from an egg of reserve E_0, minus the target
struct EggExcess
{
    const EnergyBudget *budget;
    f64 target;
};

static f64 egg_excess(void *data, f64 egg_reserve_J)
{
    const EggExcess *search = (const EggExcess *)data;
    return reserve_density_at_birth(search->budget, egg_reserve_J) - search->target;
}

static EnergyBudget make_energy_budget(const Parameters *unzoomed, const ModelOptions *opts) // opts: prepared
{
    EnergyBudget budget = {};
    budget.parameters = zoomed(unzoomed);
    budget.mass_balance = make_mass_balance(&budget.parameters);
    const Parameters *pars = &budget.parameters;
    // the parameters are prepared (prepare_parameters: ranges, choices, what goes together)
    budget.constant_food_f = functional_response(pars, pars->deb_X);
    budget.tempcorr_old = opts->temperature_correction == TemperatureCorrection_tempcorr_old;
    budget.ageing_death = opts->ageing_death;
    budget.start = opts->deb_start;
    budget.reproduction = make_reproduction_rules(pars, opts);
    budget.model = opts->deb;
    budget.feeding = opts->feeding;
    budget.reserve_density_max = pars->deb_p_Am / pars->deb_v;
    budget.length_heating_cm = pars->deb_p_T / pars->deb_p_M;
    budget.standard = allocation_of_kappa(pars, budget.reserve_density_max, pars->deb_kap, false);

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
    // a viviparous young develops unfed in its mother from the same egg: it must reach its birth
    // maturity, or the mother would stay pregnant
    f64 young[integrated_variable_count];
    if (is_viviparous(&budget) &&
        !integrate_egg_to(&budget, budget.egg_reserve_J, budget.reproduction.young_birth_maturity_J, young))
    {
        fail("DEB: the young never reach deb_young_birth_maturity_J = %g J: unfed, an egg of %g J runs out of "
             "reserve before (its maturity peaks and then falls)",
             budget.reproduction.young_birth_maturity_J, budget.egg_reserve_J);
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

// the powers of a step added to the flows (mobilisation, maintenance, growth, allocation, recycling)
static void add_powers(DebFlows *flows, const f64 *power)
{
    flows->mobilisation_J += power[DebPower_mobilisation];
    flows->somatic_maintenance_J += power[DebPower_somatic];
    flows->maturity_maintenance_J += power[DebPower_maturity_maintenance];
    flows->growth_J += power[DebPower_growth];
    flows->allocation_J += power[DebPower_allocation];
    flows->recycling_J += power[DebPower_recycling];
}

// Advances by tau physiological days; correction is the step's mean c_T (for ageing),
// temperature_C for romoli's kappa(T). Returns the step's totals.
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
        const BudgetPhase stage_now = budget_phase(budget, state);
        const AllocationRule allocation_rule = make_allocation_rule(budget, stage_maturity(state), temperature_C);
        f64 eaten = 0.0;
        const f64 assimilation = feeds(stage_now, &allocation_rule)
                                     ? assimilation_and_stomach(budget, state, h, foraging, food_f, &eaten)
                                     : 0.0;
        f64 y[DebVariable_count];
        variables_of_state(state, y);
        const BatchFilling filling = {has_batch(budget) && state->in_season && stage_now == BudgetPhase_adult &&
                                          !state->pregnant,
                                      state->season_fraction};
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
                                 budget_phase(budget, state) == BudgetPhase_adult);
        // puberty within the step: maturation beyond E_H^p goes to the buffer (kappa_R)
        if (stage_now == BudgetPhase_juvenile && state->maturity_J > pars->deb_E_Hp)
        {
            state->reproduction_J += pars->deb_kap_R * (state->maturity_J - pars->deb_E_Hp);
            state->maturity_J = pars->deb_E_Hp;
        }
        state->maturity_reached_J = maximum(state->maturity_reached_J, state->maturity_J);
        total.assimilation_J += assimilation * h;
        total.food_eaten_J += eaten;
        add_powers(&total, power);
    }
    if (budget_phase(budget, state) >= BudgetPhase_juvenile && state->length_cm > 0.0 &&
        scaled_reserve_density(budget, state->reserve_J, state->length_cm) < 0.1)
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
    const BudgetPhase stage_now = budget_phase(budget, state);
    const AllocationRule allocation_rule = make_allocation_rule(budget, stage_maturity(state), temperature_C);
    const f64 l2 = state->length_cm * state->length_cm;
    f64 assimilation = 0.0, eaten = 0.0;
    if (feeds(stage_now, &allocation_rule))
    {
        // p_A = {p_Am} f L^2 without a stomach; with one, kappa_X E_s / t_s (energy_budget.h)
        eaten = ingestion_J_d(budget, state->length_cm, foraging, food_f);
        if (budget->feeding != Feeding_direct)
        {
            eaten = stomach_intake_J_d(pars, state, eaten);
            assimilation = stomach_assimilation_J_d(budget, state, eaten);
        }
        else
        {
            assimilation = assimilation_of_food_eaten_J_d(pars, state->length_cm, foraging, food_f);
        }
    }
    // the batch filling only moves energy between buffers: the rates do not change
    f64 y[DebVariable_count];
    variables_of_state(state, y);
    const DebRates rates =
        deb_derivatives(budget, y, assimilation, stage_now, 1.0, &allocation_rule, &no_batch_filling, 0.0);
    DebFlows step = {};
    step.assimilation_J = assimilation;
    step.food_eaten_J = eaten;
    add_powers(&step, rates.power);
    step.reserve_change_J =
        rates.d[DebVariable_reserve] + rates.d[DebVariable_reproduction] + rates.d[DebVariable_batch];
    step.structure_change_cm3 = 3.0 * l2 * rates.d[DebVariable_length];
    step.mass =
        mass_fluxes(&budget->mass_balance, step.assimilation_J, step.reserve_change_J, step.structure_change_cm3);
    return step;
}

static DebFlows advance_budget_step(const EnergyBudget *budget, DebState *state, f64 day_of_year, f64 temperature_C,
                                    f64 hours, f64 tau_d, bool foraging, f64 correction, f64 food_f, bool can_spawn)
{
    update_breeding_season(&budget->reproduction, state, day_of_year, temperature_C, hours);
    const DebFlows flows = advance_energy_budget(budget, state, tau_d, foraging, correction, food_f, temperature_C);
    if (can_spawn)
    {
        spawn(budget, state);
    }
    return flows;
}

static bool spawn(const EnergyBudget *budget, DebState *state)
{
    return spawn(&budget->reproduction, state, budget->egg_reserve_J, budget_phase(budget, state) == BudgetPhase_adult);
}

static BudgetPhase budget_phase(const EnergyBudget *budget, const DebState *state)
{
    const f64 maturity = stage_maturity(state);
    if (maturity < budget->parameters.deb_E_Hb)
    {
        return BudgetPhase_embryo;
    }
    return maturity < budget->parameters.deb_E_Hp ? BudgetPhase_juvenile : BudgetPhase_adult;
}

static DebMasses deb_masses(const EnergyBudget *budget, const DebState *state)
{
    const Parameters *pars = &budget->parameters;
    const MassBalance *balance = &budget->mass_balance;
    DebMasses masses = {};
    // structure at body density, reserve at water density (Add-my-Pet)
    masses.structure_g =
        pars->body_density_kg_m3 / kg_m3_per_g_cm3 * state->length_cm * state->length_cm * state->length_cm;
    // reserve and buffers of reserve, and the stomach's food
    const f64 w_E = balance->molar_mass_reserve, w_X = balance->molar_mass_food;
    masses.reserve_g = wet_mass_g(state->reserve_J, pars->deb_mu_E, w_E, pars->deb_d_E);
    masses.reproduction_g =
        wet_mass_g(state->reproduction_J + state->batch_J + state->litter_J, pars->deb_mu_E, w_E, pars->deb_d_E);
    masses.stomach_g = wet_mass_g(state->stomach_J, pars->deb_mu_X, w_X, pars->deb_d_X);
    masses.total_g = masses.structure_g + masses.reserve_g + masses.reproduction_g + masses.stomach_g;
    return masses;
}

// c_T
// the initial state of deb_start
static DebState initial_deb_state(const EnergyBudget *budget)
{
    const Parameters *pars = &budget->parameters;
    DebState state = default_deb_state();
    state.season_fraction = budget->reproduction.season_fraction;
    switch (budget->start)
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
            state.length_cm = cbrt(pars->deb_structure_initial_cm3);
            state.reserve_J =
                pars->deb_reserve_scaled_initial * budget->reserve_density_max * pars->deb_structure_initial_cm3;
            state.maturity_J = isnan(pars->deb_maturity_initial_J) ? pars->deb_E_Hb : pars->deb_maturity_initial_J;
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
    if (budget->feeding != Feeding_direct && state.length_cm > 0.0)
    {
        update_satiation(pars, &state, state.stomach_J / stomach_capacity_J(pars, state.length_cm));
    }
    state.season_fraction = budget->reproduction.season_fraction;
    return state;
}

static EnergyBudget *set_up_budget(const Parameters *pars, const ModelOptions *opts, EnergyBudget *energy_budget,
                                   DebState *state)
{
    *state = default_deb_state();
    if (opts->deb == DebModel_none)
    {
        return 0;
    }
    *energy_budget = make_energy_budget(pars, opts);
    if (failed())
    {
        return 0;
    }
    *state = initial_deb_state(energy_budget);
    return energy_budget;
}

static f64 body_standard_mass_g(const Parameters *pars, const EnergyBudget *budget, const DebState *state)
{
    return carried_by_mother(budget, state) ? pars->standard_mass_g : deb_masses(budget, state).total_g;
}

static bool egg_stays_put(const EnergyBudget *budget, const DebState *state)
{
    return budget && budget_phase(budget, state) == BudgetPhase_embryo && !is_viviparous(budget);
}

static void add_deb_flows(DebFlows *sum, const DebFlows *add)
{
    sum->assimilation_J += add->assimilation_J;
    sum->food_eaten_J += add->food_eaten_J;
    sum->mobilisation_J += add->mobilisation_J;
    sum->somatic_maintenance_J += add->somatic_maintenance_J;
    sum->maturity_maintenance_J += add->maturity_maintenance_J;
    sum->growth_J += add->growth_J;
    sum->allocation_J += add->allocation_J;
    sum->recycling_J += add->recycling_J;
    sum->reserve_change_J += add->reserve_change_J;
    sum->structure_change_cm3 += add->structure_change_cm3;
    MassFluxes *mass = &sum->mass;
    mass->food_mol += add->mass.food_mol;
    mass->structure_mol += add->mass.structure_mol;
    mass->reserve_mol += add->mass.reserve_mol;
    mass->faeces_mol += add->mass.faeces_mol;
    mass->carbon_dioxide_mol += add->mass.carbon_dioxide_mol;
    mass->water_mol += add->mass.water_mol;
    mass->oxygen_mol += add->mass.oxygen_mol;
    mass->nitrogen_waste_mol += add->mass.nitrogen_waste_mol;
    mass->heat_J += add->mass.heat_J;
}

static f64 scaled_reserve_density(const EnergyBudget *budget, f64 reserve_J, f64 length_cm)
{
    return reserve_J / (budget->reserve_density_max * cube(length_cm));
}

static f64 wet_mass_g(f64 energy_J, f64 potential_J_mol, f64 molar_mass, f64 dry_fraction)
{
    return energy_J / potential_J_mol * molar_mass / dry_fraction * water_density_g_cm3;
}
