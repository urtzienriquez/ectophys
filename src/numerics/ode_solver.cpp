#include "ode_solver.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <assert.h>
#include <math.h>
#include <string.h>

#include "../base/profiler.h"

// Scaled RMS error norm (infinite if not finite), Hairer, Norsett and Wanner (1993) Eq. II.4.11:
//   err = sqrt( (1/n) sum_i (e_i / sc_i)^2 ),  sc_i = atol_i + rtol_i max(|y_i|, |y_new,i|)
// accepted when err <= 1
static f64 error_norm(const f64 *error, const f64 *y, const f64 *y_new, u64 n, const SolverOptions *options)
{
    f64 sum = 0.0;
    for (u64 i = 0; i < n; ++i)
    {
        const f64 scale =
            options->absolute_tolerance[i] + options->relative_tolerance[i] * maximum(fabs(y[i]), fabs(y_new[i]));
        sum += (error[i] / scale) * (error[i] / scale);
    }
    const f64 norm = sqrt(sum / (f64)n);
    return isfinite(norm) ? norm : INFINITY;
}

// Dormand-Prince error of order 5: h_new = h (1 / err)^(1/5)
const f64 dormand_prince_error_exponent = 1.0 / 5.0;

// Rodas4 error of order 4: h_new = h (1 / err)^(1/4)
const f64 rodas_error_exponent = 1.0 / 4.0;
// finite-difference increment for J: 1e-6 max(|y_j|, atol_j / rtol_j)
const f64 rodas_state_difference = 1.0e-6;

// automatic: stiffness h |lambda|, lambda the fastest rate of the system. Explicit steps are
// stable while h |lambda| < 3.3 (Dormand-Prince, Hairer and Wanner 1996, Sec. IV.2).
// To Rosenbrock at the boundary (tested every 15 steps); a switch back within 30 steps doubles
// the wait (up to 960), one that pays resets it.
const f64 to_implicit_above = 3.0;
const s32 first_explicit_steps_between_tests = 15;
const s32 max_explicit_steps_between_tests = 960;
// To Dormand-Prince when explicit steps would be cheaper for 15 steps in a row: Rosenbrock costs
// 6 + m + 1 evaluations (m columns of J, df/dt), so when h |lambda| < 3.3 (6 + m + 1) / 6
const f64 stability_boundary = 3.3;
const s32 implicit_steps_to_switch = 15;

static void evaluate(OdeIntegrator *integrator, f64 t, const f64 *y, f64 *rates);
// base-point data for a step of size h: f (rosenbrock: also J and df/dt)
static void start_at_base(OdeIntegrator *integrator, f64 h);
static void compute_jacobian(OdeIntegrator *integrator);     // rosenbrock: J at the base point
static void time_rate_for(OdeIntegrator *integrator, f64 h); // rosenbrock: df/dt at the base point
// trial step of size h into trial; returns the scaled error norm
static f64 attempt(OdeIntegrator *integrator, f64 h);
static f64 attempt_dormand_prince(OdeIntegrator *integrator, f64 h);
static f64 attempt_rosenbrock(OdeIntegrator *integrator, f64 h);
// automatic: the method of the next steps, from h |lambda|
static void choose_method(OdeIntegrator *integrator, f64 stiffness);
// automatic: an estimate of the largest |eigenvalue| of J (power iteration)
static f64 fastest_rate(OdeIntegrator *integrator);

static void evaluate(OdeIntegrator *integrator, f64 t, const f64 *y, f64 *rates)
{
    ++integrator->evaluations;
    integrator->derivatives(integrator->data, t, y, rates);
}

static void start_at_base(OdeIntegrator *integrator, f64 h)
{
    evaluate(integrator, integrator->base_time, integrator->state, integrator->rates);
    if (integrator->method != IntegrationMethod_rosenbrock)
    {
        return;
    }
    compute_jacobian(integrator);
    if (integrator->options.method == IntegrationMethod_automatic)
    {
        choose_method(integrator, h * fastest_rate(integrator));
        if (integrator->method != IntegrationMethod_rosenbrock)
        {
            return; // f is all an explicit step needs
        }
    }
    time_rate_for(integrator, h);
    integrator->step_factorised = 0.0; // must be factorised again
}

static void compute_jacobian(OdeIntegrator *integrator)
{
    TimeBlock("rosenbrock jacobian");
    // J_ij = (f_i(t, y + delta_j e_j) - f_i(t, y)) / delta_j, one column per coupled state
    const u64 n = integrator->state_count, m = integrator->coupled_count;
    f64 *moved = integrator->stage;
    f64 *rates = integrator->trial;
    for (u64 c = 0; c < m; ++c)
    {
        const u64 j = integrator->coupled[c];
        const f64 delta =
            rodas_state_difference * maximum(fabs(integrator->state[j]), integrator->options.absolute_tolerance[j] /
                                                                             integrator->options.relative_tolerance[j]);
        memcpy(moved, integrator->state, n * sizeof(f64));
        moved[j] += delta;
        evaluate(integrator, integrator->base_time, moved, rates);
        for (u64 i = 0; i < n; ++i)
        {
            integrator->jacobian[i * m + c] = (rates[i] - integrator->rates[i]) / delta;
        }
    }
}

static f64 vector_length(const f64 *x, u64 n)
{
    f64 sum = 0.0;
    for (u64 i = 0; i < n; ++i)
    {
        sum += x[i] * x[i];
    }
    return sqrt(sum);
}

static f64 fastest_rate(OdeIntegrator *integrator)
{
    // largest |eigenvalue| of J by power iteration (Golub and Van Loan 2013, Sec. 7.3.1),
    // v <- J v / ||J v||, in states scaled by sc_i = atol_i + rtol_i |y_i| so v = (1, ..., 1) weighs them alike
    const u64 m = integrator->coupled_count;
    f64 scale[max_ode_states], v[max_ode_states], w[max_ode_states];
    for (u64 c = 0; c < m; ++c)
    {
        const u64 j = integrator->coupled[c];
        scale[c] = integrator->options.absolute_tolerance[j] +
                   integrator->options.relative_tolerance[j] * fabs(integrator->state[j]);
        v[c] = 1.0;
    }
    f64 rate = 0.0;
    for (u64 iteration = 0; iteration < 20; ++iteration)
    {
        // w = J v scaled: J_rc sc_c / sc_r (same eigenvalues)
        for (u64 r = 0; r < m; ++r)
        {
            w[r] = 0.0;
            for (u64 c = 0; c < m; ++c)
            {
                w[r] += integrator->jacobian[integrator->coupled[r] * m + c] * scale[c] / scale[r] * v[c];
            }
        }
        const f64 previous = rate, length_w = vector_length(w, m);
        rate = length_w / vector_length(v, m);
        if (!(rate > 0.0))
        {
            rate = 0.0;
            break;
        }
        for (u64 r = 0; r < m; ++r)
        {
            v[r] = w[r] / length_w;
        }
        if (fabs(rate - previous) < 0.01 * rate)
        {
            break;
        }
    }
    return rate;
}

static void switch_method(OdeIntegrator *integrator, IntegrationMethod method)
{
    integrator->method = method;
    integrator->implicit_steps = integrator->short_implicit_steps = 0;
    integrator->needs_start = true;
}

static void choose_method(OdeIntegrator *integrator, f64 stiffness)
{
    if (integrator->method == IntegrationMethod_dormand_prince)
    {
        if (stiffness > to_implicit_above)
        {
            switch_method(integrator, IntegrationMethod_rosenbrock);
        }
        return;
    }
    // called at every Rosenbrock step
    ++integrator->implicit_steps;
    const f64 cost_ratio = (6.0 + (f64)integrator->coupled_count + 1.0) / 6.0;
    if (stiffness >= stability_boundary * cost_ratio)
    {
        integrator->short_implicit_steps = 0;
    }
    else if (++integrator->short_implicit_steps >= implicit_steps_to_switch)
    {
        const bool paid = integrator->implicit_steps > 2 * implicit_steps_to_switch;
        integrator->explicit_steps_between_tests =
            paid ? first_explicit_steps_between_tests
                 : minimum(2 * integrator->explicit_steps_between_tests, max_explicit_steps_between_tests);
        switch_method(integrator, IntegrationMethod_dormand_prince);
    }
}

static void time_rate_for(OdeIntegrator *integrator, f64 h)
{
    // df/dt at the base point, a forward difference as RODAS (Hairer and Wanner), whose delta =
    // sqrt(u max(1e-5, |t|)) assumes rates exact to the unit roundoff u. The rates carry the error of
    // the skin temperature solved in them (1e-9 C, skin_balance.cpp), up to about 1e-6 of a rate near
    // equilibrium: delta = sqrt(1e-6) h, so that it does not swamp the difference. (The mean slope
    // over the step, once taken for rates not smooth in time, such as soil uptake's sqrt(t), costs
    // the method two orders.)
    const f64 t = integrator->base_time;
    const f64 rate_accuracy = 1.0e-6;
    const f64 delta = sqrt(rate_accuracy) * h;
    f64 *rates = integrator->trial;
    evaluate(integrator, t + delta, integrator->state, rates);
    for (u64 i = 0; i < integrator->state_count; ++i)
    {
        integrator->time_rate[i] = (rates[i] - integrator->rates[i]) / delta;
    }
}

static f64 attempt(OdeIntegrator *integrator, f64 h)
{
    return integrator->method == IntegrationMethod_rosenbrock ? attempt_rosenbrock(integrator, h)
                                                              : attempt_dormand_prince(integrator, h);
}

static f64 attempt_dormand_prince(OdeIntegrator *integrator, f64 h)
{
    // Dormand-Prince 5(4) (Dormand and Prince 1980; Hairer et al. 1993 Table II.5.2):
    // k_j = f(t + c_j h, y + h sum_l a_jl k_l); y_new = y + h sum_j b_j k_j (b_j = a7j: k7 is the
    // next k1); e = h sum_j (b_j - b*_j) k_j
    const f64 c2 = 1.0 / 5.0, c3 = 3.0 / 10.0, c4 = 4.0 / 5.0, c5 = 8.0 / 9.0;
    const f64 a21 = 1.0 / 5.0;
    const f64 a31 = 3.0 / 40.0, a32 = 9.0 / 40.0;
    const f64 a41 = 44.0 / 45.0, a42 = -56.0 / 15.0, a43 = 32.0 / 9.0;
    const f64 a51 = 19372.0 / 6561.0, a52 = -25360.0 / 2187.0, a53 = 64448.0 / 6561.0, a54 = -212.0 / 729.0;
    const f64 a61 = 9017.0 / 3168.0, a62 = -355.0 / 33.0, a63 = 46732.0 / 5247.0, a64 = 49.0 / 176.0,
              a65 = -5103.0 / 18656.0;
    const f64 a71 = 35.0 / 384.0, a73 = 500.0 / 1113.0, a74 = 125.0 / 192.0, a75 = -2187.0 / 6784.0, a76 = 11.0 / 84.0;
    const f64 e1 = 71.0 / 57600.0, e3 = -71.0 / 16695.0, e4 = 71.0 / 1920.0, e5 = -17253.0 / 339200.0,
              e6 = 22.0 / 525.0, e7 = -1.0 / 40.0;
    const f64 *y = integrator->state;
    const f64 t = integrator->base_time;
    const u64 n = integrator->state_count;
    f64 *k1 = integrator->rates;
    f64 *k2 = integrator->k[1], *k3 = integrator->k[2], *k4 = integrator->k[3], *k5 = integrator->k[4],
        *k6 = integrator->k[5], *k7 = integrator->k[6];
    for (u64 i = 0; i < n; ++i)
    {
        integrator->stage[i] = y[i] + h * a21 * k1[i];
    }
    evaluate(integrator, t + c2 * h, integrator->stage, k2);
    for (u64 i = 0; i < n; ++i)
    {
        integrator->stage[i] = y[i] + h * (a31 * k1[i] + a32 * k2[i]);
    }
    evaluate(integrator, t + c3 * h, integrator->stage, k3);
    for (u64 i = 0; i < n; ++i)
    {
        integrator->stage[i] = y[i] + h * (a41 * k1[i] + a42 * k2[i] + a43 * k3[i]);
    }
    evaluate(integrator, t + c4 * h, integrator->stage, k4);
    for (u64 i = 0; i < n; ++i)
    {
        integrator->stage[i] = y[i] + h * (a51 * k1[i] + a52 * k2[i] + a53 * k3[i] + a54 * k4[i]);
    }
    evaluate(integrator, t + c5 * h, integrator->stage, k5);
    for (u64 i = 0; i < n; ++i)
    {
        integrator->stage[i] = y[i] + h * (a61 * k1[i] + a62 * k2[i] + a63 * k3[i] + a64 * k4[i] + a65 * k5[i]);
    }
    evaluate(integrator, t + h, integrator->stage, k6);
    for (u64 i = 0; i < n; ++i)
    {
        integrator->trial[i] = y[i] + h * (a71 * k1[i] + a73 * k3[i] + a74 * k4[i] + a75 * k5[i] + a76 * k6[i]);
    }
    evaluate(integrator, t + h, integrator->trial, k7);
    for (u64 i = 0; i < n; ++i)
    {
        integrator->error[i] = h * (e1 * k1[i] + e3 * k3[i] + e4 * k4[i] + e5 * k5[i] + e6 * k6[i] + e7 * k7[i]);
    }
    return error_norm(integrator->error, y, integrator->trial, integrator->state_count, &integrator->options);
}

// A Rosenbrock stage: k = E^-1 rhs, rhs given in k. The uncoupled states (zero J columns):
//   k_r / (gamma h) - sum_c J_rc k_c = rhs_r  ->  k_r = gamma h (rhs_r + sum_c J_rc k_c)
static void solve_stage(OdeIntegrator *integrator, f64 *k, f64 *coupled_k, f64 gamma, f64 h)
{
    const u64 n = integrator->state_count, m = integrator->coupled_count;
    for (u64 c = 0; c < m; ++c)
    {
        coupled_k[c] = k[integrator->coupled[c]];
    }
    lu_solve(&integrator->implicit_matrix, coupled_k);
    for (u64 c = 0; c < m; ++c)
    {
        k[integrator->coupled[c]] = coupled_k[c];
    }
    for (u64 r = 0; r < n; ++r)
    {
        if (integrator->is_coupled[r])
        {
            continue;
        }
        f64 sum = k[r];
        for (u64 c = 0; c < m; ++c)
        {
            sum += integrator->jacobian[r * m + c] * coupled_k[c];
        }
        k[r] = gamma * h * sum;
    }
}

static f64 attempt_rosenbrock(OdeIntegrator *integrator, f64 h)
{
    // Rodas4 (Hairer and Wanner 1996, Sec. IV.7; code RODAS, method 1), in the form of the code:
    //   E = I / (gamma h) - J,  E k_i = f(t + c_i h, Y_i) + h d_i df/dt + sum_{j<i} (C_ij / h) k_j,
    //   Y_i = y + sum_{j<i} a_ij k_j,  Y_6 = Y_5 + k5,  y_new = Y_6 + k6 (stiffly accurate; k6 is
    //   the error estimate)
    const f64 gamma = 0.25;
    const f64 c2 = 0.386, c3 = 0.21, c4 = 0.63;
    const f64 d1 = 0.25, d2 = -0.1043, d3 = 0.1035, d4 = -0.3620000000000023e-01;
    const f64 a21 = 0.1544000000000000e+01;
    const f64 a31 = 0.9466785280815826, a32 = 0.2557011698983284;
    const f64 a41 = 0.3314825187068521e+01, a42 = 0.2896124015972201e+01, a43 = 0.9986419139977817;
    const f64 a51 = 0.1221224509226641e+01, a52 = 0.6019134481288629e+01, a53 = 0.1253708332932087e+02,
              a54 = -0.6878860361058950;
    const f64 C21 = -0.5668800000000000e+01;
    const f64 C31 = -0.2430093356833875e+01, C32 = -0.2063599157091915;
    const f64 C41 = -0.1073529058151375, C42 = -0.9594562251023355e+01, C43 = -0.2047028614809616e+02;
    const f64 C51 = 0.7496443313967647e+01, C52 = -0.1024680431464352e+02, C53 = -0.3399990352819905e+02,
              C54 = 0.1170890893206160e+02;
    const f64 C61 = 0.8083246795921522e+01, C62 = -0.7981132988064893e+01, C63 = -0.3152159432874371e+02,
              C64 = 0.1631930543123136e+02, C65 = -0.6058818238834054e+01;
    const f64 *y = integrator->state;
    const f64 t = integrator->base_time;
    const u64 n = integrator->state_count, m = integrator->coupled_count;
    // factorised once per step size
    if (h != integrator->step_factorised)
    {
        f64 matrix[max_ode_states * max_ode_states];
        for (u64 r = 0; r < m; ++r)
        {
            for (u64 c = 0; c < m; ++c)
            {
                matrix[r * m + c] =
                    (r == c ? 1.0 / (gamma * h) : 0.0) - integrator->jacobian[integrator->coupled[r] * m + c];
            }
        }
        integrator->step_factorised = 0.0; // the old factors are overwritten: none until this succeeds
        lu_factorise(&integrator->implicit_matrix, matrix, m);
        if (failed()) // singular: factorised again at the next step size
        {
            return INFINITY;
        }
        integrator->step_factorised = h;
    }
    f64 coupled_k[max_ode_states]; // coupled states of a stage
    f64 *k1 = integrator->k[0], *k2 = integrator->k[1], *k3 = integrator->k[2], *k4 = integrator->k[3],
        *k5 = integrator->k[4], *k6 = integrator->k[5];
    const f64 *f = integrator->rates;
    const f64 *ft = integrator->time_rate;
    for (u64 i = 0; i < n; ++i)
    {
        k1[i] = f[i] + h * d1 * ft[i];
    }
    solve_stage(integrator, k1, coupled_k, gamma, h);
    for (u64 i = 0; i < n; ++i)
    {
        integrator->stage[i] = y[i] + a21 * k1[i];
    }
    evaluate(integrator, t + c2 * h, integrator->stage, k2);
    for (u64 i = 0; i < n; ++i)
    {
        k2[i] += h * d2 * ft[i] + C21 * k1[i] / h;
    }
    solve_stage(integrator, k2, coupled_k, gamma, h);
    for (u64 i = 0; i < n; ++i)
    {
        integrator->stage[i] = y[i] + a31 * k1[i] + a32 * k2[i];
    }
    evaluate(integrator, t + c3 * h, integrator->stage, k3);
    for (u64 i = 0; i < n; ++i)
    {
        k3[i] += h * d3 * ft[i] + (C31 * k1[i] + C32 * k2[i]) / h;
    }
    solve_stage(integrator, k3, coupled_k, gamma, h);
    for (u64 i = 0; i < n; ++i)
    {
        integrator->stage[i] = y[i] + a41 * k1[i] + a42 * k2[i] + a43 * k3[i];
    }
    evaluate(integrator, t + c4 * h, integrator->stage, k4);
    for (u64 i = 0; i < n; ++i)
    {
        k4[i] += h * d4 * ft[i] + (C41 * k1[i] + C42 * k2[i] + C43 * k3[i]) / h;
    }
    solve_stage(integrator, k4, coupled_k, gamma, h);
    for (u64 i = 0; i < n; ++i)
    {
        integrator->stage[i] = y[i] + a51 * k1[i] + a52 * k2[i] + a53 * k3[i] + a54 * k4[i];
    }
    evaluate(integrator, t + h, integrator->stage, k5);
    for (u64 i = 0; i < n; ++i)
    {
        k5[i] += (C51 * k1[i] + C52 * k2[i] + C53 * k3[i] + C54 * k4[i]) / h;
    }
    solve_stage(integrator, k5, coupled_k, gamma, h);
    for (u64 i = 0; i < n; ++i)
    {
        integrator->stage[i] += k5[i]; // Y_6, the embedded solution
    }
    evaluate(integrator, t + h, integrator->stage, k6);
    for (u64 i = 0; i < n; ++i)
    {
        k6[i] += (C61 * k1[i] + C62 * k2[i] + C63 * k3[i] + C64 * k4[i] + C65 * k5[i]) / h;
    }
    solve_stage(integrator, k6, coupled_k, gamma, h);
    for (u64 i = 0; i < n; ++i)
    {
        integrator->trial[i] = integrator->stage[i] + k6[i];
        integrator->error[i] = k6[i];
    }
    return error_norm(integrator->error, y, integrator->trial, integrator->state_count, &integrator->options);
}

static OdeIntegrator make_ode_integrator(DerivativeFunction *derivatives, StopFunction *stop_condition, void *data,
                                         const f64 *initial_state, u64 state_count, f64 start_time,
                                         const SolverOptions *options)
{
    // the callers' layouts (a run's state, the energy budget's) are within these by construction
    assert(state_count <= max_ode_states && options->coupled_state_count <= state_count);
    OdeIntegrator integrator = {};
    integrator.new_state = true;
    integrator.needs_start = true;
    integrator.explicit_steps_between_tests = first_explicit_steps_between_tests;
    integrator.derivatives = derivatives;
    integrator.stop_condition = stop_condition;
    integrator.data = data;
    integrator.options = *options;
    integrator.time = start_time;
    integrator.state_count = state_count;
    memcpy(integrator.state, initial_state, state_count * sizeof(f64));
    integrator.base_time = start_time;
    restart_step(&integrator);
    // automatic starts explicit
    integrator.method = integrator.options.method == IntegrationMethod_rosenbrock ? IntegrationMethod_rosenbrock
                                                                                  : IntegrationMethod_dormand_prince;
    const u64 n = state_count;
    if (integrator.options.method != IntegrationMethod_dormand_prince)
    {
        integrator.coupled_count = integrator.options.coupled_state_count;
        memcpy(integrator.coupled, integrator.options.coupled_states, integrator.coupled_count * sizeof(u64));
        if (integrator.coupled_count == 0)
        {
            for (u64 i = 0; i < n; ++i)
            {
                integrator.coupled[integrator.coupled_count++] = i;
            }
        }
        for (u64 c = 0; c < integrator.coupled_count; ++c)
        {
            const u64 j = integrator.coupled[c];
            assert(j < n && !integrator.is_coupled[j]); // each state once
            integrator.is_coupled[j] = true;
        }
    }
    return integrator;
}

static void restart_step(OdeIntegrator *integrator)
{
    integrator->step = minimum(integrator->options.initial_step, integrator->options.max_step);
}

static void derivatives_changed(OdeIntegrator *integrator)
{
    integrator->base_time = integrator->time;
    integrator->new_state = true;
    integrator->needs_start = true;
}

static void set_state(OdeIntegrator *integrator, const f64 *state)
{
    memcpy(integrator->state, state, integrator->state_count * sizeof(f64));
    derivatives_changed(integrator);
}

// A trial step: its error norm, infinite when its derivatives cannot be evaluated (an unphysical
// state of a too long step), the message kept in last_failure (sizeof(global_error.message)).
static f64 attempt_step(OdeIntegrator *integrator, f64 step_size, char *last_failure)
{
    const f64 norm = attempt(integrator, step_size);
    if (!failed())
    {
        return norm;
    }
    take_error(last_failure, sizeof(global_error.message));
    return INFINITY;
}

// A rejected step: the next one shorter, h_new = h max(0.2, 0.9 err^(-1/q)), q the order of the
// error estimate; false (an error) when it falls below the minimum step.
static bool reject_step(OdeIntegrator *integrator, f64 step_size, f64 norm, f64 exponent, const char *during,
                        const char *last_failure)
{
    --integrator->accepted_steps;
    ++integrator->rejected_steps;
    integrator->step = step_size * maximum(0.2, 0.9 * pow(norm, exponent));
    if (integrator->step >= integrator->options.min_step)
    {
        return true;
    }
    fail("integration step size fell below the minimum%s%s%s%s", during, last_failure[0] ? " (" : "", last_failure,
         last_failure[0] ? ")" : "");
    return false;
}

// The stop event at the end of a step of step_size, in state: the integration stops there.
static IntegrationOutcome take_event(OdeIntegrator *integrator, f64 step_size, const f64 *state)
{
    integrator->time += step_size;
    set_state(integrator, state);
    return IntegrationOutcome_event;
}

static IntegrationOutcome advance_to(OdeIntegrator *integrator, f64 target_time)
{
    TimeBlock("ode solver");
    if (failed()) // an error before the call is not that of a trial step (taken below)
    {
        return {};
    }
    if (integrator->new_state)
    {
        if (integrator->stop_condition(integrator->data, integrator->state) < 0.0)
        {
            return IntegrationOutcome_event;
        }
        integrator->new_state = false;
        // dormand_prince: f at the base point now
        if (integrator->method == IntegrationMethod_dormand_prince)
        {
            start_at_base(integrator, target_time - integrator->time);
            if (failed())
            {
                return {};
            }
            integrator->needs_start = false;
        }
    }
    f64 *h = &integrator->step;
    bool first_attempt = true;                            // first step after a target
    char last_failure[sizeof(global_error.message)] = {}; // of a trial step whose derivatives failed
    while (target_time - integrator->time > integrator->options.time_tolerance_s)
    {
        if (++integrator->accepted_steps + integrator->rejected_steps > integrator->options.max_step_count)
        {
            fail("integration exceeded the maximum number of steps");
            return {};
        }
        *h = minimum(*h, integrator->options.max_step);
        // the first step after a target is halved: the inputs change slope at the hourly rows
        if (first_attempt && integrator->method == IntegrationMethod_dormand_prince &&
            *h < target_time - integrator->time)
        {
            *h *= 0.5;
        }
        first_attempt = false;
        const bool shortened = *h >= target_time - integrator->time;
        const f64 step_size = shortened ? target_time - integrator->time : *h;
        if (integrator->needs_start)
        {
            start_at_base(integrator, step_size);
            if (failed())
            {
                return {};
            }
            integrator->needs_start = false;
        }
        const bool rosenbrock = integrator->method == IntegrationMethod_rosenbrock;
        const f64 exponent = -(rosenbrock ? rodas_error_exponent : dormand_prince_error_exponent);
        const f64 norm = attempt_step(integrator, step_size, last_failure);
        if (!(norm <= 1.0))
        {
            // a step past the stop event whose whole change is within the tolerance: the event, there (rates
            // that switch at the event spoil the error estimate of every step across it, however short)
            if (isfinite(norm) && integrator->stop_condition(integrator->data, integrator->trial) < 0.0)
            {
                for (u64 i = 0; i < integrator->state_count; ++i)
                {
                    integrator->stage[i] = integrator->trial[i] - integrator->state[i];
                }
                if (error_norm(integrator->stage, integrator->state, integrator->trial, integrator->state_count,
                               &integrator->options) <= 1.0)
                {
                    return take_event(integrator, step_size, integrator->trial);
                }
            }
            if (!reject_step(integrator, step_size, norm, exponent, "", last_failure))
            {
                return {};
            }
            continue;
        }
        // accepted: check the stop event inside this step
        const f64 stop_value = integrator->stop_condition(integrator->data, integrator->trial);
        if (stop_value < 0.0)
        {
            // Illinois method (regula falsi halving the weight of a retained end) in (0, step_size):
            //   h_trial = h_high - g_high (h_high - h_low) / (g_high - g_low); `high` stays on the stopped side
            f64 low = 0.0, high = step_size;
            f64 low_value = integrator->stop_condition(integrator->data, integrator->state), high_value = stop_value;
            const u64 n = integrator->state_count;
            f64 inside[max_ode_states]; // state at the high end
            memcpy(inside, integrator->trial, n * sizeof(f64));
            s32 retained = 0;     // +1: low retained, -1: high retained
            f64 inaccurate = 0.0; // error norm of a trial step that failed the error control
            for (u64 i = 0; i < 50 && high - low > 1.0e-6 * step_size; ++i)
            {
                f64 trial_size = high - high_value * (high - low) / (high_value - low_value);
                if (!(trial_size > low && trial_size < high))
                {
                    trial_size = 0.5 * (low + high);
                }
                const f64 trial_norm = attempt_step(integrator, trial_size, last_failure);
                // a trial step failing the error control (explicit through a stiff stretch) is not a state of
                // the body: reject the step and take it shorter
                if (!(trial_norm <= 1.0))
                {
                    inaccurate = trial_norm;
                    break;
                }
                const f64 value = integrator->stop_condition(integrator->data, integrator->trial);
                if (value < 0.0)
                {
                    high = trial_size;
                    high_value = value;
                    memcpy(inside, integrator->trial, n * sizeof(f64));
                    if (retained == 1)
                    {
                        low_value *= 0.5;
                    }
                    retained = 1;
                }
                else
                {
                    low = trial_size;
                    low_value = value;
                    if (retained == -1)
                    {
                        high_value *= 0.5;
                    }
                    retained = -1;
                }
            }
            if (inaccurate > 0.0)
            {
                if (!reject_step(integrator, step_size, inaccurate, exponent, ", locating an event", last_failure))
                {
                    return {};
                }
                continue;
            }
            return take_event(integrator, high, inside);
        }
        integrator->time = shortened ? target_time : integrator->time + step_size;
        memcpy(integrator->state, integrator->trial, integrator->state_count * sizeof(f64));
        integrator->base_time = integrator->time;
        // accepted: h_new = h min(5, max(0.2, 0.9 err^(-1/q)))
        const f64 factor = norm > 0.0 ? minimum(5.0, maximum(0.2, 0.9 * pow(norm, exponent))) : 5.0;
        if (rosenbrock)
        {
            ++integrator->rosenbrock_steps;
            integrator->needs_start = true; // f, J and df/dt at the new base point
        }
        else
        {
            // first same as last: next k1 is this k7
            memcpy(integrator->rates, integrator->k[6], integrator->state_count * sizeof(f64));
            // automatic: every 15 steps or more, the stiffness from J at the new base point
            if (integrator->options.method == IntegrationMethod_automatic &&
                ++integrator->explicit_steps_since_test >= integrator->explicit_steps_between_tests)
            {
                integrator->explicit_steps_since_test = 0;
                compute_jacobian(integrator);
                if (failed())
                {
                    return {};
                }
                choose_method(integrator, step_size * factor * fastest_rate(integrator));
            }
        }
        // after a shortened step, grow from the step the error control asked for
        *h = shortened ? maximum(*h, step_size * factor) : step_size * factor;
    }
    integrator->time = target_time;
    return IntegrationOutcome_reached_target;
}
