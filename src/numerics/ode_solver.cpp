#include "ode_solver.h"
#include "../core/types.h"
#include "../core/errors.h"

#include <math.h>
#include <string.h>

#include "../core/profiler.h"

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
const s32 explicit_steps_between_tests = 15;
const s32 most_explicit_steps_between_tests = 960;
// To Dormand-Prince when explicit steps would be cheaper for 15 steps in a row: Rosenbrock costs
// 6 + m + 1 evaluations (m columns of J, df/dt), so when h |lambda| < 3.3 (6 + m + 1) / 6
const f64 stability_boundary = 3.3;
const s32 implicit_steps_to_switch = 15;

static void evaluate(OdeIntegrator *s, f64 t, const f64 *y, f64 *rates);
// base-point data for a step of size h: f (rosenbrock: also J and df/dt)
static void start_at_base(OdeIntegrator *s, f64 h);
static void compute_jacobian(OdeIntegrator *s);     // rosenbrock: J at the base point
static void time_rate_for(OdeIntegrator *s, f64 h); // rosenbrock: df/dt for a step of size h
// trial step of size h into trial; returns the scaled error norm
static f64 attempt(OdeIntegrator *s, f64 h);
static f64 attempt_dormand_prince(OdeIntegrator *s, f64 h);
static f64 attempt_rosenbrock(OdeIntegrator *s, f64 h);
// automatic: the method of the next steps, from h |lambda|
static void choose_method(OdeIntegrator *s, f64 stiffness);
// rosenbrock: an upper bound of |lambda|, from J
static f64 fastest_rate(OdeIntegrator *s);

static void evaluate(OdeIntegrator *s, f64 t, const f64 *y, f64 *rates)
{
    ++s->evaluations;
    s->derivatives(s->data, t, y, rates);
}

static void start_at_base(OdeIntegrator *s, f64 h)
{
    evaluate(s, s->base_time, s->state, s->rates);
    if (s->method != IntegrationMethod_rosenbrock)
        return;
    compute_jacobian(s);
    if (s->options.method == IntegrationMethod_automatic)
    {
        choose_method(s, h * fastest_rate(s));
        if (s->method != IntegrationMethod_rosenbrock)
            return; // f is all an explicit step needs
    }
    time_rate_for(s, h);
    s->h_factorised = 0.0; // must be factorised again
}

static void compute_jacobian(OdeIntegrator *s)
{
    TimeBlock("rosenbrock jacobian");
    // J_ij = (f_i(t, y + delta_j e_j) - f_i(t, y)) / delta_j, one column per coupled state
    const u64 n = s->state_count, m = s->coupled_count;
    f64 *moved = s->stage;
    f64 *rates = s->trial;
    for (u64 c = 0; c < m; ++c)
    {
        const u64 j = s->coupled[c];
        const f64 delta = rodas_state_difference * maximum(fabs(s->state[j]), s->options.absolute_tolerance[j] /
                                                                                  s->options.relative_tolerance[j]);
        memcpy(moved, s->state, n * sizeof(f64));
        moved[j] += delta;
        evaluate(s, s->base_time, moved, rates);
        for (u64 i = 0; i < n; ++i)
            s->jacobian[i * m + c] = (rates[i] - s->rates[i]) / delta;
    }
}

static f64 vector_length(const f64 *x, u64 n)
{
    f64 sum = 0.0;
    for (u64 i = 0; i < n; ++i)
        sum += x[i] * x[i];
    return sqrt(sum);
}

static f64 fastest_rate(OdeIntegrator *s)
{
    // largest |eigenvalue| of J by power iteration (Golub and Van Loan 2013, Sec. 7.3.1),
    // v <- J v / ||J v||, in states scaled by sc_i = atol_i + rtol_i |y_i| so v = (1, ..., 1) weighs them alike
    const u64 m = s->coupled_count;
    TemporaryMemory temporary = begin_temporary_memory(s->arena);
    f64 *scale = push_array(s->arena, f64, m);
    f64 *v = push_array(s->arena, f64, m);
    f64 *w = push_array(s->arena, f64, m);
    for (u64 c = 0; c < m; ++c)
    {
        const u64 j = s->coupled[c];
        scale[c] = s->options.absolute_tolerance[j] + s->options.relative_tolerance[j] * fabs(s->state[j]);
        v[c] = 1.0;
    }
    f64 rate = 0.0;
    for (s32 iteration = 0; iteration < 20; ++iteration)
    {
        // w = J v scaled: J_rc sc_c / sc_r (same eigenvalues)
        for (u64 r = 0; r < m; ++r)
        {
            w[r] = 0.0;
            for (u64 c = 0; c < m; ++c)
                w[r] += s->jacobian[s->coupled[r] * m + c] * scale[c] / scale[r] * v[c];
        }
        const f64 previous = rate, length_w = vector_length(w, m);
        rate = length_w / vector_length(v, m);
        if (!(rate > 0.0))
        {
            rate = 0.0;
            break;
        }
        for (u64 r = 0; r < m; ++r)
            v[r] = w[r] / length_w;
        if (fabs(rate - previous) < 0.01 * rate)
            break;
    }
    end_temporary_memory(temporary);
    return rate;
}

static void switch_method(OdeIntegrator *s, IntegrationMethod method)
{
    s->method = method;
    s->implicit_steps = s->short_implicit_steps = 0;
    ++s->method_switches;
    s->needs_start = true;
}

static void choose_method(OdeIntegrator *s, f64 stiffness)
{
    if (s->method == IntegrationMethod_dormand_prince)
    {
        if (stiffness > to_implicit_above)
            switch_method(s, IntegrationMethod_rosenbrock);
        return;
    }
    // called at every Rosenbrock step
    ++s->implicit_steps;
    const f64 cost_ratio = (6.0 + (f64)s->coupled_count + 1.0) / 6.0;
    if (stiffness >= stability_boundary * cost_ratio)
    {
        s->short_implicit_steps = 0;
    }
    else if (++s->short_implicit_steps >= implicit_steps_to_switch)
    {
        const bool paid = s->implicit_steps > 2 * implicit_steps_to_switch;
        s->explicit_steps_between_tests =
            paid ? explicit_steps_between_tests
                 : minimum(2 * s->explicit_steps_between_tests, most_explicit_steps_between_tests);
        switch_method(s, IntegrationMethod_dormand_prince);
    }
}

static void time_rate_for(OdeIntegrator *s, f64 h)
{
    // df/dt as the mean slope over the step: some rates are not smooth in time (soil uptake goes
    // as sqrt(t))
    const f64 t = s->base_time;
    f64 *rates = s->trial;
    evaluate(s, t + h, s->state, rates);
    for (u64 i = 0; i < s->state_count; ++i)
        s->time_rate[i] = (rates[i] - s->rates[i]) / h;
    s->h_time_rate = h;
}

static f64 attempt(OdeIntegrator *s, f64 h)
{
    return s->method == IntegrationMethod_rosenbrock ? attempt_rosenbrock(s, h) : attempt_dormand_prince(s, h);
}

static f64 attempt_dormand_prince(OdeIntegrator *s, f64 h)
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
    const f64 *y = s->state;
    const f64 t = s->base_time;
    const u64 n = s->state_count;
    f64 *k1 = s->rates;
    f64 *k2 = s->k[1], *k3 = s->k[2], *k4 = s->k[3], *k5 = s->k[4], *k6 = s->k[5], *k7 = s->k[6];
    for (u64 i = 0; i < n; ++i)
        s->stage[i] = y[i] + h * a21 * k1[i];
    evaluate(s, t + c2 * h, s->stage, k2);
    for (u64 i = 0; i < n; ++i)
        s->stage[i] = y[i] + h * (a31 * k1[i] + a32 * k2[i]);
    evaluate(s, t + c3 * h, s->stage, k3);
    for (u64 i = 0; i < n; ++i)
        s->stage[i] = y[i] + h * (a41 * k1[i] + a42 * k2[i] + a43 * k3[i]);
    evaluate(s, t + c4 * h, s->stage, k4);
    for (u64 i = 0; i < n; ++i)
        s->stage[i] = y[i] + h * (a51 * k1[i] + a52 * k2[i] + a53 * k3[i] + a54 * k4[i]);
    evaluate(s, t + c5 * h, s->stage, k5);
    for (u64 i = 0; i < n; ++i)
        s->stage[i] = y[i] + h * (a61 * k1[i] + a62 * k2[i] + a63 * k3[i] + a64 * k4[i] + a65 * k5[i]);
    evaluate(s, t + h, s->stage, k6);
    for (u64 i = 0; i < n; ++i)
        s->trial[i] = y[i] + h * (a71 * k1[i] + a73 * k3[i] + a74 * k4[i] + a75 * k5[i] + a76 * k6[i]);
    evaluate(s, t + h, s->trial, k7);
    for (u64 i = 0; i < n; ++i)
        s->error[i] = h * (e1 * k1[i] + e3 * k3[i] + e4 * k4[i] + e5 * k5[i] + e6 * k6[i] + e7 * k7[i]);
    return error_norm(s->error, y, s->trial, s->state_count, &s->options);
}

// A Rosenbrock stage: k = E^-1 rhs, rhs given in k. The uncoupled states (zero J columns):
//   k_r / (gamma h) - sum_c J_rc k_c = rhs_r  ->  k_r = gamma h (rhs_r + sum_c J_rc k_c)
static void solve_stage(OdeIntegrator *s, f64 *k, f64 *coupled_k, f64 gamma, f64 h)
{
    const u64 n = s->state_count, m = s->coupled_count;
    for (u64 c = 0; c < m; ++c)
        coupled_k[c] = k[s->coupled[c]];
    lu_solve(&s->implicit_matrix, coupled_k);
    for (u64 c = 0; c < m; ++c)
        k[s->coupled[c]] = coupled_k[c];
    for (u64 r = 0; r < n; ++r)
    {
        if (s->is_coupled[r])
            continue;
        f64 sum = k[r];
        for (u64 c = 0; c < m; ++c)
            sum += s->jacobian[r * m + c] * coupled_k[c];
        k[r] = gamma * h * sum;
    }
}

static f64 attempt_rosenbrock(OdeIntegrator *s, f64 h)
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
    const f64 *y = s->state;
    const f64 t = s->base_time;
    const u64 n = s->state_count, m = s->coupled_count;
    // df/dt again for another step size
    if (h != s->h_time_rate)
        time_rate_for(s, h);
    // factorised once per step size
    TemporaryMemory temporary = begin_temporary_memory(s->arena);
    if (h != s->h_factorised)
    {
        f64 *matrix = push_array(s->arena, f64, m * m);
        for (u64 r = 0; r < m; ++r)
        {
            for (u64 c = 0; c < m; ++c)
            {
                matrix[r * m + c] = (r == c ? 1.0 / (gamma * h) : 0.0) - s->jacobian[s->coupled[r] * m + c];
            }
        }
        lu_factorise(&s->implicit_matrix, matrix, m);
        if (!failed()) // singular: factorised again at the next step size
            s->h_factorised = h;
    }
    f64 *coupled_k = push_array(s->arena, f64, m); // coupled states of a stage
    f64 *k1 = s->k[0], *k2 = s->k[1], *k3 = s->k[2], *k4 = s->k[3], *k5 = s->k[4], *k6 = s->k[5];
    const f64 *f = s->rates;
    const f64 *ft = s->time_rate;
    for (u64 i = 0; i < n; ++i)
        k1[i] = f[i] + h * d1 * ft[i];
    solve_stage(s, k1, coupled_k, gamma, h);
    for (u64 i = 0; i < n; ++i)
        s->stage[i] = y[i] + a21 * k1[i];
    evaluate(s, t + c2 * h, s->stage, k2);
    for (u64 i = 0; i < n; ++i)
        k2[i] += h * d2 * ft[i] + C21 * k1[i] / h;
    solve_stage(s, k2, coupled_k, gamma, h);
    for (u64 i = 0; i < n; ++i)
        s->stage[i] = y[i] + a31 * k1[i] + a32 * k2[i];
    evaluate(s, t + c3 * h, s->stage, k3);
    for (u64 i = 0; i < n; ++i)
        k3[i] += h * d3 * ft[i] + (C31 * k1[i] + C32 * k2[i]) / h;
    solve_stage(s, k3, coupled_k, gamma, h);
    for (u64 i = 0; i < n; ++i)
        s->stage[i] = y[i] + a41 * k1[i] + a42 * k2[i] + a43 * k3[i];
    evaluate(s, t + c4 * h, s->stage, k4);
    for (u64 i = 0; i < n; ++i)
        k4[i] += h * d4 * ft[i] + (C41 * k1[i] + C42 * k2[i] + C43 * k3[i]) / h;
    solve_stage(s, k4, coupled_k, gamma, h);
    for (u64 i = 0; i < n; ++i)
        s->stage[i] = y[i] + a51 * k1[i] + a52 * k2[i] + a53 * k3[i] + a54 * k4[i];
    evaluate(s, t + h, s->stage, k5);
    for (u64 i = 0; i < n; ++i)
        k5[i] += (C51 * k1[i] + C52 * k2[i] + C53 * k3[i] + C54 * k4[i]) / h;
    solve_stage(s, k5, coupled_k, gamma, h);
    for (u64 i = 0; i < n; ++i)
        s->stage[i] += k5[i]; // Y_6, the embedded solution
    evaluate(s, t + h, s->stage, k6);
    for (u64 i = 0; i < n; ++i)
        k6[i] += (C61 * k1[i] + C62 * k2[i] + C63 * k3[i] + C64 * k4[i] + C65 * k5[i]) / h;
    solve_stage(s, k6, coupled_k, gamma, h);
    for (u64 i = 0; i < n; ++i)
    {
        s->trial[i] = s->stage[i] + k6[i];
        s->error[i] = k6[i];
    }
    end_temporary_memory(temporary);
    return error_norm(s->error, y, s->trial, s->state_count, &s->options);
}

static OdeIntegrator make_ode_integrator(DerivativeFunction *derivatives, StopFunction *stop_condition, void *data,
                                         const f64 *initial_state, u64 state_count, f64 start_time,
                                         const SolverOptions *options, Arena *arena)
{
    OdeIntegrator s = {};
    if (state_count > ode_states_most)
    {
        fail("an integration of more than %d states", (s32)ode_states_most);
        return {};
    }
    s.arena = arena;
    s.new_state = true;
    s.needs_start = true;
    s.explicit_steps_between_tests = 15;
    s.derivatives = derivatives;
    s.stop_condition = stop_condition;
    s.data = data;
    s.options = *options;
    s.time = start_time;
    s.state_count = state_count;
    memcpy(s.state, initial_state, state_count * sizeof(f64));
    s.base_time = start_time;
    s.step = minimum(s.options.initial_step, s.options.maximum_step);
    // automatic starts explicit
    s.method = s.options.method == IntegrationMethod_rosenbrock ? IntegrationMethod_rosenbrock
                                                                : IntegrationMethod_dormand_prince;
    const u64 n = state_count;
    if (s.options.method != IntegrationMethod_dormand_prince)
    {
        s.coupled_count = s.options.coupled_state_count;
        memcpy(s.coupled, s.options.coupled_states, s.coupled_count * sizeof(u64));
        if (s.coupled_count == 0)
        {
            for (u64 i = 0; i < n; ++i)
                s.coupled[s.coupled_count++] = i;
        }
        for (u64 c = 0; c < s.coupled_count; ++c)
        {
            const u64 j = s.coupled[c];
            if (j >= n)
            {
                fail("coupled_states: no such state");
                return {};
            }
            s.is_coupled[j] = 1;
        }
    }
    return s;
}

static void restart_step(OdeIntegrator *s)
{
    s->step = minimum(s->options.initial_step, s->options.maximum_step);
}

static void set_state(OdeIntegrator *s, const f64 *state)
{
    memcpy(s->state, state, s->state_count * sizeof(f64));
    s->base_time = s->time;
    s->new_state = true;
    s->needs_start = true;
}

static IntegrationOutcome advance_to(OdeIntegrator *s, f64 target)
{
    TimeBlock("ode solver");
    if (s->new_state)
    {
        if (s->stop_condition(s->data, s->state) < 0.0)
            return IntegrationOutcome_event;
        s->new_state = false;
        // dormand_prince: f at the base point now
        if (s->method == IntegrationMethod_dormand_prince)
        {
            start_at_base(s, target - s->time);
            if (failed())
                return {};
            s->needs_start = false;
        }
    }
    f64 *h = &s->step;
    bool first_attempt = true;                            // first step after a target
    char last_failure[sizeof(global_error.message)] = {}; // of a trial step whose derivatives failed
    while (target - s->time > s->options.time_tolerance)
    {
        if (++s->accepted_steps + s->rejected_steps > s->options.maximum_steps)
        {
            fail("integration exceeded the maximum number of steps");
            return {};
        }
        *h = minimum(*h, s->options.maximum_step);
        // the first step after a target is halved: the inputs change slope at the hourly rows
        if (first_attempt && s->method == IntegrationMethod_dormand_prince && *h < target - s->time)
            *h *= 0.5;
        first_attempt = false;
        const bool shortened = *h >= target - s->time;
        const f64 step_size = shortened ? target - s->time : *h;
        if (s->needs_start)
        {
            start_at_base(s, step_size);
            if (failed())
                return {};
            s->needs_start = false;
        }
        const bool rosenbrock = s->method == IntegrationMethod_rosenbrock;
        const f64 exponent = -(rosenbrock ? rodas_error_exponent : dormand_prince_error_exponent);
        f64 norm = attempt(s, step_size);
        if (failed())
        {
            // derivatives not evaluable (an unphysical state of a too long step): shorten, keep the message
            norm = INFINITY;
            take_error(last_failure, sizeof(last_failure));
        }
        if (!(norm <= 1.0))
        {
            --s->accepted_steps;
            ++s->rejected_steps;
            // rejected: h_new = h max(0.2, 0.9 err^(-1/q)), q the order of the error estimate
            *h = step_size * maximum(0.2, 0.9 * pow(norm, exponent));
            if (*h < s->options.minimum_step)
            {
                fail("integration step size fell below the minimum%s%s%s", last_failure[0] ? " (" : "", last_failure,
                     last_failure[0] ? ")" : "");
                return {};
            }
            continue;
        }
        // accepted: check the stop event inside this step
        const f64 stop_value = s->stop_condition(s->data, s->trial);
        if (stop_value < 0.0)
        {
            // Illinois method (regula falsi halving the weight of a retained end) in (0, step_size):
            //   h_trial = h_high - g_high (h_high - h_low) / (g_high - g_low); `high` stays on the stopped side
            f64 low = 0.0, high = step_size;
            f64 low_value = s->stop_condition(s->data, s->state), high_value = stop_value;
            TemporaryMemory temporary = begin_temporary_memory(s->arena);
            const u64 n = s->state_count;
            f64 *inside = push_array(s->arena, f64, n); // state at the high end
            memcpy(inside, s->trial, n * sizeof(f64));
            s32 retained = 0;     // +1: low retained, -1: high retained
            f64 inaccurate = 0.0; // error norm of a trial step that failed the error control
            for (s32 i = 0; i < 50 && high - low > 1.0e-6 * step_size; ++i)
            {
                f64 trial_size = high - high_value * (high - low) / (high_value - low_value);
                if (!(trial_size > low && trial_size < high))
                    trial_size = 0.5 * (low + high);
                f64 trial_norm = attempt(s, trial_size);
                if (failed())
                {
                    trial_norm = INFINITY;
                    take_error(last_failure, sizeof(last_failure));
                }
                // a trial step failing the error control (explicit through a stiff stretch) is not a state of
                // the body: reject the step and take it shorter
                if (!(trial_norm <= 1.0))
                {
                    inaccurate = trial_norm;
                    break;
                }
                const f64 value = s->stop_condition(s->data, s->trial);
                if (value < 0.0)
                {
                    high = trial_size;
                    high_value = value;
                    memcpy(inside, s->trial, n * sizeof(f64));
                    if (retained == 1)
                        low_value *= 0.5;
                    retained = 1;
                }
                else
                {
                    low = trial_size;
                    low_value = value;
                    if (retained == -1)
                        high_value *= 0.5;
                    retained = -1;
                }
                if (value == 0.0)
                    break;
            }
            if (inaccurate > 0.0)
            {
                end_temporary_memory(temporary);
                --s->accepted_steps;
                ++s->rejected_steps;
                *h = step_size * maximum(0.2, 0.9 * pow(inaccurate, exponent));
                if (*h < s->options.minimum_step)
                {
                    fail("integration step size fell below the minimum, locating an event%s%s%s",
                         last_failure[0] ? " (" : "", last_failure, last_failure[0] ? ")" : "");
                    return {};
                }
                continue;
            }
            s->time += high;
            memcpy(s->state, inside, n * sizeof(f64));
            end_temporary_memory(temporary);
            s->base_time = s->time;
            s->new_state = true;
            s->needs_start = true;
            return IntegrationOutcome_event;
        }
        s->time = shortened ? target : s->time + step_size;
        memcpy(s->state, s->trial, s->state_count * sizeof(f64));
        s->base_time = s->time;
        // accepted: h_new = h min(5, max(0.2, 0.9 err^(-1/q)))
        const f64 factor = norm > 0.0 ? minimum(5.0, maximum(0.2, 0.9 * pow(norm, exponent))) : 5.0;
        if (rosenbrock)
        {
            ++s->rosenbrock_steps;
            s->needs_start = true; // f, J and df/dt at the new base point
        }
        else
        {
            // first same as last: next k1 is this k7
            memcpy(s->rates, s->k[6], s->state_count * sizeof(f64));
            // automatic: every 15 steps or more, the stiffness from J at the new base point
            if (s->options.method == IntegrationMethod_automatic &&
                ++s->explicit_steps_since_test >= s->explicit_steps_between_tests)
            {
                s->explicit_steps_since_test = 0;
                compute_jacobian(s);
                if (failed())
                    return {};
                choose_method(s, step_size * factor * fastest_rate(s));
            }
        }
        // after a shortened step, grow from the step the error control asked for
        *h = shortened ? maximum(*h, step_size * factor) : step_size * factor;
    }
    s->time = target;
    return IntegrationOutcome_reached_target;
}
