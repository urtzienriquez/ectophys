#include "ode_solver.h"
#include "../core/types.h"
#include "../core/errors.h"

#include <math.h>
#include <string>
#include <vector>

#include "../core/profiler.h"

// Scaled RMS norm of an error estimate (infinite if not finite, so the step is rejected),
// Hairer, Norsett and Wanner (1993) Eq. II.4.11:
//   err = sqrt( (1/n) sum_i (e_i / sc_i)^2 ),  sc_i = atol_i + rtol_i max(|y_i|, |y_new,i|)
// a step is accepted when err <= 1
static f64 error_norm(const std::vector<f64> *error, const std::vector<f64> *y, const std::vector<f64> *y_new,
                      const SolverOptions *options)
{
    f64 sum = 0.0;
    for (u64 i = 0; i < y->size(); ++i)
    {
        const f64 scale =
            options->absolute_tolerance[i] + options->relative_tolerance[i] * maximum(fabs((*y)[i]), fabs((*y_new)[i]));
        sum += ((*error)[i] / scale) * ((*error)[i] / scale);
    }
    const f64 norm = sqrt(sum / (f64)y->size());
    return isfinite(norm) ? norm : INFINITY;
}

// the error estimate of Dormand-Prince is of order 5 in h: h_new = h (1 / err)^(1/5)
const f64 dormand_prince_error_exponent = 1.0 / 5.0;

// the error estimate of Rodas4 is of order 4 in h: h_new = h (1 / err)^(1/4)
const f64 rodas_error_exponent = 1.0 / 4.0;
// the differences that give J: a state y_j is moved by 1e-6 max(|y_j|, atol_j / rtol_j)
const f64 rodas_state_difference = 1.0e-6;

// automatic: the stiffness of a step of size h is h |lambda|, lambda the rate of the
// fastest part of the system (the inverse of its shortest time constant). Explicit steps are
// stable while h |lambda| < 3.3, the stability boundary of Dormand-Prince on the negative
// real axis (Hairer and Wanner 1996, Sec. IV.2).
// Dormand-Prince -> Rosenbrock when the explicit steps are at the boundary (tested every 15
// steps, from the Jacobian of that moment). A switch that does not pay, back within 30
// steps, doubles the wait before the next test (up to 960 steps); one that pays resets it.
const f64 to_implicit_above = 3.0;
const s32 explicit_steps_between_tests = 15;
const s32 most_explicit_steps_between_tests = 960;
// Rosenbrock -> Dormand-Prince when explicit steps, as long as the boundary allows, would
// cover the time for fewer evaluations, in 15 steps in a row: a Rosenbrock step costs
// 6 + m + 1 evaluations (stages, the m columns of J, df/dt), an explicit one 6, so when
//   h |lambda| < 3.3 (6 + m + 1) / 6
const f64 stability_boundary = 3.3;
const s32 implicit_steps_to_switch = 15;

// the step machinery, in the order a step uses it
static void evaluate(OdeIntegrator *s, f64 t, const std::vector<f64> *y, std::vector<f64> *rates);
// what a step of size h needs at its base point: f (and for rosenbrock the Jacobian and df/dt)
static void start_at_base(OdeIntegrator *s, f64 h);
static void compute_jacobian(OdeIntegrator *s);     // rosenbrock: J at the base point
static void time_rate_for(OdeIntegrator *s, f64 h); // rosenbrock: df/dt at the base point, for a step of size h
// trial step of size h from the base point, into trial; returns the scaled error norm
static f64 attempt(OdeIntegrator *s, f64 h);
static f64 attempt_dormand_prince(OdeIntegrator *s, f64 h);
static f64 attempt_rosenbrock(OdeIntegrator *s, f64 h);
// automatic: the method of the next steps, from the stiffness h |lambda| of a step of size h
static void choose_method(OdeIntegrator *s, f64 stiffness);
// rosenbrock: an upper bound of the fastest rate |lambda| of the system, from J
static f64 fastest_rate(OdeIntegrator *s);

static void evaluate(OdeIntegrator *s, f64 t, const std::vector<f64> *y, std::vector<f64> *rates)
{
    ++s->evaluations;
    s->derivatives(s->data, t, y, rates);
}

static void start_at_base(OdeIntegrator *s, f64 h)
{
    evaluate(s, s->base_time, &s->state, &s->rates);
    if (s->method != IntegrationMethod_rosenbrock)
        return;
    compute_jacobian(s);
    if (s->options.method == IntegrationMethod_automatic)
    {
        choose_method(s, h * fastest_rate(s));
        if (s->method != IntegrationMethod_rosenbrock)
            return; // f is all the explicit step needs
    }
    time_rate_for(s, h);
    s->h_factorised = 0.0; // the matrix of the step must be factorised again
}

static void compute_jacobian(OdeIntegrator *s)
{
    TimeBlock("rosenbrock jacobian");
    // J_ij = df_i/dy_j at the base point by forward differences, one column per coupled state:
    //   J_ij = (f_i(t, y + delta_j e_j) - f_i(t, y)) / delta_j
    const u64 n = s->state.size(), m = s->coupled.size();
    std::vector<f64> &moved = s->stage;
    std::vector<f64> &rates = s->trial;
    for (u64 c = 0; c < m; ++c)
    {
        const u64 j = s->coupled[c];
        const f64 delta = rodas_state_difference * maximum(fabs(s->state[j]), s->options.absolute_tolerance[j] /
                                                                                  s->options.relative_tolerance[j]);
        moved = s->state;
        moved[j] += delta;
        evaluate(s, s->base_time, &moved, &rates);
        for (u64 i = 0; i < n; ++i)
            s->jacobian[i * m + c] = (rates[i] - s->rates[i]) / delta;
    }
}

// the Euclidean length of a vector of n values
static f64 vector_length(const f64 *x, u64 n)
{
    f64 sum = 0.0;
    for (u64 i = 0; i < n; ++i)
        sum += x[i] * x[i];
    return sqrt(sum);
}

static f64 fastest_rate(OdeIntegrator *s)
{
    // the largest |eigenvalue| of J over the coupled states (those of the other states are 0),
    // by power iteration (Golub and Van Loan 2013, Sec. 7.3.1): v <- J v / ||J v||, with
    // |lambda| = ||J v|| / ||v||; the states scaled by sc_i = atol_i + rtol_i |y_i|, as in the
    // error control, so that the start v = (1, ..., 1) weighs them alike
    const u64 m = s->coupled.size();
    TemporaryMemory temporary = begin_temporary_memory(&s->scratch);
    f64 *scale = push_array(&s->scratch, f64, m);
    f64 *v = push_array(&s->scratch, f64, m);
    f64 *w = push_array(&s->scratch, f64, m);
    for (u64 c = 0; c < m; ++c)
    {
        const u64 j = s->coupled[c];
        scale[c] = s->options.absolute_tolerance[j] + s->options.relative_tolerance[j] * fabs(s->state[j]);
        v[c] = 1.0;
    }
    f64 rate = 0.0;
    for (s32 iteration = 0; iteration < 20; ++iteration)
    {
        // w = J v in the scaled states (J_rc sc_c / sc_r, which has the eigenvalues of J)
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
    // a Rosenbrock step (this is called at every one)
    ++s->implicit_steps;
    const f64 cost_ratio = (6.0 + (f64)s->coupled.size() + 1.0) / 6.0;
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
    // df/dt as the mean slope over the step, (f(t + h, y) - f(t, y)) / h: the environment is
    // linear in time within a step (steps never cross an input time), but some rates are not
    // smooth in time, as the soil uptake after contact, which goes as sqrt(t), and their
    // slope at t would not stand for the step
    const f64 t = s->base_time;
    std::vector<f64> &rates = s->trial;
    evaluate(s, t + h, &s->state, &rates);
    for (u64 i = 0; i < s->state.size(); ++i)
        s->time_rate[i] = (rates[i] - s->rates[i]) / h;
    s->h_time_rate = h;
}

static f64 attempt(OdeIntegrator *s, f64 h)
{
    return s->method == IntegrationMethod_rosenbrock ? attempt_rosenbrock(s, h) : attempt_dormand_prince(s, h);
}

static f64 attempt_dormand_prince(OdeIntegrator *s, f64 h)
{
    // Dormand-Prince 5(4) coefficients (Dormand and Prince 1980; Hairer et al. 1993 Table
    // II.5.2): stages k_j = f(t + c_j h, y + h sum_l a_jl k_l); the 5th-order solution is
    // y_new = y + h sum_j b_j k_j (b_j = a7j, so k7 is the first stage of the next step), and
    // the error estimate e = h sum_j (b_j - b*_j) k_j with the 4th-order weights b*_j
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
    const std::vector<f64> &y = s->state;
    const f64 t = s->base_time;
    const u64 n = y.size();
    std::vector<f64> &k1 = s->rates;
    std::vector<f64> &k2 = s->k[1], &k3 = s->k[2], &k4 = s->k[3], &k5 = s->k[4], &k6 = s->k[5], &k7 = s->k[6];
    for (u64 i = 0; i < n; ++i)
        s->stage[i] = y[i] + h * a21 * k1[i];
    evaluate(s, t + c2 * h, &s->stage, &k2);
    for (u64 i = 0; i < n; ++i)
        s->stage[i] = y[i] + h * (a31 * k1[i] + a32 * k2[i]);
    evaluate(s, t + c3 * h, &s->stage, &k3);
    for (u64 i = 0; i < n; ++i)
        s->stage[i] = y[i] + h * (a41 * k1[i] + a42 * k2[i] + a43 * k3[i]);
    evaluate(s, t + c4 * h, &s->stage, &k4);
    for (u64 i = 0; i < n; ++i)
        s->stage[i] = y[i] + h * (a51 * k1[i] + a52 * k2[i] + a53 * k3[i] + a54 * k4[i]);
    evaluate(s, t + c5 * h, &s->stage, &k5);
    for (u64 i = 0; i < n; ++i)
        s->stage[i] = y[i] + h * (a61 * k1[i] + a62 * k2[i] + a63 * k3[i] + a64 * k4[i] + a65 * k5[i]);
    evaluate(s, t + h, &s->stage, &k6);
    for (u64 i = 0; i < n; ++i)
        s->trial[i] = y[i] + h * (a71 * k1[i] + a73 * k3[i] + a74 * k4[i] + a75 * k5[i] + a76 * k6[i]);
    evaluate(s, t + h, &s->trial, &k7);
    for (u64 i = 0; i < n; ++i)
        s->error[i] = h * (e1 * k1[i] + e3 * k3[i] + e4 * k4[i] + e5 * k5[i] + e6 * k6[i] + e7 * k7[i]);
    return error_norm(&s->error, &y, &s->trial, &s->options);
}

// One stage of a Rosenbrock step: k = E^-1 rhs, with rhs = f(t + c h, Y) + h d df/dt +
// sum_j (C_j / h) k_j given in `k` on entry. The coupled states solve E k = rhs; the other
// states, whose columns of J are zero, follow from them:
//   k_r / (gamma h) - sum_c J_rc k_c = rhs_r  ->  k_r = gamma h (rhs_r + sum_c J_rc k_c)
static void solve_stage(OdeIntegrator *s, std::vector<f64> *k, f64 *coupled_k, f64 gamma, f64 h)
{
    const u64 n = s->state.size(), m = s->coupled.size();
    for (u64 c = 0; c < m; ++c)
        coupled_k[c] = (*k)[s->coupled[c]];
    lu_solve(&s->implicit_matrix, coupled_k);
    for (u64 c = 0; c < m; ++c)
        (*k)[s->coupled[c]] = coupled_k[c];
    for (u64 r = 0; r < n; ++r)
    {
        if (s->is_coupled[r])
            continue;
        f64 sum = (*k)[r];
        for (u64 c = 0; c < m; ++c)
            sum += s->jacobian[r * m + c] * coupled_k[c];
        (*k)[r] = gamma * h * sum;
    }
}

static f64 attempt_rosenbrock(OdeIntegrator *s, f64 h)
{
    // Rodas4 coefficients (Hairer and Wanner 1996, Sec. IV.7; their code RODAS, method 1), in
    // the form of the code. With gamma, the matrix of the step and the Jacobian J = df/dy,
    //   E = I / (gamma h) - J,
    // stage i solves
    //   E k_i = f(t + c_i h, Y_i) + h d_i df/dt + sum_{j<i} (C_ij / h) k_j,
    //   Y_i = y + sum_{j<i} a_ij k_j,
    // with Y_5 = y + a51 k1 + ... + a54 k4 at t + h and Y_6 = Y_5 + k5 (d5 = d6 = 0). The
    // method is stiffly accurate: y_new = Y_6 + k6, of order 4, and k6 is the error estimate
    // (y_new less the embedded solution Y_6 of order 3).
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
    const std::vector<f64> &y = s->state;
    const f64 t = s->base_time;
    const u64 n = y.size(), m = s->coupled.size();
    // df/dt again for a step of another size (after a rejected step, or at an event)
    if (h != s->h_time_rate)
        time_rate_for(s, h);
    // E = I / (gamma h) - J over the coupled states, factorised once for each step size
    TemporaryMemory temporary = begin_temporary_memory(&s->scratch);
    if (h != s->h_factorised)
    {
        f64 *matrix = push_array(&s->scratch, f64, m * m);
        for (u64 r = 0; r < m; ++r)
        {
            for (u64 c = 0; c < m; ++c)
            {
                matrix[r * m + c] = (r == c ? 1.0 / (gamma * h) : 0.0) - s->jacobian[s->coupled[r] * m + c];
            }
        }
        lu_factorise(&s->implicit_matrix, matrix, m);
        if (!failed()) // a singular matrix is factorised again at the next step size
            s->h_factorised = h;
    }
    f64 *coupled_k = push_array(&s->scratch, f64, m); // the coupled states of a stage (solve_stage)
    std::vector<f64> &k1 = s->k[0], &k2 = s->k[1], &k3 = s->k[2], &k4 = s->k[3], &k5 = s->k[4], &k6 = s->k[5];
    const std::vector<f64> &f = s->rates;
    const std::vector<f64> &ft = s->time_rate;
    for (u64 i = 0; i < n; ++i)
        k1[i] = f[i] + h * d1 * ft[i];
    solve_stage(s, &k1, coupled_k, gamma, h);
    for (u64 i = 0; i < n; ++i)
        s->stage[i] = y[i] + a21 * k1[i];
    evaluate(s, t + c2 * h, &s->stage, &k2);
    for (u64 i = 0; i < n; ++i)
        k2[i] += h * d2 * ft[i] + C21 * k1[i] / h;
    solve_stage(s, &k2, coupled_k, gamma, h);
    for (u64 i = 0; i < n; ++i)
        s->stage[i] = y[i] + a31 * k1[i] + a32 * k2[i];
    evaluate(s, t + c3 * h, &s->stage, &k3);
    for (u64 i = 0; i < n; ++i)
        k3[i] += h * d3 * ft[i] + (C31 * k1[i] + C32 * k2[i]) / h;
    solve_stage(s, &k3, coupled_k, gamma, h);
    for (u64 i = 0; i < n; ++i)
        s->stage[i] = y[i] + a41 * k1[i] + a42 * k2[i] + a43 * k3[i];
    evaluate(s, t + c4 * h, &s->stage, &k4);
    for (u64 i = 0; i < n; ++i)
        k4[i] += h * d4 * ft[i] + (C41 * k1[i] + C42 * k2[i] + C43 * k3[i]) / h;
    solve_stage(s, &k4, coupled_k, gamma, h);
    for (u64 i = 0; i < n; ++i)
        s->stage[i] = y[i] + a51 * k1[i] + a52 * k2[i] + a53 * k3[i] + a54 * k4[i];
    evaluate(s, t + h, &s->stage, &k5);
    for (u64 i = 0; i < n; ++i)
        k5[i] += (C51 * k1[i] + C52 * k2[i] + C53 * k3[i] + C54 * k4[i]) / h;
    solve_stage(s, &k5, coupled_k, gamma, h);
    for (u64 i = 0; i < n; ++i)
        s->stage[i] += k5[i]; // Y_6, the embedded solution
    evaluate(s, t + h, &s->stage, &k6);
    for (u64 i = 0; i < n; ++i)
        k6[i] += (C61 * k1[i] + C62 * k2[i] + C63 * k3[i] + C64 * k4[i] + C65 * k5[i]) / h;
    solve_stage(s, &k6, coupled_k, gamma, h);
    for (u64 i = 0; i < n; ++i)
    {
        s->trial[i] = s->stage[i] + k6[i];
        s->error[i] = k6[i];
    }
    end_temporary_memory(temporary);
    return error_norm(&s->error, &y, &s->trial, &s->options);
}

static OdeIntegrator make_ode_integrator(DerivativeFunction *derivatives, StopFunction *stop_condition, void *data,
                                         const std::vector<f64> *initial_state, f64 start_time,
                                         const SolverOptions *options)
{
    OdeIntegrator s = {};
    s.new_state = true;
    s.needs_start = true;
    s.explicit_steps_between_tests = 15;
    s.derivatives = derivatives;
    s.stop_condition = stop_condition;
    s.data = data;
    s.options = *options;
    s.time = start_time;
    s.state = *initial_state;
    s.base_time = start_time;
    s.step = minimum(s.options.initial_step, s.options.maximum_step);
    // automatic starts explicit: it switches when its steps meet the stability boundary
    s.method = s.options.method == IntegrationMethod_rosenbrock ? IntegrationMethod_rosenbrock
                                                                : IntegrationMethod_dormand_prince;
    const u64 n = s.state.size();
    if (s.options.absolute_tolerance.size() != n || s.options.relative_tolerance.size() != n)
    {
        fail("the tolerances must have one value per state");
        return {};
    }
    for (std::vector<f64> *v : {&s.rates, &s.stage, &s.trial, &s.error})
        v->assign(n, 0.0);
    s.k.assign(7, std::vector<f64>(n, 0.0));
    if (s.options.method != IntegrationMethod_dormand_prince)
    {
        s.coupled = s.options.coupled_states;
        if (s.coupled.empty())
        {
            for (u64 i = 0; i < n; ++i)
                s.coupled.push_back(i);
        }
        s.is_coupled.assign(n, 0);
        for (u64 j : s.coupled)
        {
            if (j >= n)
            {
                fail("coupled_states: no such state");
                return {};
            }
            s.is_coupled[j] = 1;
        }
        s.jacobian.assign(n * s.coupled.size(), 0.0);
        s.time_rate.assign(n, 0.0);
    }
    // the most a step holds at once: the state at the high end of an event, with the matrix
    // and the stages of a Rosenbrock trial inside it, or the power iteration; and the
    // alignment of each array
    const u64 m = s.coupled.size();
    s.scratch = make_arena(sizeof(f64) * (n + maximum(m * m + m, 3 * m)) + 4 * arena_alignment);
    return s;
}

static void restart_step(OdeIntegrator *s)
{
    s->step = minimum(s->options.initial_step, s->options.maximum_step);
}

static void set_state(OdeIntegrator *s, const std::vector<f64> *state)
{
    s->state = *state;
    s->base_time = s->time;
    s->new_state = true;
    s->needs_start = true;
}

static IntegrationOutcome advance_to(OdeIntegrator *s, f64 target)
{
    TimeBlock("ode solver");
    if (s->new_state)
    {
        if (s->stop_condition(s->data, &s->state) < 0.0)
            return IntegrationOutcome_event;
        s->new_state = false;
        // dormand_prince: f at the base point now (its stages need nothing of the interval)
        if (s->method == IntegrationMethod_dormand_prince)
        {
            start_at_base(s, target - s->time);
            if (failed())
                return {};
            s->needs_start = false;
        }
    }
    f64 &h = s->step;
    bool first_attempt = true; // of this call: the first step after a target (an hour)
    char last_failure[sizeof(global_error.message)] = {}; // of a trial step whose derivatives could not be evaluated
    while (target - s->time > s->options.time_tolerance)
    {
        if (++s->accepted_steps + s->rejected_steps > s->options.maximum_steps)
        {
            fail("integration exceeded the maximum number of steps");
            return {};
        }
        h = minimum(h, s->options.maximum_step);
        // at a target the inputs change their slope (the hourly rows), and the step of the hour
        // before was too long for 64% of the first steps of an explicit hour (measured: 94-97%
        // of the rejections of a frog's and a lizard's year); half of it, when it would not reach
        // the target anyway, leaves 1 in 5 of those rejections and takes 10-12% less time, with
        // the same or a smaller error against tolerances a million times tighter
        if (first_attempt && s->method == IntegrationMethod_dormand_prince && h < target - s->time)
            h *= 0.5;
        first_attempt = false;
        const bool shortened = h >= target - s->time;
        const f64 step_size = shortened ? target - s->time : h;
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
            // a trial step whose derivatives could not be evaluated (an unphysical state of a
            // too long step): rejected and shortened, with its message kept for the end
            norm = INFINITY;
            take_error(last_failure, sizeof(last_failure));
        }
        if (!(norm <= 1.0))
        {
            --s->accepted_steps;
            ++s->rejected_steps;
            // rejected: h_new = h max(0.2, 0.9 err^(-1/q)), q the order of the error estimate
            h = step_size * maximum(0.2, 0.9 * pow(norm, exponent));
            if (h < s->options.minimum_step)
            {
                fail("integration step size fell below the minimum%s%s%s", last_failure[0] ? " (" : "", last_failure,
                     last_failure[0] ? ")" : "");
                return {};
            }
            continue;
        }
        // accepted: check the stopping event inside this step
        const f64 stop_value = s->stop_condition(s->data, &s->trial);
        if (stop_value < 0.0)
        {
            // locate the crossing in (0, step_size) by the Illinois method (regula falsi
            // that halves the weight of a retained end); the stop function is smooth in the
            // step length, so a few trial steps suffice. `high` stays on the stopped side.
            // Each trial: h_trial = h_high - g_high (h_high - h_low) / (g_high - g_low).
            f64 low = 0.0, high = step_size;
            f64 low_value = s->stop_condition(s->data, &s->state), high_value = stop_value;
            TemporaryMemory temporary = begin_temporary_memory(&s->scratch);
            const u64 n = s->state.size();
            f64 *inside = push_array(&s->scratch, f64, n); // the state at the high end
            memcpy(inside, s->trial.data(), n * sizeof(f64));
            s32 retained = 0;     // +1: low retained, -1: high retained
            f64 inaccurate = 0.0; // the error norm of a trial step that failed the error control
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
                // a trial step is as accurate as the step only where the method is stable at both
                // lengths; one that fails the error control (an explicit step through a stiff
                // stretch, as drinking near full hydration) is not a state of the body: the step
                // is rejected instead, and taken shorter
                if (!(trial_norm <= 1.0))
                {
                    inaccurate = trial_norm;
                    break;
                }
                const f64 value = s->stop_condition(s->data, &s->trial);
                if (value < 0.0)
                {
                    high = trial_size;
                    high_value = value;
                    memcpy(inside, s->trial.data(), n * sizeof(f64));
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
                h = step_size * maximum(0.2, 0.9 * pow(inaccurate, exponent));
                if (h < s->options.minimum_step)
                {
                    fail("integration step size fell below the minimum, locating an event%s%s%s",
                         last_failure[0] ? " (" : "", last_failure, last_failure[0] ? ")" : "");
                    return {};
                }
                continue;
            }
            s->time += high;
            s->state.assign(inside, inside + n);
            end_temporary_memory(temporary);
            s->base_time = s->time;
            s->new_state = true;
            s->needs_start = true;
            return IntegrationOutcome_event;
        }
        s->time = shortened ? target : s->time + step_size;
        s->state = s->trial;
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
            s->rates.swap(s->k[6]); // first same as last: k1 of the next step is k7 of this one
            // automatic: every 15 steps (or more, above), the stiffness of the next step from J at
            // the new base point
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
        h = shortened ? maximum(h, step_size * factor) : step_size * factor;
    }
    s->time = target;
    return IntegrationOutcome_reached_target;
}
