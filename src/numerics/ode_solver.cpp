#include "ode_solver.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>

#include "../core/profiler.h"

namespace ectophys
{

namespace
{

// Scaled RMS norm of an error estimate (infinite if not finite, so the step is rejected),
// Hairer, Norsett and Wanner (1993) Eq. II.4.11:
//   err = sqrt( (1/n) sum_i (e_i / sc_i)^2 ),  sc_i = atol_i + rtol_i max(|y_i|, |y_new,i|)
// a step is accepted when err <= 1
double error_norm(const std::vector<double> *error, const std::vector<double> *y, const std::vector<double> *y_new,
                  const SolverOptions *options)
{
    double sum = 0.0;
    for (size_t i = 0; i < y->size(); ++i)
    {
        const double scale = options->absolute_tolerance[i] +
                             options->relative_tolerance[i] * std::max(std::fabs((*y)[i]), std::fabs((*y_new)[i]));
        sum += ((*error)[i] / scale) * ((*error)[i] / scale);
    }
    const double norm = std::sqrt(sum / static_cast<double>(y->size()));
    return std::isfinite(norm) ? norm : std::numeric_limits<double>::infinity();
}

// Dormand-Prince 5(4) coefficients (Dormand and Prince 1980; Hairer et al. 1993 Table
// II.5.2): stages k_j = f(t + c_j h, y + h sum_l a_jl k_l); the 5th-order solution is
// y_new = y + h sum_j b_j k_j (b_j = a7j, so k7 is the first stage of the next step), and
// the error estimate e = h sum_j (b_j - b*_j) k_j with the 4th-order weights b*_j
namespace dormand_prince
{
const double c2 = 1.0 / 5.0, c3 = 3.0 / 10.0, c4 = 4.0 / 5.0, c5 = 8.0 / 9.0;
const double a21 = 1.0 / 5.0;
const double a31 = 3.0 / 40.0, a32 = 9.0 / 40.0;
const double a41 = 44.0 / 45.0, a42 = -56.0 / 15.0, a43 = 32.0 / 9.0;
const double a51 = 19372.0 / 6561.0, a52 = -25360.0 / 2187.0, a53 = 64448.0 / 6561.0, a54 = -212.0 / 729.0;
const double a61 = 9017.0 / 3168.0, a62 = -355.0 / 33.0, a63 = 46732.0 / 5247.0, a64 = 49.0 / 176.0,
             a65 = -5103.0 / 18656.0;
const double a71 = 35.0 / 384.0, a73 = 500.0 / 1113.0, a74 = 125.0 / 192.0, a75 = -2187.0 / 6784.0, a76 = 11.0 / 84.0;
const double e1 = 71.0 / 57600.0, e3 = -71.0 / 16695.0, e4 = 71.0 / 1920.0, e5 = -17253.0 / 339200.0, e6 = 22.0 / 525.0,
             e7 = -1.0 / 40.0;
// the error estimate is of order 5 in h: h_new = h (1 / err)^(1/5)
const double error_exponent = 1.0 / 5.0;
} // namespace dormand_prince

// Rodas4 coefficients (Hairer and Wanner 1996, Sec. IV.7; their code RODAS, method 1), in
// the form of the code. With gamma, the matrix of the step and the Jacobian J = df/dy,
//   E = I / (gamma h) - J,
// stage i solves
//   E k_i = f(t + c_i h, Y_i) + h d_i df/dt + sum_{j<i} (C_ij / h) k_j,
//   Y_i = y + sum_{j<i} a_ij k_j,
// with Y_5 = y + a51 k1 + ... + a54 k4 at t + h and Y_6 = Y_5 + k5 (d5 = d6 = 0). The
// method is stiffly accurate: y_new = Y_6 + k6, of order 4, and k6 is the error estimate
// (y_new less the embedded solution Y_6 of order 3).
namespace rodas
{
const double gamma = 0.25;
const double c2 = 0.386, c3 = 0.21, c4 = 0.63;
const double d1 = 0.25, d2 = -0.1043, d3 = 0.1035, d4 = -0.3620000000000023e-01;
const double a21 = 0.1544000000000000e+01;
const double a31 = 0.9466785280815826, a32 = 0.2557011698983284;
const double a41 = 0.3314825187068521e+01, a42 = 0.2896124015972201e+01, a43 = 0.9986419139977817;
const double a51 = 0.1221224509226641e+01, a52 = 0.6019134481288629e+01, a53 = 0.1253708332932087e+02,
             a54 = -0.6878860361058950;
const double C21 = -0.5668800000000000e+01;
const double C31 = -0.2430093356833875e+01, C32 = -0.2063599157091915;
const double C41 = -0.1073529058151375, C42 = -0.9594562251023355e+01, C43 = -0.2047028614809616e+02;
const double C51 = 0.7496443313967647e+01, C52 = -0.1024680431464352e+02, C53 = -0.3399990352819905e+02,
             C54 = 0.1170890893206160e+02;
const double C61 = 0.8083246795921522e+01, C62 = -0.7981132988064893e+01, C63 = -0.3152159432874371e+02,
             C64 = 0.1631930543123136e+02, C65 = -0.6058818238834054e+01;
// the error estimate is of order 4 in h: h_new = h (1 / err)^(1/4)
const double error_exponent = 1.0 / 4.0;
// the differences that give J: a state y_j is moved by 1e-6 max(|y_j|, atol_j / rtol_j)
const double state_difference = 1.0e-6;
} // namespace rodas

// automatic: the stiffness of a step of size h is h |lambda|, lambda the rate of the
// fastest part of the system (the inverse of its shortest time constant). Explicit steps are
// stable while h |lambda| < 3.3, the stability boundary of Dormand-Prince on the negative
// real axis (Hairer and Wanner 1996, Sec. IV.2).
namespace stiffness
{
// Dormand-Prince -> Rosenbrock when the explicit steps are at the boundary (tested every 15
// steps, from the Jacobian of that moment). A switch that does not pay, back within 30
// steps, doubles the wait before the next test (up to 960 steps); one that pays resets it.
const double to_implicit_above = 3.0;
const int explicit_steps_between_tests = 15;
const int most_explicit_steps_between_tests = 960;
// Rosenbrock -> Dormand-Prince when explicit steps, as long as the boundary allows, would
// cover the time for fewer evaluations, in 15 steps in a row: a Rosenbrock step costs
// 6 + m + 1 evaluations (stages, the m columns of J, df/dt), an explicit one 6, so when
//   h |lambda| < 3.3 (6 + m + 1) / 6
const double stability_boundary = 3.3;
const int implicit_steps_to_switch = 15;
} // namespace stiffness

// the step machinery, in the order a step uses it
void evaluate(OdeIntegrator *s, double t, const std::vector<double> *y, std::vector<double> *rates);
// what a step of size h needs at its base point: f (and for rosenbrock the Jacobian and df/dt)
void start_at_base(OdeIntegrator *s, double h);
void compute_jacobian(OdeIntegrator *s);        // rosenbrock: J at the base point
void time_rate_for(OdeIntegrator *s, double h); // rosenbrock: df/dt at the base point, for a step of size h
// trial step of size h from the base point, into trial; returns the scaled error norm
double attempt(OdeIntegrator *s, double h);
double attempt_dormand_prince(OdeIntegrator *s, double h);
double attempt_rosenbrock(OdeIntegrator *s, double h);
// automatic: the method of the next steps, from the stiffness h |lambda| of a step of size h
void choose_method(OdeIntegrator *s, double stiffness);
// rosenbrock: an upper bound of the fastest rate |lambda| of the system, from J
double fastest_rate(const OdeIntegrator *s);

void evaluate(OdeIntegrator *s, double t, const std::vector<double> *y, std::vector<double> *rates)
{
    ++s->evaluations;
    s->derivatives(t, y, rates);
}

void start_at_base(OdeIntegrator *s, double h)
{
    evaluate(s, s->base_time, &s->state, &s->rates);
    if (s->method != IntegrationMethod::rosenbrock)
        return;
    compute_jacobian(s);
    if (s->options.method == IntegrationMethod::automatic)
    {
        choose_method(s, h * fastest_rate(s));
        if (s->method != IntegrationMethod::rosenbrock)
            return; // f is all the explicit step needs
    }
    time_rate_for(s, h);
    s->h_factorised = 0.0; // the matrix of the step must be factorised again
}

void compute_jacobian(OdeIntegrator *s)
{
    TimeBlock("rosenbrock jacobian");
    // J_ij = df_i/dy_j at the base point by forward differences, one column per coupled state:
    //   J_ij = (f_i(t, y + delta_j e_j) - f_i(t, y)) / delta_j
    const size_t n = s->state.size(), m = s->coupled.size();
    std::vector<double> &moved = s->stage;
    std::vector<double> &rates = s->trial;
    for (size_t c = 0; c < m; ++c)
    {
        const size_t j = s->coupled[c];
        const double delta =
            rodas::state_difference *
            std::max(std::fabs(s->state[j]), s->options.absolute_tolerance[j] / s->options.relative_tolerance[j]);
        moved = s->state;
        moved[j] += delta;
        evaluate(s, s->base_time, &moved, &rates);
        for (size_t i = 0; i < n; ++i)
            s->jacobian[i * m + c] = (rates[i] - s->rates[i]) / delta;
    }
}

double fastest_rate(const OdeIntegrator *s)
{
    // the largest |eigenvalue| of J over the coupled states (those of the other states are 0),
    // by power iteration (Golub and Van Loan 2013, Sec. 7.3.1): v <- J v / ||J v||, with
    // |lambda| = ||J v|| / ||v||; the states scaled by sc_i = atol_i + rtol_i |y_i|, as in the
    // error control, so that the start v = (1, ..., 1) weighs them alike
    const size_t m = s->coupled.size();
    std::vector<double> scale(m), v(m, 1.0), w(m);
    for (size_t c = 0; c < m; ++c)
    {
        const size_t j = s->coupled[c];
        scale[c] = s->options.absolute_tolerance[j] + s->options.relative_tolerance[j] * std::fabs(s->state[j]);
    }
    auto length = [](const std::vector<double> *x)
    {
        double sum = 0.0;
        for (double xi : *x)
            sum += xi * xi;
        return std::sqrt(sum);
    };
    double rate = 0.0;
    for (int iteration = 0; iteration < 20; ++iteration)
    {
        // w = J v in the scaled states (J_rc sc_c / sc_r, which has the eigenvalues of J)
        for (size_t r = 0; r < m; ++r)
        {
            w[r] = 0.0;
            for (size_t c = 0; c < m; ++c)
                w[r] += s->jacobian[s->coupled[r] * m + c] * scale[c] / scale[r] * v[c];
        }
        const double previous = rate, length_w = length(&w);
        rate = length_w / length(&v);
        if (!(rate > 0.0))
            return 0.0;
        for (size_t r = 0; r < m; ++r)
            v[r] = w[r] / length_w;
        if (std::fabs(rate - previous) < 0.01 * rate)
            break;
    }
    return rate;
}

void choose_method(OdeIntegrator *s, double stiffness)
{
    using namespace stiffness;
    auto switch_to = [&](IntegrationMethod method)
    {
        s->method = method;
        s->implicit_steps = s->short_implicit_steps = 0;
        ++s->method_switches;
        s->needs_start = true;
    };
    if (s->method == IntegrationMethod::dormand_prince)
    {
        if (stiffness > to_implicit_above)
            switch_to(IntegrationMethod::rosenbrock);
        return;
    }
    // a Rosenbrock step (this is called at every one)
    ++s->implicit_steps;
    const double cost_ratio = (6.0 + static_cast<double>(s->coupled.size()) + 1.0) / 6.0;
    if (stiffness >= stability_boundary * cost_ratio)
    {
        s->short_implicit_steps = 0;
    }
    else if (++s->short_implicit_steps >= implicit_steps_to_switch)
    {
        const bool paid = s->implicit_steps > 2 * implicit_steps_to_switch;
        s->explicit_steps_between_tests =
            paid ? explicit_steps_between_tests
                 : std::min(2 * s->explicit_steps_between_tests, most_explicit_steps_between_tests);
        switch_to(IntegrationMethod::dormand_prince);
    }
}

void time_rate_for(OdeIntegrator *s, double h)
{
    // df/dt as the mean slope over the step, (f(t + h, y) - f(t, y)) / h: the environment is
    // linear in time within a step (steps never cross an input time), but some rates are not
    // smooth in time, as the soil uptake after contact, which goes as sqrt(t), and their
    // slope at t would not stand for the step
    const double t = s->base_time;
    std::vector<double> &rates = s->trial;
    evaluate(s, t + h, &s->state, &rates);
    for (size_t i = 0; i < s->state.size(); ++i)
        s->time_rate[i] = (rates[i] - s->rates[i]) / h;
    s->h_time_rate = h;
}

double attempt(OdeIntegrator *s, double h)
{
    return s->method == IntegrationMethod::rosenbrock ? attempt_rosenbrock(s, h) : attempt_dormand_prince(s, h);
}

double attempt_dormand_prince(OdeIntegrator *s, double h)
{
    using namespace dormand_prince;
    const std::vector<double> &y = s->state;
    const double t = s->base_time;
    const size_t n = y.size();
    std::vector<double> &k1 = s->rates;
    std::vector<double> &k2 = s->k[1], &k3 = s->k[2], &k4 = s->k[3], &k5 = s->k[4], &k6 = s->k[5], &k7 = s->k[6];
    for (size_t i = 0; i < n; ++i)
        s->stage[i] = y[i] + h * a21 * k1[i];
    evaluate(s, t + c2 * h, &s->stage, &k2);
    for (size_t i = 0; i < n; ++i)
        s->stage[i] = y[i] + h * (a31 * k1[i] + a32 * k2[i]);
    evaluate(s, t + c3 * h, &s->stage, &k3);
    for (size_t i = 0; i < n; ++i)
        s->stage[i] = y[i] + h * (a41 * k1[i] + a42 * k2[i] + a43 * k3[i]);
    evaluate(s, t + c4 * h, &s->stage, &k4);
    for (size_t i = 0; i < n; ++i)
        s->stage[i] = y[i] + h * (a51 * k1[i] + a52 * k2[i] + a53 * k3[i] + a54 * k4[i]);
    evaluate(s, t + c5 * h, &s->stage, &k5);
    for (size_t i = 0; i < n; ++i)
        s->stage[i] = y[i] + h * (a61 * k1[i] + a62 * k2[i] + a63 * k3[i] + a64 * k4[i] + a65 * k5[i]);
    evaluate(s, t + h, &s->stage, &k6);
    for (size_t i = 0; i < n; ++i)
        s->trial[i] = y[i] + h * (a71 * k1[i] + a73 * k3[i] + a74 * k4[i] + a75 * k5[i] + a76 * k6[i]);
    evaluate(s, t + h, &s->trial, &k7);
    for (size_t i = 0; i < n; ++i)
        s->error[i] = h * (e1 * k1[i] + e3 * k3[i] + e4 * k4[i] + e5 * k5[i] + e6 * k6[i] + e7 * k7[i]);
    return error_norm(&s->error, &y, &s->trial, &s->options);
}

double attempt_rosenbrock(OdeIntegrator *s, double h)
{
    using namespace rodas;
    const std::vector<double> &y = s->state;
    const double t = s->base_time;
    const size_t n = y.size(), m = s->coupled.size();
    // df/dt again for a step of another size (after a rejected step, or at an event)
    if (h != s->h_time_rate)
        time_rate_for(s, h);
    // E = I / (gamma h) - J over the coupled states, factorised once for each step size
    if (h != s->h_factorised)
    {
        std::vector<double> matrix(m * m);
        for (size_t r = 0; r < m; ++r)
        {
            for (size_t c = 0; c < m; ++c)
            {
                matrix[r * m + c] = (r == c ? 1.0 / (gamma * h) : 0.0) - s->jacobian[s->coupled[r] * m + c];
            }
        }
        lu_factorise(&s->implicit_matrix, &matrix, m);
        s->h_factorised = h;
    }
    // One stage: k = E^-1 rhs, with rhs = f(t + c h, Y) + h d df/dt + sum_j (C_j / h) k_j
    // given in `k` on entry. The coupled states solve E k = rhs; the other states, whose
    // columns of J are zero, follow from them:
    //   k_r / (gamma h) - sum_c J_rc k_c = rhs_r  ->  k_r = gamma h (rhs_r + sum_c J_rc k_c)
    std::vector<double> coupled_k(m);
    auto solve_stage = [&](std::vector<double> *k)
    {
        for (size_t c = 0; c < m; ++c)
            coupled_k[c] = (*k)[s->coupled[c]];
        lu_solve(&s->implicit_matrix, &coupled_k);
        for (size_t c = 0; c < m; ++c)
            (*k)[s->coupled[c]] = coupled_k[c];
        for (size_t r = 0; r < n; ++r)
        {
            if (s->is_coupled[r])
                continue;
            double sum = (*k)[r];
            for (size_t c = 0; c < m; ++c)
                sum += s->jacobian[r * m + c] * coupled_k[c];
            (*k)[r] = gamma * h * sum;
        }
    };
    std::vector<double> &k1 = s->k[0], &k2 = s->k[1], &k3 = s->k[2], &k4 = s->k[3], &k5 = s->k[4], &k6 = s->k[5];
    const std::vector<double> &f = s->rates;
    const std::vector<double> &ft = s->time_rate;
    for (size_t i = 0; i < n; ++i)
        k1[i] = f[i] + h * d1 * ft[i];
    solve_stage(&k1);
    for (size_t i = 0; i < n; ++i)
        s->stage[i] = y[i] + a21 * k1[i];
    evaluate(s, t + c2 * h, &s->stage, &k2);
    for (size_t i = 0; i < n; ++i)
        k2[i] += h * d2 * ft[i] + C21 * k1[i] / h;
    solve_stage(&k2);
    for (size_t i = 0; i < n; ++i)
        s->stage[i] = y[i] + a31 * k1[i] + a32 * k2[i];
    evaluate(s, t + c3 * h, &s->stage, &k3);
    for (size_t i = 0; i < n; ++i)
        k3[i] += h * d3 * ft[i] + (C31 * k1[i] + C32 * k2[i]) / h;
    solve_stage(&k3);
    for (size_t i = 0; i < n; ++i)
        s->stage[i] = y[i] + a41 * k1[i] + a42 * k2[i] + a43 * k3[i];
    evaluate(s, t + c4 * h, &s->stage, &k4);
    for (size_t i = 0; i < n; ++i)
        k4[i] += h * d4 * ft[i] + (C41 * k1[i] + C42 * k2[i] + C43 * k3[i]) / h;
    solve_stage(&k4);
    for (size_t i = 0; i < n; ++i)
        s->stage[i] = y[i] + a51 * k1[i] + a52 * k2[i] + a53 * k3[i] + a54 * k4[i];
    evaluate(s, t + h, &s->stage, &k5);
    for (size_t i = 0; i < n; ++i)
        k5[i] += (C51 * k1[i] + C52 * k2[i] + C53 * k3[i] + C54 * k4[i]) / h;
    solve_stage(&k5);
    for (size_t i = 0; i < n; ++i)
        s->stage[i] += k5[i]; // Y_6, the embedded solution
    evaluate(s, t + h, &s->stage, &k6);
    for (size_t i = 0; i < n; ++i)
        k6[i] += (C61 * k1[i] + C62 * k2[i] + C63 * k3[i] + C64 * k4[i] + C65 * k5[i]) / h;
    solve_stage(&k6);
    for (size_t i = 0; i < n; ++i)
    {
        s->trial[i] = s->stage[i] + k6[i];
        s->error[i] = k6[i];
    }
    return error_norm(&s->error, &y, &s->trial, &s->options);
}

} // namespace

OdeIntegrator make_ode_integrator(DerivativeFunction derivatives, StopFunction stop_condition,
                                  std::vector<double> initial_state, double start_time, SolverOptions options)
{
    OdeIntegrator s = {};
    s.derivatives = std::move(derivatives);
    s.stop_condition = std::move(stop_condition);
    s.options = std::move(options);
    s.time = start_time;
    s.state = std::move(initial_state);
    s.base_time = start_time;
    s.step = std::min(s.options.initial_step, s.options.maximum_step);
    // automatic starts explicit: it switches when its steps meet the stability boundary
    s.method = s.options.method == IntegrationMethod::rosenbrock ? IntegrationMethod::rosenbrock
                                                                 : IntegrationMethod::dormand_prince;
    const size_t n = s.state.size();
    if (s.options.absolute_tolerance.size() != n || s.options.relative_tolerance.size() != n)
    {
        throw std::invalid_argument("the tolerances must have one value per state");
    }
    for (std::vector<double> *v : {&s.rates, &s.stage, &s.trial, &s.error})
        v->assign(n, 0.0);
    s.k.assign(7, std::vector<double>(n, 0.0));
    if (s.options.method != IntegrationMethod::dormand_prince)
    {
        s.coupled = s.options.coupled_states;
        if (s.coupled.empty())
        {
            for (size_t i = 0; i < n; ++i)
                s.coupled.push_back(i);
        }
        s.is_coupled.assign(n, 0);
        for (size_t j : s.coupled)
        {
            if (j >= n)
                throw std::invalid_argument("coupled_states: no such state");
            s.is_coupled[j] = 1;
        }
        s.jacobian.assign(n * s.coupled.size(), 0.0);
        s.time_rate.assign(n, 0.0);
    }
    return s;
}

void restart_step(OdeIntegrator *s)
{
    s->step = std::min(s->options.initial_step, s->options.maximum_step);
}

void set_state(OdeIntegrator *s, const std::vector<double> *state)
{
    s->state = *state;
    s->base_time = s->time;
    s->new_state = true;
    s->needs_start = true;
}

IntegrationOutcome advance_to(OdeIntegrator *s, double target)
{
    TimeBlock("ode solver");
    if (s->new_state)
    {
        if (s->stop_condition(&s->state) < 0.0)
            return IntegrationOutcome::event;
        s->new_state = false;
        // dormand_prince: f at the base point now (its stages need nothing of the interval)
        if (s->method == IntegrationMethod::dormand_prince)
        {
            start_at_base(s, target - s->time);
            s->needs_start = false;
        }
    }
    double &h = s->step;
    std::string last_failure; // of a trial step whose derivatives could not be evaluated
    while (target - s->time > s->options.time_tolerance)
    {
        if (++s->accepted_steps + s->rejected_steps > s->options.maximum_steps)
        {
            throw std::runtime_error("integration exceeded the maximum number of steps");
        }
        h = std::min(h, s->options.maximum_step);
        const bool shortened = h >= target - s->time;
        const double step_size = shortened ? target - s->time : h;
        if (s->needs_start)
        {
            start_at_base(s, step_size);
            s->needs_start = false;
        }
        const bool rosenbrock = s->method == IntegrationMethod::rosenbrock;
        const double exponent = -(rosenbrock ? rodas::error_exponent : dormand_prince::error_exponent);
        double norm;
        try
        {
            norm = attempt(s, step_size);
        }
        catch (const std::exception &failure)
        {
            norm = std::numeric_limits<double>::infinity();
            last_failure = failure.what();
        }
        if (!(norm <= 1.0))
        {
            --s->accepted_steps;
            ++s->rejected_steps;
            // rejected: h_new = h max(0.2, 0.9 err^(-1/q)), q the order of the error estimate
            h = step_size * std::max(0.2, 0.9 * std::pow(norm, exponent));
            if (h < s->options.minimum_step)
            {
                throw std::runtime_error("integration step size fell below the minimum" +
                                         (last_failure.empty() ? std::string() : " (" + last_failure + ")"));
            }
            continue;
        }
        // accepted: check the stopping event inside this step
        const double stop_value = s->stop_condition(&s->trial);
        if (stop_value < 0.0)
        {
            // locate the crossing in (0, step_size) by the Illinois method (regula falsi
            // that halves the weight of a retained end); the stop function is smooth in the
            // step length, so a few trial steps suffice. `high` stays on the stopped side.
            // Each trial: h_trial = h_high - g_high (h_high - h_low) / (g_high - g_low).
            double low = 0.0, high = step_size;
            double low_value = s->stop_condition(&s->state), high_value = stop_value;
            std::vector<double> inside = s->trial;
            int retained = 0; // +1: low retained, -1: high retained
            for (int i = 0; i < 50 && high - low > 1.0e-6 * step_size; ++i)
            {
                double trial_size = high - high_value * (high - low) / (high_value - low_value);
                if (!(trial_size > low && trial_size < high))
                    trial_size = 0.5 * (low + high);
                attempt(s, trial_size);
                const double value = s->stop_condition(&s->trial);
                if (value < 0.0)
                {
                    high = trial_size;
                    high_value = value;
                    inside = s->trial;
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
            s->time += high;
            s->state = std::move(inside);
            s->base_time = s->time;
            s->new_state = true;
            s->needs_start = true;
            return IntegrationOutcome::event;
        }
        s->time = shortened ? target : s->time + step_size;
        s->state = s->trial;
        s->base_time = s->time;
        // accepted: h_new = h min(5, max(0.2, 0.9 err^(-1/q)))
        const double factor = norm > 0.0 ? std::min(5.0, std::max(0.2, 0.9 * std::pow(norm, exponent))) : 5.0;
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
            if (s->options.method == IntegrationMethod::automatic &&
                ++s->explicit_steps_since_test >= s->explicit_steps_between_tests)
            {
                s->explicit_steps_since_test = 0;
                compute_jacobian(s);
                choose_method(s, step_size * factor * fastest_rate(s));
            }
        }
        // after a shortened step, grow from the step the error control asked for
        h = shortened ? std::max(h, step_size * factor) : step_size * factor;
    }
    s->time = target;
    return IntegrationOutcome::reached_target;
}

} // namespace ectophys
