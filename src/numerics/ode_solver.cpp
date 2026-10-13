#include "ode_solver.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>

namespace ectophys {

namespace {

// Scaled RMS norm of an error estimate (infinite if not finite, so the step is rejected),
// Hairer, Norsett and Wanner (1993) Eq. II.4.11:
//   err = sqrt( (1/n) sum_i (e_i / sc_i)^2 ),  sc_i = atol_i + rtol_i max(|y_i|, |y_new,i|)
// a step is accepted when err <= 1
double error_norm(const std::vector<double>& error, const std::vector<double>& y,
                  const std::vector<double>& y_new, const SolverOptions& options) {
  double sum = 0.0;
  for (size_t i = 0; i < y.size(); ++i) {
    const double scale = options.absolute_tolerance[i] +
                         options.relative_tolerance[i] * std::max(std::fabs(y[i]), std::fabs(y_new[i]));
    sum += (error[i] / scale) * (error[i] / scale);
  }
  const double norm = std::sqrt(sum / static_cast<double>(y.size()));
  return std::isfinite(norm) ? norm : std::numeric_limits<double>::infinity();
}

// Dormand-Prince 5(4) coefficients (Dormand and Prince 1980; Hairer et al. 1993 Table
// II.5.2): stages k_j = f(t + c_j h, y + h sum_l a_jl k_l); the 5th-order solution is
// y_new = y + h sum_j b_j k_j (b_j = a7j, so k7 is the first stage of the next step), and
// the error estimate e = h sum_j (b_j - b*_j) k_j with the 4th-order weights b*_j
namespace dormand_prince {
const double c2 = 1.0 / 5.0, c3 = 3.0 / 10.0, c4 = 4.0 / 5.0, c5 = 8.0 / 9.0;
const double a21 = 1.0 / 5.0;
const double a31 = 3.0 / 40.0, a32 = 9.0 / 40.0;
const double a41 = 44.0 / 45.0, a42 = -56.0 / 15.0, a43 = 32.0 / 9.0;
const double a51 = 19372.0 / 6561.0, a52 = -25360.0 / 2187.0, a53 = 64448.0 / 6561.0,
             a54 = -212.0 / 729.0;
const double a61 = 9017.0 / 3168.0, a62 = -355.0 / 33.0, a63 = 46732.0 / 5247.0,
             a64 = 49.0 / 176.0, a65 = -5103.0 / 18656.0;
const double a71 = 35.0 / 384.0, a73 = 500.0 / 1113.0, a74 = 125.0 / 192.0,
             a75 = -2187.0 / 6784.0, a76 = 11.0 / 84.0;
const double e1 = 71.0 / 57600.0, e3 = -71.0 / 16695.0, e4 = 71.0 / 1920.0,
             e5 = -17253.0 / 339200.0, e6 = 22.0 / 525.0, e7 = -1.0 / 40.0;
// the error estimate is of order 5 in h: h_new = h (1 / err)^(1/5)
const double error_exponent = 1.0 / 5.0;
}  // namespace dormand_prince

// Rodas4 coefficients (Hairer and Wanner 1996, Sec. IV.7; their code RODAS, method 1), in
// the form of the code. With gamma, the matrix of the step and the Jacobian J = df/dy,
//   E = I / (gamma h) - J,
// stage i solves
//   E k_i = f(t + c_i h, Y_i) + h d_i df/dt + sum_{j<i} (C_ij / h) k_j,
//   Y_i = y + sum_{j<i} a_ij k_j,
// with Y_5 = y + a51 k1 + ... + a54 k4 at t + h and Y_6 = Y_5 + k5 (d5 = d6 = 0). The
// method is stiffly accurate: y_new = Y_6 + k6, of order 4, and k6 is the error estimate
// (y_new less the embedded solution Y_6 of order 3).
namespace rodas {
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
}  // namespace rodas

// automatic: the stiffness of a step of size h is h |lambda|, lambda the rate of the
// fastest part of the system (the inverse of its shortest time constant). Explicit steps are
// stable while h |lambda| < 3.3, the stability boundary of Dormand-Prince on the negative
// real axis (Hairer and Wanner 1996, Sec. IV.2).
namespace stiffness {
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
}  // namespace stiffness

}  // namespace

OdeIntegrator::OdeIntegrator(DerivativeFunction derivatives, StopFunction stop_condition,
                             std::vector<double> initial_state, double start_time,
                             SolverOptions options)
    : derivatives_(std::move(derivatives)),
      stop_condition_(std::move(stop_condition)),
      options_(std::move(options)),
      time_(start_time),
      state_(std::move(initial_state)),
      base_time_(start_time),
      step_(std::min(options_.initial_step, options_.maximum_step)) {
  // automatic starts explicit: it switches when its steps meet the stability boundary
  method_ = options_.method == IntegrationMethod::rosenbrock ? IntegrationMethod::rosenbrock
                                                              : IntegrationMethod::dormand_prince;
  const size_t n = state_.size();
  if (options_.absolute_tolerance.size() != n || options_.relative_tolerance.size() != n) {
    throw std::invalid_argument("the tolerances must have one value per state");
  }
  for (std::vector<double>* v : {&rates_, &stage_, &trial_, &error_}) v->assign(n, 0.0);
  k_.assign(7, std::vector<double>(n, 0.0));
  if (options_.method != IntegrationMethod::dormand_prince) {
    coupled_ = options_.coupled_states;
    if (coupled_.empty()) {
      for (size_t i = 0; i < n; ++i) coupled_.push_back(i);
    }
    is_coupled_.assign(n, 0);
    for (size_t j : coupled_) {
      if (j >= n) throw std::invalid_argument("coupled_states: no such state");
      is_coupled_[j] = 1;
    }
    jacobian_.assign(n * coupled_.size(), 0.0);
    time_rate_.assign(n, 0.0);
  }
}

void OdeIntegrator::restart_step() { step_ = std::min(options_.initial_step, options_.maximum_step); }

void OdeIntegrator::set_state(const std::vector<double>& state) {
  state_ = state;
  base_time_ = time_;
  new_state_ = true;
  needs_start_ = true;
}

void OdeIntegrator::evaluate(double t, const std::vector<double>& y, std::vector<double>& rates) {
  ++evaluations_;
  derivatives_(t, y, rates);
}

void OdeIntegrator::start_at_base(double h) {
  evaluate(base_time_, state_, rates_);
  if (method_ != IntegrationMethod::rosenbrock) return;
  compute_jacobian();
  if (options_.method == IntegrationMethod::automatic) {
    choose_method(h * fastest_rate());
    if (method_ != IntegrationMethod::rosenbrock) return;  // f is all the explicit step needs
  }
  time_rate_for(h);
  h_factorised_ = 0.0;  // the matrix of the step must be factorised again
}

void OdeIntegrator::compute_jacobian() {
  // J_ij = df_i/dy_j at the base point by forward differences, one column per coupled state:
  //   J_ij = (f_i(t, y + delta_j e_j) - f_i(t, y)) / delta_j
  const size_t n = state_.size(), m = coupled_.size();
  std::vector<double>& moved = stage_;
  std::vector<double>& rates = trial_;
  for (size_t c = 0; c < m; ++c) {
    const size_t j = coupled_[c];
    const double delta = rodas::state_difference *
                         std::max(std::fabs(state_[j]), options_.absolute_tolerance[j] / options_.relative_tolerance[j]);
    moved = state_;
    moved[j] += delta;
    evaluate(base_time_, moved, rates);
    for (size_t i = 0; i < n; ++i) jacobian_[i * m + c] = (rates[i] - rates_[i]) / delta;
  }
}

double OdeIntegrator::fastest_rate() const {
  // the largest |eigenvalue| of J over the coupled states (those of the other states are 0),
  // by power iteration (Golub and Van Loan 2013, Sec. 7.3.1): v <- J v / ||J v||, with
  // |lambda| = ||J v|| / ||v||; the states scaled by sc_i = atol_i + rtol_i |y_i|, as in the
  // error control, so that the start v = (1, ..., 1) weighs them alike
  const size_t m = coupled_.size();
  std::vector<double> scale(m), v(m, 1.0), w(m);
  for (size_t c = 0; c < m; ++c) {
    const size_t j = coupled_[c];
    scale[c] = options_.absolute_tolerance[j] + options_.relative_tolerance[j] * std::fabs(state_[j]);
  }
  auto length = [](const std::vector<double>& x) {
    double sum = 0.0;
    for (double xi : x) sum += xi * xi;
    return std::sqrt(sum);
  };
  double rate = 0.0;
  for (int iteration = 0; iteration < 20; ++iteration) {
    // w = J v in the scaled states (J_rc sc_c / sc_r, which has the eigenvalues of J)
    for (size_t r = 0; r < m; ++r) {
      w[r] = 0.0;
      for (size_t c = 0; c < m; ++c) w[r] += jacobian_[coupled_[r] * m + c] * scale[c] / scale[r] * v[c];
    }
    const double previous = rate, length_w = length(w);
    rate = length_w / length(v);
    if (!(rate > 0.0)) return 0.0;
    for (size_t r = 0; r < m; ++r) v[r] = w[r] / length_w;
    if (std::fabs(rate - previous) < 0.01 * rate) break;
  }
  return rate;
}

void OdeIntegrator::choose_method(double stiffness) {
  using namespace stiffness;
  auto switch_to = [&](IntegrationMethod method) {
    method_ = method;
    implicit_steps_ = short_implicit_steps_ = 0;
    ++method_switches_;
    needs_start_ = true;
  };
  if (method_ == IntegrationMethod::dormand_prince) {
    if (stiffness > to_implicit_above) switch_to(IntegrationMethod::rosenbrock);
    return;
  }
  // a Rosenbrock step (this is called at every one)
  ++implicit_steps_;
  const double cost_ratio = (6.0 + static_cast<double>(coupled_.size()) + 1.0) / 6.0;
  if (stiffness >= stability_boundary * cost_ratio) {
    short_implicit_steps_ = 0;
  } else if (++short_implicit_steps_ >= implicit_steps_to_switch) {
    const bool paid = implicit_steps_ > 2 * implicit_steps_to_switch;
    explicit_steps_between_tests_ =
        paid ? explicit_steps_between_tests : std::min(2 * explicit_steps_between_tests_, most_explicit_steps_between_tests);
    switch_to(IntegrationMethod::dormand_prince);
  }
}

void OdeIntegrator::time_rate_for(double h) {
  // df/dt as the mean slope over the step, (f(t + h, y) - f(t, y)) / h: the environment is
  // linear in time within a step (steps never cross an input time), but some rates are not
  // smooth in time, as the soil uptake after contact, which goes as sqrt(t), and their
  // slope at t would not stand for the step
  const double t = base_time_;
  std::vector<double>& rates = trial_;
  evaluate(t + h, state_, rates);
  for (size_t i = 0; i < state_.size(); ++i) time_rate_[i] = (rates[i] - rates_[i]) / h;
  h_time_rate_ = h;
}

double OdeIntegrator::attempt(double h) {
  return method_ == IntegrationMethod::rosenbrock ? attempt_rosenbrock(h) : attempt_dormand_prince(h);
}

double OdeIntegrator::attempt_dormand_prince(double h) {
  using namespace dormand_prince;
  const std::vector<double>& y = state_;
  const double t = base_time_;
  const size_t n = y.size();
  std::vector<double>& k1 = rates_;
  std::vector<double>&k2 = k_[1], &k3 = k_[2], &k4 = k_[3], &k5 = k_[4], &k6 = k_[5], &k7 = k_[6];
  for (size_t i = 0; i < n; ++i) stage_[i] = y[i] + h * a21 * k1[i];
  evaluate(t + c2 * h, stage_, k2);
  for (size_t i = 0; i < n; ++i) stage_[i] = y[i] + h * (a31 * k1[i] + a32 * k2[i]);
  evaluate(t + c3 * h, stage_, k3);
  for (size_t i = 0; i < n; ++i) stage_[i] = y[i] + h * (a41 * k1[i] + a42 * k2[i] + a43 * k3[i]);
  evaluate(t + c4 * h, stage_, k4);
  for (size_t i = 0; i < n; ++i)
    stage_[i] = y[i] + h * (a51 * k1[i] + a52 * k2[i] + a53 * k3[i] + a54 * k4[i]);
  evaluate(t + c5 * h, stage_, k5);
  for (size_t i = 0; i < n; ++i)
    stage_[i] = y[i] + h * (a61 * k1[i] + a62 * k2[i] + a63 * k3[i] + a64 * k4[i] + a65 * k5[i]);
  evaluate(t + h, stage_, k6);
  for (size_t i = 0; i < n; ++i)
    trial_[i] = y[i] + h * (a71 * k1[i] + a73 * k3[i] + a74 * k4[i] + a75 * k5[i] + a76 * k6[i]);
  evaluate(t + h, trial_, k7);
  for (size_t i = 0; i < n; ++i)
    error_[i] = h * (e1 * k1[i] + e3 * k3[i] + e4 * k4[i] + e5 * k5[i] + e6 * k6[i] + e7 * k7[i]);
  return error_norm(error_, y, trial_, options_);
}

double OdeIntegrator::attempt_rosenbrock(double h) {
  using namespace rodas;
  const std::vector<double>& y = state_;
  const double t = base_time_;
  const size_t n = y.size(), m = coupled_.size();
  // df/dt again for a step of another size (after a rejected step, or at an event)
  if (h != h_time_rate_) time_rate_for(h);
  // E = I / (gamma h) - J over the coupled states, factorised once for each step size
  if (h != h_factorised_) {
    std::vector<double> matrix(m * m);
    for (size_t r = 0; r < m; ++r) {
      for (size_t c = 0; c < m; ++c) {
        matrix[r * m + c] = (r == c ? 1.0 / (gamma * h) : 0.0) - jacobian_[coupled_[r] * m + c];
      }
    }
    implicit_matrix_.factorise(matrix, m);
    h_factorised_ = h;
  }
  // One stage: k = E^-1 rhs, with rhs = f(t + c h, Y) + h d df/dt + sum_j (C_j / h) k_j
  // given in `k` on entry. The coupled states solve E k = rhs; the other states, whose
  // columns of J are zero, follow from them:
  //   k_r / (gamma h) - sum_c J_rc k_c = rhs_r  ->  k_r = gamma h (rhs_r + sum_c J_rc k_c)
  std::vector<double> coupled_k(m);
  auto solve_stage = [&](std::vector<double>& k) {
    for (size_t c = 0; c < m; ++c) coupled_k[c] = k[coupled_[c]];
    implicit_matrix_.solve(coupled_k);
    for (size_t c = 0; c < m; ++c) k[coupled_[c]] = coupled_k[c];
    for (size_t r = 0; r < n; ++r) {
      if (is_coupled_[r]) continue;
      double sum = k[r];
      for (size_t c = 0; c < m; ++c) sum += jacobian_[r * m + c] * coupled_k[c];
      k[r] = gamma * h * sum;
    }
  };
  std::vector<double>&k1 = k_[0], &k2 = k_[1], &k3 = k_[2], &k4 = k_[3], &k5 = k_[4], &k6 = k_[5];
  const std::vector<double>& f = rates_;
  const std::vector<double>& ft = time_rate_;
  for (size_t i = 0; i < n; ++i) k1[i] = f[i] + h * d1 * ft[i];
  solve_stage(k1);
  for (size_t i = 0; i < n; ++i) stage_[i] = y[i] + a21 * k1[i];
  evaluate(t + c2 * h, stage_, k2);
  for (size_t i = 0; i < n; ++i) k2[i] += h * d2 * ft[i] + C21 * k1[i] / h;
  solve_stage(k2);
  for (size_t i = 0; i < n; ++i) stage_[i] = y[i] + a31 * k1[i] + a32 * k2[i];
  evaluate(t + c3 * h, stage_, k3);
  for (size_t i = 0; i < n; ++i) k3[i] += h * d3 * ft[i] + (C31 * k1[i] + C32 * k2[i]) / h;
  solve_stage(k3);
  for (size_t i = 0; i < n; ++i) stage_[i] = y[i] + a41 * k1[i] + a42 * k2[i] + a43 * k3[i];
  evaluate(t + c4 * h, stage_, k4);
  for (size_t i = 0; i < n; ++i) k4[i] += h * d4 * ft[i] + (C41 * k1[i] + C42 * k2[i] + C43 * k3[i]) / h;
  solve_stage(k4);
  for (size_t i = 0; i < n; ++i) stage_[i] = y[i] + a51 * k1[i] + a52 * k2[i] + a53 * k3[i] + a54 * k4[i];
  evaluate(t + h, stage_, k5);
  for (size_t i = 0; i < n; ++i) k5[i] += (C51 * k1[i] + C52 * k2[i] + C53 * k3[i] + C54 * k4[i]) / h;
  solve_stage(k5);
  for (size_t i = 0; i < n; ++i) stage_[i] += k5[i];  // Y_6, the embedded solution
  evaluate(t + h, stage_, k6);
  for (size_t i = 0; i < n; ++i)
    k6[i] += (C61 * k1[i] + C62 * k2[i] + C63 * k3[i] + C64 * k4[i] + C65 * k5[i]) / h;
  solve_stage(k6);
  for (size_t i = 0; i < n; ++i) {
    trial_[i] = stage_[i] + k6[i];
    error_[i] = k6[i];
  }
  return error_norm(error_, y, trial_, options_);
}

OdeIntegrator::Outcome OdeIntegrator::advance_to(double target) {
  if (new_state_) {
    if (stop_condition_(state_) < 0.0) return Outcome::event;
    new_state_ = false;
    // dormand_prince: f at the base point now (its stages need nothing of the interval)
    if (method_ == IntegrationMethod::dormand_prince) {
      start_at_base(target - time_);
      needs_start_ = false;
    }
  }
  double& h = step_;
  std::string last_failure;  // of a trial step whose derivatives could not be evaluated
  while (target - time_ > options_.time_tolerance) {
    if (++accepted_steps_ + rejected_steps_ > options_.maximum_steps) {
      throw std::runtime_error("integration exceeded the maximum number of steps");
    }
    h = std::min(h, options_.maximum_step);
    const bool shortened = h >= target - time_;
    const double step_size = shortened ? target - time_ : h;
    if (needs_start_) {
      start_at_base(step_size);
      needs_start_ = false;
    }
    const bool rosenbrock = method_ == IntegrationMethod::rosenbrock;
    const double exponent = -(rosenbrock ? rodas::error_exponent : dormand_prince::error_exponent);
    double norm;
    try {
      norm = attempt(step_size);
    } catch (const std::exception& failure) {
      norm = std::numeric_limits<double>::infinity();
      last_failure = failure.what();
    }
    if (!(norm <= 1.0)) {
      --accepted_steps_;
      ++rejected_steps_;
      // rejected: h_new = h max(0.2, 0.9 err^(-1/q)), q the order of the error estimate
      h = step_size * std::max(0.2, 0.9 * std::pow(norm, exponent));
      if (h < options_.minimum_step) {
        throw std::runtime_error("integration step size fell below the minimum" +
                                 (last_failure.empty() ? std::string() : " (" + last_failure + ")"));
      }
      continue;
    }
    // accepted: check the stopping event inside this step
    const double stop_value = stop_condition_(trial_);
    if (stop_value < 0.0) {
      // locate the crossing in (0, step_size) by the Illinois method (regula falsi
      // that halves the weight of a retained end); the stop function is smooth in the
      // step length, so a few trial steps suffice. `high` stays on the stopped side.
      // Each trial: h_trial = h_high - g_high (h_high - h_low) / (g_high - g_low).
      double low = 0.0, high = step_size;
      double low_value = stop_condition_(state_), high_value = stop_value;
      std::vector<double> inside = trial_;
      int retained = 0;  // +1: low retained, -1: high retained
      for (int i = 0; i < 50 && high - low > 1.0e-6 * step_size; ++i) {
        double trial_size = high - high_value * (high - low) / (high_value - low_value);
        if (!(trial_size > low && trial_size < high)) trial_size = 0.5 * (low + high);
        attempt(trial_size);
        const double value = stop_condition_(trial_);
        if (value < 0.0) {
          high = trial_size;
          high_value = value;
          inside = trial_;
          if (retained == 1) low_value *= 0.5;
          retained = 1;
        } else {
          low = trial_size;
          low_value = value;
          if (retained == -1) high_value *= 0.5;
          retained = -1;
        }
        if (value == 0.0) break;
      }
      time_ += high;
      state_ = std::move(inside);
      base_time_ = time_;
      new_state_ = true;
      needs_start_ = true;
      return Outcome::event;
    }
    time_ = shortened ? target : time_ + step_size;
    state_ = trial_;
    base_time_ = time_;
    // accepted: h_new = h min(5, max(0.2, 0.9 err^(-1/q)))
    const double factor = norm > 0.0 ? std::min(5.0, std::max(0.2, 0.9 * std::pow(norm, exponent))) : 5.0;
    if (rosenbrock) {
      ++rosenbrock_steps_;
      needs_start_ = true;  // f, J and df/dt at the new base point
    } else {
      rates_.swap(k_[6]);  // first same as last: k1 of the next step is k7 of this one
      // automatic: every 15 steps (or more, above), the stiffness of the next step from J at
      // the new base point
      if (options_.method == IntegrationMethod::automatic &&
          ++explicit_steps_since_test_ >= explicit_steps_between_tests_) {
        explicit_steps_since_test_ = 0;
        compute_jacobian();
        choose_method(step_size * factor * fastest_rate());
      }
    }
    // after a shortened step, grow from the step the error control asked for
    h = shortened ? std::max(h, step_size * factor) : step_size * factor;
  }
  time_ = target;
  return Outcome::reached_target;
}

}  // namespace ectophys
