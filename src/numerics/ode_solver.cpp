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
//   err = sqrt( (1/n) sum_i (e_i / sc_i)^2 ),  sc_i = atol_i + rtol max(|y_i|, |y_new,i|)
// a step is accepted when err <= 1
double error_norm(const std::vector<double>& error, const std::vector<double>& y,
                  const std::vector<double>& y_new, const SolverOptions& options) {
  double sum = 0.0;
  for (size_t i = 0; i < y.size(); ++i) {
    const double scale = options.absolute_tolerance[i] +
                         options.relative_tolerance * std::max(std::fabs(y[i]), std::fabs(y_new[i]));
    sum += (error[i] / scale) * (error[i] / scale);
  }
  const double norm = std::sqrt(sum / static_cast<double>(y.size()));
  return std::isfinite(norm) ? norm : std::numeric_limits<double>::infinity();
}

// Dormand-Prince 5(4) coefficients (Dormand and Prince 1980; Hairer et al. 1993 Table
// II.5.2): stages k_j = f(t + c_j h, y + h sum_l a_jl k_l); the 5th-order solution is
// y_new = y + h sum_j b_j k_j (b_j = a7j, so k7 is the first stage of the next step), and
// the error estimate e = h sum_j (b_j - b*_j) k_j with the 4th-order weights b*_j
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

const double error_exponent = 1.0 / 5.0;

}  // namespace

DormandPrince::DormandPrince(DerivativeFunction derivatives, StopFunction stop_condition,
                             std::vector<double> initial_state, double start_time,
                             SolverOptions options)
    : derivatives_(std::move(derivatives)),
      stop_condition_(std::move(stop_condition)),
      options_(std::move(options)),
      time_(start_time),
      state_(std::move(initial_state)),
      base_time_(start_time),
      step_(std::min(options_.initial_step, options_.maximum_step)) {
  const size_t n = state_.size();
  if (options_.absolute_tolerance.size() != n) {
    throw std::invalid_argument("absolute_tolerance must have one value per state");
  }
  for (std::vector<double>* v : {&k1_, &k2_, &k3_, &k4_, &k5_, &k6_, &k7_, &stage_, &trial_, &error_}) {
    v->assign(n, 0.0);
  }
}

void DormandPrince::restart_step() { step_ = std::min(options_.initial_step, options_.maximum_step); }

void DormandPrince::set_state(const std::vector<double>& state) {
  state_ = state;
  base_time_ = time_;
  needs_start_ = true;
}

double DormandPrince::attempt(double h) {
  const std::vector<double>& y = state_;
  const double t = base_time_;
  const size_t n = y.size();
  for (size_t i = 0; i < n; ++i) stage_[i] = y[i] + h * a21 * k1_[i];
  derivatives_(t + c2 * h, stage_, k2_);
  for (size_t i = 0; i < n; ++i) stage_[i] = y[i] + h * (a31 * k1_[i] + a32 * k2_[i]);
  derivatives_(t + c3 * h, stage_, k3_);
  for (size_t i = 0; i < n; ++i) stage_[i] = y[i] + h * (a41 * k1_[i] + a42 * k2_[i] + a43 * k3_[i]);
  derivatives_(t + c4 * h, stage_, k4_);
  for (size_t i = 0; i < n; ++i)
    stage_[i] = y[i] + h * (a51 * k1_[i] + a52 * k2_[i] + a53 * k3_[i] + a54 * k4_[i]);
  derivatives_(t + c5 * h, stage_, k5_);
  for (size_t i = 0; i < n; ++i)
    stage_[i] = y[i] + h * (a61 * k1_[i] + a62 * k2_[i] + a63 * k3_[i] + a64 * k4_[i] + a65 * k5_[i]);
  derivatives_(t + h, stage_, k6_);
  for (size_t i = 0; i < n; ++i)
    trial_[i] = y[i] + h * (a71 * k1_[i] + a73 * k3_[i] + a74 * k4_[i] + a75 * k5_[i] + a76 * k6_[i]);
  derivatives_(t + h, trial_, k7_);
  for (size_t i = 0; i < n; ++i)
    error_[i] = h * (e1 * k1_[i] + e3 * k3_[i] + e4 * k4_[i] + e5 * k5_[i] + e6 * k6_[i] + e7 * k7_[i]);
  return error_norm(error_, y, trial_, options_);
}

DormandPrince::Outcome DormandPrince::advance_to(double target) {
  if (needs_start_) {
    if (stop_condition_(state_) < 0.0) return Outcome::event;
    derivatives_(base_time_, state_, k1_);
    needs_start_ = false;
  }
  const double exponent = -error_exponent;
  double& h = step_;
  std::string last_failure;  // of a trial step whose derivatives could not be evaluated
  while (target - time_ > options_.time_tolerance) {
    if (++accepted_steps_ + rejected_steps_ > options_.maximum_steps) {
      throw std::runtime_error("integration exceeded the maximum number of steps");
    }
    h = std::min(h, options_.maximum_step);
    const bool shortened = h >= target - time_;
    const double step_size = shortened ? target - time_ : h;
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
      // rejected: h_new = h max(0.2, 0.9 err^(-1/5))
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
      needs_start_ = true;
      return Outcome::event;
    }
    time_ = shortened ? target : time_ + step_size;
    state_ = trial_;
    base_time_ = time_;
    k1_.swap(k7_);  // first same as last
    // accepted: h_new = h min(5, max(0.2, 0.9 err^(-1/5)))
    const double factor = norm > 0.0 ? std::min(5.0, std::max(0.2, 0.9 * std::pow(norm, exponent))) : 5.0;
    // after a shortened step, grow from the step the error control asked for
    h = shortened ? std::max(h, step_size * factor) : step_size * factor;
  }
  time_ = target;
  return Outcome::reached_target;
}

}  // namespace ectophys
