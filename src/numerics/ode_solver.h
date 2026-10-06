// Adaptive Dormand-Prince 5(4) Runge-Kutta integrator (Dormand and Prince 1980; Hairer,
// Norsett and Wanner 1993),
// driven by the caller: advance_to(t) integrates to time t, or stops earlier at an event,
// the first point where the stop condition becomes negative (located within the step by
// the Illinois method). The caller then decides what to do: stop, or change the state
// with set_state() and continue.
//
//   DormandPrince integrator(derivatives, stop_condition, state, start_time, options);
//   for (double t : targets) {
//     while (integrator.advance_to(t) == DormandPrince::Outcome::event) {
//       ... handle the event, e.g. integrator.set_state(changed_state) ...
//     }
//     ... output at t: integrator.state() ...
//   }

#ifndef ECTOPHYS_NUMERICS_ODE_SOLVER_H
#define ECTOPHYS_NUMERICS_ODE_SOLVER_H

#include <functional>
#include <vector>

namespace ectophys {

struct SolverOptions {
  double relative_tolerance = 1.0e-6;
  std::vector<double> absolute_tolerance;  // one per state
  double initial_step = 1.0;               // s
  double maximum_step = 600.0;             // s
  double minimum_step = 1.0e-6;            // s
  double time_tolerance = 0.0;             // times closer than this are the same, s
  long maximum_steps = 100000000;
};

using DerivativeFunction =
    std::function<void(double time, const std::vector<double>& state, std::vector<double>& rates)>;
// The event happens where this function first becomes negative.
using StopFunction = std::function<double(const std::vector<double>& state)>;

class DormandPrince {
 public:
  enum class Outcome { reached_target, event };

  DormandPrince(DerivativeFunction derivatives, StopFunction stop_condition,
                std::vector<double> initial_state, double start_time, SolverOptions options);

  // Integrates to target_time (steps never cross it). Returns event, with time() and
  // state() at the event, if the stop condition becomes negative first, or is negative at
  // the start (after construction or set_state()).
  // A trial step in which the derivative function throws (for example at an
  // unphysical intermediate state of a too long step) is rejected and retried shorter.
  Outcome advance_to(double target_time);
  // Replaces the state at the current time (for example after an event); the
  // integration continues from it with the same step size.
  void set_state(const std::vector<double>& state);
  // Starts the step-size control again from the initial step (when the dynamics change,
  // for example when the derivative function changes).
  void restart_step();

  double time() const { return time_; }
  const std::vector<double>& state() const { return state_; }
  long accepted_steps() const { return accepted_steps_; }
  long rejected_steps() const { return rejected_steps_; }

 private:
  double attempt(double h);  // trial step of size h from the base point, into trial_

  DerivativeFunction derivatives_;
  StopFunction stop_condition_;
  SolverOptions options_;
  double time_;
  std::vector<double> state_;
  double base_time_;    // time of the base point of the steps (time_ can be snapped to a
                        // target within the time tolerance, as before)
  double step_;         // the step the error control asks for; a step shortened to land
                        // on a target does not reduce it
  bool needs_start_ = true;  // the derivatives at the base point must be (re)computed
  long accepted_steps_ = 0, rejected_steps_ = 0;
  std::vector<double> k1_, k2_, k3_, k4_, k5_, k6_, k7_, stage_, trial_, error_;
};

}  // namespace ectophys

#endif
