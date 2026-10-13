// Adaptive integrators of a system of ordinary differential equations, dy/dt = f(t, y),
// driven by the caller: advance_to(t) integrates to time t, or stops earlier at an event,
// the first point where the stop condition becomes negative (located within the step by
// the Illinois method). The caller then decides what to do: stop, or change the state
// with set_state() and continue. The methods (IntegrationMethod) share the step-size
// control and the events:
//   dormand_prince  explicit Runge-Kutta 5(4) (Dormand and Prince 1980; Hairer, Norsett and
//                   Wanner 1993, Sec. II.5): 6 evaluations of f per step. Its steps must
//                   stay below about 3.3 time constants of the fastest part of the system (a
//                   small or wet body, a thin shell, a body in water), however slowly the
//                   environment changes.
//   rosenbrock      linearly implicit Rodas4 (Hairer and Wanner 1996, Sec. IV.7, their code
//                   RODAS): 6 evaluations of f and a Jacobian per step, but stable at any
//                   step (L-stable), so its steps follow the environment, not the body.
//   automatic       each in turn, by the stiffness of the moment: Dormand-Prince while its
//                   steps are limited by accuracy, Rosenbrock while they would be limited
//                   by stability (as LSODA chooses, Petzold 1983).
//
//   OdeIntegrator integrator(derivatives, stop_condition, state, start_time, options);
//   for (double t : targets) {
//     while (integrator.advance_to(t) == OdeIntegrator::Outcome::event) {
//       ... handle the event, e.g. integrator.set_state(changed_state) ...
//     }
//     ... output at t: integrator.state() ...
//   }

#ifndef ECTOPHYS_NUMERICS_ODE_SOLVER_H
#define ECTOPHYS_NUMERICS_ODE_SOLVER_H

#include <functional>
#include <vector>

#include "linear_algebra.h"

namespace ectophys {

enum class IntegrationMethod { dormand_prince, rosenbrock, automatic };

struct SolverOptions {
  IntegrationMethod method = IntegrationMethod::dormand_prince;
  std::vector<double> relative_tolerance;  // one per state
  std::vector<double> absolute_tolerance;  // one per state
  double initial_step = 1.0;               // s
  double maximum_step = 600.0;             // s
  double minimum_step = 1.0e-6;            // s
  double time_tolerance = 0.0;             // times closer than this are the same, s
  long maximum_steps = 100000000;
  // rosenbrock: the states the rates depend on, whose columns of the Jacobian are computed;
  // the others are totals that only accumulate (for example the water lost so far), whose
  // columns are zero. Empty: every state.
  std::vector<size_t> coupled_states;
};

using DerivativeFunction =
    std::function<void(double time, const std::vector<double>& state, std::vector<double>& rates)>;
// The event happens where this function first becomes negative.
using StopFunction = std::function<double(const std::vector<double>& state)>;

class OdeIntegrator {
 public:
  enum class Outcome { reached_target, event };

  OdeIntegrator(DerivativeFunction derivatives, StopFunction stop_condition,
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
  long evaluations() const { return evaluations_; }            // of the derivative function
  long rosenbrock_steps() const { return rosenbrock_steps_; }  // of the accepted steps
  long method_switches() const { return method_switches_; }    // automatic

 private:
  // what a step of size h needs at its base point: f (and for rosenbrock the Jacobian and
  // df/dt)
  void start_at_base(double h);
  void compute_jacobian();       // rosenbrock: J at the base point
  void time_rate_for(double h);  // rosenbrock: df/dt at the base point, for a step of size h
  // trial step of size h from the base point, into trial_; returns the scaled error norm
  double attempt(double h);
  double attempt_dormand_prince(double h);
  double attempt_rosenbrock(double h);
  void evaluate(double t, const std::vector<double>& y, std::vector<double>& rates);
  // automatic: the method of the next steps, from the stiffness h |lambda| of a step of
  // size h (ode_solver.cpp)
  void choose_method(double stiffness);
  // rosenbrock: an upper bound of the fastest rate |lambda| of the system, from J
  double fastest_rate() const;

  DerivativeFunction derivatives_;
  StopFunction stop_condition_;
  SolverOptions options_;
  IntegrationMethod method_;  // of the next step: dormand_prince or rosenbrock
  double time_;
  std::vector<double> state_;
  double base_time_;    // time of the base point of the steps (time_ can be snapped to a
                        // target within the time tolerance)
  double step_;         // the step the error control asks for; a step shortened to land
                        // on a target does not reduce it
  bool new_state_ = true;    // the state is new (construction, set_state, event): check the stop condition
  bool needs_start_ = true;  // what the base point needs must be (re)computed
  long accepted_steps_ = 0, rejected_steps_ = 0, evaluations_ = 0;
  long rosenbrock_steps_ = 0, method_switches_ = 0;
  // automatic: the explicit steps since the last test of stiffness and between tests, the
  // implicit steps since the switch and the short ones among the last (choose_method())
  int explicit_steps_since_test_ = 0, explicit_steps_between_tests_ = 15;
  int implicit_steps_ = 0, short_implicit_steps_ = 0;
  // the rates at the base point (f), the stages, the trial state and its error estimate
  std::vector<double> rates_, stage_, trial_, error_;
  std::vector<std::vector<double>> k_;  // the stages k_1 ... k_7
  // rosenbrock: the coupled states (indices), the Jacobian J (one row per state, one column
  // per coupled state), df/dt, and the factorised matrix I / (gamma h) - J of the coupled
  // states for the step size h_factorised_
  std::vector<size_t> coupled_;
  std::vector<char> is_coupled_;
  std::vector<double> jacobian_, time_rate_;
  LuDecomposition implicit_matrix_;
  double h_factorised_ = 0.0;
  double h_time_rate_ = 0.0;  // the step size df/dt was computed for
};

}  // namespace ectophys

#endif
