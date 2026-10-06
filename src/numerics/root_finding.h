// Root finding for the scalar balances (skin energy balance, steady state).

#ifndef ECTOPHYS_NUMERICS_ROOT_FINDING_H
#define ECTOPHYS_NUMERICS_ROOT_FINDING_H

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

namespace ectophys {

// Root finders for a scalar function. They are templates, defined here, so that the
// function is inlined into the solver loop: the skin balance is solved at every
// evaluation of the derivatives, and is the inner loop of the model.

// Brent's method from a bracket [a, b] with function values fa, fb of opposite sign
// (Brent 1973; as zbrent in Press et al. 1992): inverse quadratic interpolation through
// the last three points, or the secant step when only two differ, falling back on
// bisection, b + (c - b) / 2, when the interpolated step is not good enough.
template <class Function>
double brent_root(const Function& function, double a, double fa, double b, double fb,
                  double tolerance) {
  if (fa == 0.0) return a;
  if (fb == 0.0) return b;
  double c = a, fc = fa, d = b - a, e = d;
  for (int iteration = 0; iteration < 200; ++iteration) {
    if (fb * fc > 0.0) {
      c = a;
      fc = fa;
      d = e = b - a;
    }
    if (std::fabs(fc) < std::fabs(fb)) {
      a = b; b = c; c = a;
      fa = fb; fb = fc; fc = fa;
    }
    const double tol = 2.0e-15 * std::fabs(b) + 0.5 * tolerance;
    const double middle = 0.5 * (c - b);
    if (std::fabs(middle) <= tol || fb == 0.0) return b;
    if (std::fabs(e) >= tol && std::fabs(fa) > std::fabs(fb)) {
      double p, q, r;
      const double s = fb / fa;
      if (a == c) {
        p = 2.0 * middle * s;
        q = 1.0 - s;
      } else {
        q = fa / fc;
        r = fb / fc;
        p = s * (2.0 * middle * q * (q - r) - (b - a) * (r - 1.0));
        q = (q - 1.0) * (r - 1.0) * (s - 1.0);
      }
      if (p > 0.0) q = -q;
      p = std::fabs(p);
      if (2.0 * p < std::min(3.0 * middle * q - std::fabs(tol * q), std::fabs(e * q))) {
        e = d;
        d = p / q;
      } else {
        d = middle;
        e = d;
      }
    } else {
      d = middle;
      e = d;
    }
    a = b;
    fa = fb;
    b += std::fabs(d) > tol ? d : (middle > 0.0 ? tol : -tol);
    fb = function(b);
  }
  return b;
}

// Root between lower and upper; the bracket is widened if needed.
template <class Function>
double find_root(const Function& function, double lower, double upper, double tolerance = 1.0e-9) {
  double a = lower, b = upper;
  double fa = function(a), fb = function(b);
  for (int i = 0; i < 20 && fa * fb > 0.0; ++i) {
    const double width = b - a;
    a -= width;
    b += width;
    fa = function(a);
    fb = function(b);
  }
  if (fa * fb > 0.0) {
    throw std::runtime_error("could not bracket a root: f(" + std::to_string(a) + ") = " + std::to_string(fa) +
                             ", f(" + std::to_string(b) + ") = " + std::to_string(fb));
  }
  return brent_root(function, a, fa, b, fb, tolerance);
}

// Root near a guess, within [lower, upper]: the bracket is searched from the guess with
// steps that double, on the side where the function moves toward zero. Two evaluations
// bracket the root when it lies within `step` of the guess. If the search reaches a
// limit without bracketing a root, or meets a value that is not finite, the root is
// searched between the limits as find_root does.
template <class Function>
double find_root_near(const Function& function, double guess, double step, double lower,
                      double upper, double tolerance = 1.0e-9) {
  double a = guess, fa = function(a);
  if (fa == 0.0) return a;
  double b = std::min(guess + step, upper), fb = function(b);
  for (int i = 0; i < 60 && fa * fb > 0.0; ++i) {
    step *= 2.0;
    if (std::fabs(fb) < std::fabs(fa)) {  // toward zero beyond b
      if (b >= upper) break;
      a = b;
      fa = fb;
      b = std::min(a + step, upper);
      fb = function(b);
    } else {  // toward zero beyond a, away from b
      if (a <= lower) break;
      b = a;
      fb = fa;
      a = std::max(b - step, lower);
      fa = function(a);
    }
  }
  if (!(fa * fb <= 0.0)) return find_root(function, lower, upper, tolerance);  // also NaN
  return brent_root(function, a, fa, b, fb, tolerance);
}

}  // namespace ectophys

#endif
