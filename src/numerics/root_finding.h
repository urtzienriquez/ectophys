// Root finding for the scalar balances (skin energy balance, steady state).

#ifndef ECTOPHYS_NUMERICS_ROOT_FINDING_H
#define ECTOPHYS_NUMERICS_ROOT_FINDING_H

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

namespace ectophys
{

// Root finders for a scalar function. They are templates, defined here, so that the
// function is inlined into the solver loop: the skin balance is solved at every
// evaluation of the derivatives, and is the inner loop of the model.

// Brent's method from a bracket [a, b] with function values fa, fb of opposite sign
// (Brent 1973; as zbrent in Press et al. 1992): inverse quadratic interpolation through
// the last three points, or the secant step when only two differ, falling back on
// bisection, b + (c - b) / 2, when the interpolated step is not good enough.
template <class Function>
double brent_root(const Function &function, double a, double fa, double b, double fb, double tolerance)
{
    if (fa == 0.0)
        return a;
    if (fb == 0.0)
        return b;
    double c = a, fc = fa, d = b - a, e = d;
    for (int iteration = 0; iteration < 200; ++iteration)
    {
        if (fb * fc > 0.0)
        {
            c = a;
            fc = fa;
            d = e = b - a;
        }
        if (std::fabs(fc) < std::fabs(fb))
        {
            a = b;
            b = c;
            c = a;
            fa = fb;
            fb = fc;
            fc = fa;
        }
        const double tol = 2.0e-15 * std::fabs(b) + 0.5 * tolerance;
        const double middle = 0.5 * (c - b);
        if (std::fabs(middle) <= tol || fb == 0.0)
            return b;
        if (std::fabs(e) >= tol && std::fabs(fa) > std::fabs(fb))
        {
            double p, q, r;
            const double s = fb / fa;
            if (a == c)
            {
                p = 2.0 * middle * s;
                q = 1.0 - s;
            }
            else
            {
                q = fa / fc;
                r = fb / fc;
                p = s * (2.0 * middle * q * (q - r) - (b - a) * (r - 1.0));
                q = (q - 1.0) * (r - 1.0) * (s - 1.0);
            }
            if (p > 0.0)
                q = -q;
            p = std::fabs(p);
            if (2.0 * p < std::min(3.0 * middle * q - std::fabs(tol * q), std::fabs(e * q)))
            {
                e = d;
                d = p / q;
            }
            else
            {
                d = middle;
                e = d;
            }
        }
        else
        {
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
double find_root(const Function &function, double lower, double upper, double tolerance = 1.0e-9)
{
    double a = lower, b = upper;
    double fa = function(a), fb = function(b);
    for (int i = 0; i < 20 && fa * fb > 0.0; ++i)
    {
        const double width = b - a;
        a -= width;
        b += width;
        fa = function(a);
        fb = function(b);
    }
    if (fa * fb > 0.0)
    {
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
double find_root_near(const Function &function, double guess, double step, double lower, double upper,
                      double tolerance = 1.0e-9)
{
    double a = guess, fa = function(a);
    if (fa == 0.0)
        return a;
    double b = std::min(guess + step, upper), fb = function(b);
    for (int i = 0; i < 60 && fa * fb > 0.0; ++i)
    {
        step *= 2.0;
        if (std::fabs(fb) < std::fabs(fa))
        { // toward zero beyond b
            if (b >= upper)
                break;
            a = b;
            fa = fb;
            b = std::min(a + step, upper);
            fb = function(b);
        }
        else
        { // toward zero beyond a, away from b
            if (a <= lower)
                break;
            b = a;
            fb = fa;
            a = std::max(b - step, lower);
            fa = function(a);
        }
    }
    if (!(fa * fb <= 0.0))
        return find_root(function, lower, upper, tolerance); // also NaN
    return brent_root(function, a, fa, b, fb, tolerance);
}

// Root near a guess x0 by the secant method,
//   x_{n+1} = x_n - f_n (x_n - x_{n-1}) / (f_n - f_{n-1}),
// from x0 and a second point x1: a Newton step x1 = x0 - f(x0) / slope when the slope near
// the root is known (for example from the previous solve), else x0 + step. Once two points
// bracket the root, a step that leaves the bracket is replaced by bisection. The root is the
// last point evaluated, x_n, when the next step would be shorter than the tolerance (the
// secant method converges faster than linearly, so the error is below that step). Where the
// function is not smooth (the last two secant slopes differ by more than a factor 2, as
// across a jump, where the secant slope is large and the step short, far from a root),
// Brent's method finishes in the bracket. On return *slope is the last secant slope. A step beyond a limit stops at it.
// Falls back on find_root between the limits after 30 steps, or when a value is not finite.
template <class Function>
double find_root_secant(const Function &function, double x0, double slope_guess, double step, double lower,
                        double upper, double tolerance, double *slope = nullptr)
{
    auto fallback = [&]
    {
        if (slope)
            *slope = std::numeric_limits<double>::quiet_NaN();
        return find_root(function, lower, upper, tolerance);
    };
    double x_previous = x0, f_previous = function(x0);
    if (f_previous == 0.0)
        return x0;
    if (!std::isfinite(f_previous))
        return fallback();
    const bool newton = std::isfinite(slope_guess) && slope_guess != 0.0;
    double x = newton ? x0 - f_previous / slope_guess : x0 + step;
    // the bracket of the root, once known (low_x, high_x with values of opposite sign)
    double low_x = std::numeric_limits<double>::quiet_NaN(), high_x = low_x, low_f = 0.0;
    double previous_slope = std::numeric_limits<double>::quiet_NaN();
    for (int iteration = 0; iteration < 30; ++iteration)
    {
        if (std::isnan(x))
            return fallback();
        x = std::min(std::max(x, lower), upper);
        if (x == x_previous)
            return fallback();
        const double f = function(x);
        if (f == 0.0)
            return x;
        if (!std::isfinite(f))
            return fallback();
        if (f * f_previous < 0.0)
        { // x and x_previous bracket the root
            low_x = x_previous;
            low_f = f_previous;
            high_x = x;
        }
        else if (!std::isnan(low_x) && f * low_f > 0.0)
        {
            low_x = x; // the bracket shrinks from the side of x
            low_f = f;
        }
        else if (!std::isnan(low_x))
        {
            high_x = x;
        }
        const double secant_slope = (f - f_previous) / (x - x_previous);
        if (slope)
            *slope = secant_slope;
        double next = x - f / secant_slope;
        if (!std::isnan(low_x) && !(next > std::min(low_x, high_x) && next < std::max(low_x, high_x)))
        {
            next = 0.5 * (low_x + high_x); // bisection
        }
        const double reference_slope = std::isnan(previous_slope) ? slope_guess : previous_slope;
        const double ratio = secant_slope / reference_slope;
        const bool smooth = std::isnan(reference_slope) || (ratio > 0.5 && ratio < 2.0);
        if (!smooth && !std::isnan(low_x))
        {
            if (slope)
                *slope = std::numeric_limits<double>::quiet_NaN();
            const double high_f = high_x == x ? f : function(high_x);
            return brent_root(function, low_x, low_f, high_x, high_f, tolerance);
        }
        if (std::fabs(next - x) < tolerance && smooth)
            return x;
        previous_slope = secant_slope;
        x_previous = x;
        f_previous = f;
        x = next;
    }
    return fallback();
}

} // namespace ectophys

#endif
