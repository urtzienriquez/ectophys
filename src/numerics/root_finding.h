// Root finding for the scalar balances (skin energy balance, steady state).

#ifndef ECTOPHYS_NUMERICS_ROOT_FINDING_H
#define ECTOPHYS_NUMERICS_ROOT_FINDING_H

#include "../base/types.h"
#include "../base/errors.h"

#include <assert.h>
#include <math.h>

// A scalar function and its data. Each finder is compiled once and calls the function through
// the pointer.

typedef f64 RootFunction(void *data, f64 x);

// error of a function that is not a number (cold)
__attribute__((cold, noinline)) static void fail_not_a_number(f64 x)
{
    fail("root search: the function is not a number at %g", x);
}

// Brent's method from a bracket [a, b], fa and fb of opposite sign (Brent 1973; Press et al.
// 1992 zbrent): inverse quadratic interpolation, or secant, falling back on bisection.
static f64 brent_root(RootFunction *function, void *data, f64 a, f64 fa, f64 b, f64 fb, f64 tolerance)
{
    if (fa == 0.0)
    {
        return a;
    }
    if (fb == 0.0)
    {
        return b;
    }
    f64 c = a, fc = fa, d = b - a, e = d;
    for (u64 iteration = 0; iteration < 200; ++iteration)
    {
        if (fb * fc > 0.0)
        {
            c = a;
            fc = fa;
            d = e = b - a;
        }
        if (fabs(fc) < fabs(fb))
        {
            a = b;
            b = c;
            c = a;
            fa = fb;
            fb = fc;
            fc = fa;
        }
        const f64 tol = 2.0e-15 * fabs(b) + 0.5 * tolerance;
        const f64 middle = 0.5 * (c - b);
        if (fabs(middle) <= tol || fb == 0.0)
        {
            return b;
        }
        if (fabs(e) >= tol && fabs(fa) > fabs(fb))
        {
            f64 p, q, r;
            const f64 s = fb / fa;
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
            {
                q = -q;
            }
            p = fabs(p);
            if (2.0 * p < minimum(3.0 * middle * q - fabs(tol * q), fabs(e * q)))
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
        b += fabs(d) > tol ? d : (middle > 0.0 ? tol : -tol);
        fb = function(data, b);
        if (isnan(fb))
        {
            fail_not_a_number(b);
            return {};
        }
    }
    return b;
}

// error of a bracket that does not change sign (cold)
__attribute__((cold, noinline)) static void fail_to_bracket(f64 a, f64 fa, f64 b, f64 fb)
{
    fail("could not bracket a root: f(%f) = %f, f(%f) = %f", a, fa, b, fb);
}

// Root between lower and upper; the bracket is widened if needed.
static f64 find_root(RootFunction *function, void *data, f64 lower, f64 upper, f64 tolerance)
{
    assert(!(lower > upper)); // a NaN is handled below
    f64 a = lower, b = upper;
    f64 fa = function(data, a), fb = function(data, b);
    for (u64 i = 0; i < 20 && fa * fb > 0.0; ++i)
    {
        const f64 width = b - a;
        a -= width;
        b += width;
        fa = function(data, a);
        fb = function(data, b);
    }
    if (!(fa * fb <= 0.0)) // NaN too
    {
        fail_to_bracket(a, fa, b, fb);
        return {};
    }
    return brent_root(function, data, a, fa, b, fb, tolerance);
}

// the secant method gives up: root between the limits, no slope
static f64 secant_fallback(RootFunction *function, void *data, f64 lower, f64 upper, f64 tolerance, f64 *slope)
{
    *slope = NAN;
    return find_root(function, data, lower, upper, tolerance);
}

// Root near x0 by the secant method, x_{n+1} = x_n - f_n (x_n - x_{n-1}) / (f_n - f_{n-1}),
// second point x1 = x0 - f(x0) / slope if slope is known, else x0 + step. Once bracketed, a
// step leaving the bracket becomes bisection. Returns x_n when the next step is below the
// tolerance. Non-smooth (last two secant slopes differ by > 2x): Brent finishes in the bracket.
// Steps stop at the limits. *slope is the last secant slope. Falls back on find_root after 30
// steps or a non-finite value.
static f64 find_root_secant(RootFunction *function, void *data, f64 x0, f64 slope_guess, f64 step, f64 lower, f64 upper,
                            f64 tolerance, f64 *slope)
{
    assert(!(lower > upper)); // a NaN is handled below
    f64 x_previous = x0, f_previous = function(data, x0);
    if (f_previous == 0.0)
    {
        return x0;
    }
    if (!isfinite(f_previous))
    {
        return secant_fallback(function, data, lower, upper, tolerance, slope);
    }
    const bool newton = isfinite(slope_guess) && slope_guess != 0.0;
    f64 x = newton ? x0 - f_previous / slope_guess : x0 + step;
    // the bracket, once known (low_x, high_x of opposite sign)
    f64 low_x = NAN, high_x = low_x, low_f = 0.0, high_f = 0.0;
    f64 previous_slope = NAN;
    for (u64 iteration = 0; iteration < 30; ++iteration)
    {
        if (isnan(x))
        {
            return secant_fallback(function, data, lower, upper, tolerance, slope);
        }
        x = minimum(maximum(x, lower), upper);
        if (x == x_previous)
        {
            return secant_fallback(function, data, lower, upper, tolerance, slope);
        }
        const f64 f = function(data, x);
        if (f == 0.0)
        {
            return x;
        }
        if (!isfinite(f))
        {
            return secant_fallback(function, data, lower, upper, tolerance, slope);
        }
        if (f * f_previous < 0.0)
        { // x and x_previous bracket the root
            low_x = x_previous;
            low_f = f_previous;
            high_x = x;
            high_f = f;
        }
        else if (!isnan(low_x) && f * low_f > 0.0)
        {
            low_x = x; // shrinks from the side of x
            low_f = f;
        }
        else if (!isnan(low_x))
        {
            high_x = x;
            high_f = f;
        }
        const f64 secant_slope = (f - f_previous) / (x - x_previous);
        *slope = secant_slope;
        f64 next = x - f / secant_slope;
        if (!isnan(low_x) && !(next > minimum(low_x, high_x) && next < maximum(low_x, high_x)))
        {
            next = 0.5 * (low_x + high_x); // bisection
        }
        const f64 reference_slope = isnan(previous_slope) ? slope_guess : previous_slope;
        const f64 ratio = secant_slope / reference_slope;
        const bool smooth = isnan(reference_slope) || (ratio > 0.5 && ratio < 2.0);
        if (!smooth && !isnan(low_x))
        {
            *slope = NAN;
            return brent_root(function, data, low_x, low_f, high_x, high_f, tolerance);
        }
        if (fabs(next - x) < tolerance && smooth)
        {
            return x;
        }
        previous_slope = secant_slope;
        x_previous = x;
        f_previous = f;
        x = next;
    }
    return secant_fallback(function, data, lower, upper, tolerance, slope);
}

#endif
