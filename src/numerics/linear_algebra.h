// Small dense linear systems A x = b: the Rosenbrock stages (ode_solver.cpp), the minerals of the
// energy budget's mass balance (deb/mass_balance.cpp).

#ifndef ECTOPHYS_NUMERICS_LINEAR_ALGEBRA_H
#define ECTOPHYS_NUMERICS_LINEAR_ALGEBRA_H

#include "../base/types.h"
#include "../base/errors.h"

#include <assert.h>
#include <math.h>
#include <string.h>

// LU with partial pivoting, P A = L U (Golub and Van Loan 2013, Alg. 3.4.1; Press et al. 1992
// ludcmp, lubksb): L (unit diagonal) and U stored in place of A; one factorisation, every solve.
const u64 max_lu_rows = 16; // states of an integration (ode_solver.h)
struct LuFactors
{
    f64 lu[max_lu_rows * max_lu_rows]; // n x n by rows
    u64 pivot[max_lu_rows];            // row swapped with row k at step k
    u64 n;
};

static void lu_factorise(LuFactors *factors, const f64 *a, u64 n)
{
    assert(n <= max_lu_rows);
    memcpy(factors->lu, a, n * n * sizeof(f64));
    factors->n = n;
    f64 *lu = factors->lu; // row i, column j at lu[i * n + j]
    for (u64 k = 0; k < n; ++k)
    {
        u64 largest = k;
        for (u64 i = k + 1; i < n; ++i)
        {
            if (fabs(lu[i * n + k]) > fabs(lu[largest * n + k]))
            {
                largest = i;
            }
        }
        if (!(fabs(lu[largest * n + k]) > 0.0)) // zero or NaN
        {
            fail("singular matrix");
            return;
        }
        factors->pivot[k] = largest;
        if (largest != k)
        {
            for (u64 j = 0; j < n; ++j)
            {
                swap(&lu[k * n + j], &lu[largest * n + j]);
            }
        }
        for (u64 i = k + 1; i < n; ++i)
        {
            const f64 l = lu[i * n + k] /= lu[k * n + k];
            for (u64 j = k + 1; j < n; ++j)
            {
                lu[i * n + j] -= l * lu[k * n + j];
            }
        }
    }
}

static void lu_solve(const LuFactors *factors, f64 *b)
{
    const u64 n = factors->n;
    const f64 *lu = factors->lu;
    for (u64 k = 0; k < n; ++k)
    {
        if (factors->pivot[k] != k)
        {
            swap(&b[k], &b[factors->pivot[k]]);
        }
    }
    for (u64 i = 1; i < n; ++i)
    {
        for (u64 j = 0; j < i; ++j)
        {
            b[i] -= lu[i * n + j] * b[j];
        }
    }
    for (u64 i = n; i-- > 0;)
    {
        for (u64 j = i + 1; j < n; ++j)
        {
            b[i] -= lu[i * n + j] * b[j];
        }
        b[i] /= lu[i * n + i];
    }
}

#endif
