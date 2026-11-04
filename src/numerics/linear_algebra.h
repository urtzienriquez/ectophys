// Small dense linear systems, A x = b, for the implicit stages of the Rosenbrock integrator
// (ode_solver.cpp): A is at most a few rows (the temperatures and the body mass).

#ifndef ECTOPHYS_NUMERICS_LINEAR_ALGEBRA_H
#define ECTOPHYS_NUMERICS_LINEAR_ALGEBRA_H

#include "../core/types.h"
#include "../core/errors.h"

#include <assert.h>
#include <math.h>
#include <vector>

// LU decomposition with partial pivoting, P A = L U (Golub and Van Loan 2013, Algorithm
// 3.4.1; as ludcmp and lubksb in Press et al. 1992). lu_factorise() stores L (below the
// diagonal, unit diagonal) and U (on and above it) in place of A; lu_solve() then gives x
// for any b by forward and back substitution, so one factorisation serves every stage.
// The buffers are kept and reused from one factorisation to the next.
struct LuFactors
{
    std::vector<f64> lu;    // L and U, n x n by rows
    std::vector<u64> pivot; // the row swapped with row k at step k
    u64 n;
};

static void lu_factorise(LuFactors *f, const f64 *a, u64 n)
{
    f->lu.assign(a, a + n * n);
    f->n = n;
    f->pivot.resize(n);
    f64 *lu = f->lu.data(); // row i, column j at lu[i * n + j]
    for (u64 k = 0; k < n; ++k)
    {
        u64 largest = k;
        for (u64 i = k + 1; i < n; ++i)
        {
            if (fabs(lu[i * n + k]) > fabs(lu[largest * n + k]))
                largest = i;
        }
        if (!(lu[largest * n + k] != 0.0))
        {
            fail("singular matrix in the implicit stages");
            return;
        }
        f->pivot[k] = largest;
        if (largest != k)
        {
            for (u64 j = 0; j < n; ++j)
                swap(&lu[k * n + j], &lu[largest * n + j]);
        }
        for (u64 i = k + 1; i < n; ++i)
        {
            const f64 l = lu[i * n + k] /= lu[k * n + k];
            for (u64 j = k + 1; j < n; ++j)
                lu[i * n + j] -= l * lu[k * n + j];
        }
    }
}

static void lu_solve(const LuFactors *f, f64 *b)
{
    const u64 n = f->n;
    const f64 *lu = f->lu.data();
    for (u64 k = 0; k < n; ++k)
    {
        if (f->pivot[k] != k)
            swap(&b[k], &b[f->pivot[k]]);
    }
    for (u64 i = 1; i < n; ++i)
    {
        for (u64 j = 0; j < i; ++j)
            b[i] -= lu[i * n + j] * b[j];
    }
    for (u64 i = n; i-- > 0;)
    {
        for (u64 j = i + 1; j < n; ++j)
            b[i] -= lu[i * n + j] * b[j];
        b[i] /= lu[i * n + i];
    }
}

#endif
