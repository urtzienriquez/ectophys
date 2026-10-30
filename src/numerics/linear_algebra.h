// Small dense linear systems, A x = b, for the implicit stages of the Rosenbrock integrator
// (ode_solver.cpp): A is at most a few rows (the temperatures and the body mass).

#ifndef ECTOPHYS_NUMERICS_LINEAR_ALGEBRA_H
#define ECTOPHYS_NUMERICS_LINEAR_ALGEBRA_H

#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

namespace ectophys
{

// LU decomposition with partial pivoting, P A = L U (Golub and Van Loan 2013, Algorithm
// 3.4.1; as ludcmp and lubksb in Press et al. 1992). lu_factorise() stores L (below the
// diagonal, unit diagonal) and U (on and above it) in place of A; lu_solve() then gives x
// for any b by forward and back substitution, so one factorisation serves every stage.
// The buffers are kept and reused from one factorisation to the next.
struct LuFactors
{
    std::vector<double> lu;    // L and U, n x n by rows
    std::vector<size_t> pivot; // the row swapped with row k at step k
    size_t n = 0;
};

inline void lu_factorise(LuFactors *f, const std::vector<double> *a, size_t n)
{
    f->lu = *a;
    f->n = n;
    f->pivot.resize(n);
    auto at = [&](size_t i, size_t j) -> double & { return f->lu[i * n + j]; };
    for (size_t k = 0; k < n; ++k)
    {
        size_t largest = k;
        for (size_t i = k + 1; i < n; ++i)
        {
            if (std::fabs(at(i, k)) > std::fabs(at(largest, k)))
                largest = i;
        }
        if (!(at(largest, k) != 0.0))
            throw std::runtime_error("singular matrix in the implicit stages");
        f->pivot[k] = largest;
        if (largest != k)
        {
            for (size_t j = 0; j < n; ++j)
                std::swap(at(k, j), at(largest, j));
        }
        for (size_t i = k + 1; i < n; ++i)
        {
            const double l = at(i, k) /= at(k, k);
            for (size_t j = k + 1; j < n; ++j)
                at(i, j) -= l * at(k, j);
        }
    }
}

inline void lu_solve(const LuFactors *f, std::vector<double> *b)
{
    const size_t n = f->n;
    auto at = [&](size_t i, size_t j) { return f->lu[i * n + j]; };
    for (size_t k = 0; k < n; ++k)
    {
        if (f->pivot[k] != k)
            std::swap((*b)[k], (*b)[f->pivot[k]]);
    }
    for (size_t i = 1; i < n; ++i)
    {
        for (size_t j = 0; j < i; ++j)
            (*b)[i] -= at(i, j) * (*b)[j];
    }
    for (size_t i = n; i-- > 0;)
    {
        for (size_t j = i + 1; j < n; ++j)
            (*b)[i] -= at(i, j) * (*b)[j];
        (*b)[i] /= at(i, i);
    }
}

} // namespace ectophys

#endif
