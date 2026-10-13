// Small dense linear systems, A x = b, for the implicit stages of the Rosenbrock integrator
// (ode_solver.cpp): A is at most a few rows (the temperatures and the body mass).

#ifndef ECTOPHYS_NUMERICS_LINEAR_ALGEBRA_H
#define ECTOPHYS_NUMERICS_LINEAR_ALGEBRA_H

#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

namespace ectophys {

// LU decomposition with partial pivoting, P A = L U (Golub and Van Loan 2013, Algorithm
// 3.4.1; as ludcmp and lubksb in Press et al. 1992). factorise() stores L (below the
// diagonal, unit diagonal) and U (on and above it) in place of A; solve() then gives x for
// any b by forward and back substitution, so one factorisation serves every stage.
class LuDecomposition {
 public:
  // a: the n x n matrix, row by row (a[i * n + j] is row i, column j)
  void factorise(const std::vector<double>& a, size_t n) {
    lu_ = a;
    n_ = n;
    pivot_.resize(n);
    for (size_t k = 0; k < n; ++k) {
      // the row with the largest |a_ik| at or below the diagonal becomes row k
      size_t largest = k;
      for (size_t i = k + 1; i < n; ++i) {
        if (std::fabs(at(i, k)) > std::fabs(at(largest, k))) largest = i;
      }
      if (!(at(largest, k) != 0.0)) throw std::runtime_error("singular matrix in the implicit stages");
      pivot_[k] = largest;
      if (largest != k) {
        for (size_t j = 0; j < n; ++j) std::swap(at(k, j), at(largest, j));
      }
      // eliminate below the diagonal: l_ik = a_ik / a_kk, a_ij -= l_ik a_kj
      for (size_t i = k + 1; i < n; ++i) {
        const double l = at(i, k) /= at(k, k);
        for (size_t j = k + 1; j < n; ++j) at(i, j) -= l * at(k, j);
      }
    }
  }
  // b on entry; x on return
  void solve(std::vector<double>& b) const {
    const size_t n = n_;
    // P b, then L y = P b (forward), then U x = y (back)
    for (size_t k = 0; k < n; ++k) {
      if (pivot_[k] != k) std::swap(b[k], b[pivot_[k]]);
    }
    for (size_t i = 1; i < n; ++i) {
      for (size_t j = 0; j < i; ++j) b[i] -= at(i, j) * b[j];
    }
    for (size_t i = n; i-- > 0;) {
      for (size_t j = i + 1; j < n; ++j) b[i] -= at(i, j) * b[j];
      b[i] /= at(i, i);
    }
  }

 private:
  double& at(size_t i, size_t j) { return lu_[i * n_ + j]; }
  double at(size_t i, size_t j) const { return lu_[i * n_ + j]; }
  std::vector<double> lu_;
  std::vector<size_t> pivot_;
  size_t n_ = 0;
};

}  // namespace ectophys

#endif
