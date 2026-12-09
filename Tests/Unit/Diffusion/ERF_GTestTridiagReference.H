#ifndef ERF_GTEST_TRIDIAG_REFERENCE_H
#define ERF_GTEST_TRIDIAG_REFERENCE_H

#include <vector>

namespace erf_gtest_diffusion {

// Solve A x = r for a tridiagonal matrix A (a: subdiagonal, b: diagonal, c: superdiagonal) in double.
inline std::vector<double>
thomas (std::vector<double> a, std::vector<double> b, std::vector<double> c, std::vector<double> r)
{
  const int n = static_cast<int>(b.size());
  for (int k = 1; k < n; ++k) {
    const double m = a[k] / b[k-1];
    b[k] -= m * c[k-1];
    r[k] -= m * r[k-1];
  }
  std::vector<double> x(n);
  x[n-1] = r[n-1] / b[n-1];
  for (int k = n-2; k >= 0; --k) { x[k] = (r[k] - c[k] * x[k+1]) / b[k]; }
  return x;
}

} // namespace erf_gtest_diffusion

#endif
