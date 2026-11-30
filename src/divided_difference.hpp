// ====================================================================
// This file is part of FlexibleSUSY.
//
// FlexibleSUSY is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published
// by the Free Software Foundation, either version 3 of the License,
// or (at your option) any later version.
//
// FlexibleSUSY is distributed in the hope that it will be useful, but
// WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
// General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with FlexibleSUSY.  If not, see
// <http://www.gnu.org/licenses/>.
// ====================================================================

#ifndef DIVIDED_DIFFERENCE_H
#define DIVIDED_DIFFERENCE_H

#include <algorithm>
#include <array>
#include <cstddef>

namespace flexiblesusy
{

/// kernels x^p log(x) (p = 0, 1, 2) of divided differences
enum class Log_kernel { log_x, x_log_x, x2_log_x };

/**
 * Divided difference f[x_0, ..., x_n] of f(x) = x^p log(x) over the
 * sorted nodes x[0..n-1] (n >= 1; nodes may coincide), numerically stable
 * for (nearly) coincident nodes.  Many zero-momentum loop functions are
 * such divided differences of the squared masses, e.g. C0(0; x1, x2, x3) =
 * -[x log x](x1, x2, x3).
 *
 * @param k kernel
 * @param x sorted nodes, x[0] <= ... <= x[n-1], all >= 0 (> 0 for log x)
 * @param n number of nodes
 *
 * @return divided difference of order n - 1
 */
double divided_difference(Log_kernel k, const double* x, int n) noexcept;

/// divided difference of x^p log(x) over the (unsorted) nodes x
template <std::size_t N>
double divided_difference(Log_kernel k, std::array<double, N> x) noexcept
{
   std::sort(x.begin(), x.end());
   return divided_difference(k, x.data(), static_cast<int>(N));
}

} // namespace flexiblesusy

#endif
