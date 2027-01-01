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
#include <span>

namespace flexiblesusy
{

/// kernels x^p log(x) (p = 0, 1, 2, 3) of divided differences
enum class Log_kernel { log_x, x_log_x, x2_log_x, x3_log_x };

/**
 * Divided difference f[x_0, ..., x_{n-1}] of f(x) = x^p log(x) over the
 * n sorted nodes x (n >= 1; nodes may coincide), numerically stable
 * for (nearly) coincident nodes.  Many zero-momentum loop functions are
 * such divided differences of the squared masses, e.g. C0(0; x1, x2, x3) =
 * -[x log x](x1, x2, x3).
 *
 * @param k kernel
 * @param x sorted nodes, x[0] <= ... <= x[n-1], all >= 0 (> 0 for log x)
 *
 * @return divided difference of order n - 1
 */
double divided_difference(Log_kernel k, std::span<const double> x) noexcept;

/// divided difference of x^p log(x) over the (unsorted) nodes x
template <std::size_t N>
double divided_difference(Log_kernel k, std::array<double, N> x) noexcept
{
   std::sort(x.begin(), x.end());
   return divided_difference(k, std::span<const double>(x));
}

/**
 * Divided difference f[x_0, ..., x_{n-1}] of f(x) = x^p log(x) over the n
 * sorted nodes x, where nodes x_i = 0 (massless propagators) may occur
 * several times.  f is not differentiable at 0, so these nodes are
 * defined as in dimensional regularization of the zero-momentum loop
 * functions, with the IR and UV scales equal to Q: scaleless terms
 * vanish, i.e. the Taylor coefficients of f at 0 are those of
 * x^p log(x/Q^2) without the logarithm, plus the polynomial x^p log(Q^2):
 * f^(k)(0)/k! = 0 for k != p and H_p + log(Q^2) for k = p, with the
 * harmonic number H_p.  E.g. C0(0; 0, 0, M^2) = -[x log x](0, 0, M^2)
 * = (1 - log(M^2/Q^2))/M^2.
 *
 * @param k kernel
 * @param x sorted nodes, x[0] <= ... <= x[n-1], all >= 0
 * @param log_q2 log(Q^2)
 *
 * @return divided difference of order n - 1
 */
double divided_difference_dimreg(Log_kernel k, std::span<const double> x,
                                 double log_q2) noexcept;

/// dimensionally regularized divided difference over the (unsorted) nodes x
template <std::size_t N>
double divided_difference_dimreg(Log_kernel k, std::array<double, N> x,
                                 double log_q2) noexcept
{
   std::sort(x.begin(), x.end());
   return divided_difference_dimreg(k, std::span<const double>(x), log_q2);
}

} // namespace flexiblesusy

#endif
