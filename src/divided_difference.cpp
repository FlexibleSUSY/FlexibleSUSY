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

#include "divided_difference.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <span>
#include <vector>

namespace flexiblesusy
{

namespace
{

int power(Log_kernel k) noexcept
{
   switch (k) {
   case Log_kernel::log_x:
      return 0;
   case Log_kernel::x_log_x:
      return 1;
   case Log_kernel::x2_log_x:
      return 2;
   case Log_kernel::x3_log_x:
      return 3;
   }
   return 0;
}

double kernel(Log_kernel k, double x) noexcept
{
   switch (k) {
   case Log_kernel::log_x:
      return std::log(x);
   case Log_kernel::x_log_x:
      return x == 0. ? 0. : x * std::log(x);
   case Log_kernel::x2_log_x:
      return x == 0. ? 0. : x * x * std::log(x);
   case Log_kernel::x3_log_x:
      return x == 0. ? 0. : x * x * x * std::log(x);
   }
   return 0.;
}

/**
 * Scaled Taylor coefficient b_n of x^p log(x) at c > 0: the coefficient of
 * (x - c)^n is b_n c^(p-n) (the powers of c are applied by the caller, so
 * that none of them under- or overflows).
 */
double taylor_coefficient(Log_kernel k, int n, double log_c) noexcept
{
   const double sgn = (n % 2 == 0) ? 1. : -1.;
   switch (k) {
   case Log_kernel::log_x:
      return n == 0 ? log_c : -sgn / n;
   case Log_kernel::x_log_x:
      switch (n) {
      case 0:
         return log_c;
      case 1:
         return log_c + 1.;
      default:
         return sgn / (n * (n - 1.));
      }
   case Log_kernel::x2_log_x:
      switch (n) {
      case 0:
         return log_c;
      case 1:
         return 2. * log_c + 1.;
      case 2:
         return log_c + 1.5;
      default:
         return -2. * sgn / (n * (n - 1.) * (n - 2.));
      }
   case Log_kernel::x3_log_x:
      switch (n) {
      case 0:
         return log_c;
      case 1:
         return 3. * log_c + 1.;
      case 2:
         return 3. * log_c + 2.5;
      case 3:
         return log_c + 11. / 6.;
      default:
         return 6. * sgn / (n * (n - 1.) * (n - 2.) * (n - 3.));
      }
   }
   return 0.;
}

/**
 * Divided difference of the nodes x (at least 2, sorted) from the Taylor
 * series around their centre c: the divided difference of (x - c)^n is
 * the complete homogeneous symmetric polynomial h_{n-r} of the x_i - c.
 * Used for nodes within a relative spread of 1e-2.
 *
 * The series is truncated where the bound C(order + m, m) u_max^m on the
 * h_m falls below 1e-18 (the coefficients b_n with n > p are at most 1 in
 * magnitude, and those with n <= p, which contain log(c), are always
 * kept).  For coincident nodes (u_max = 0) all higher terms vanish.
 */
double divided_difference_taylor(Log_kernel k,
                                 std::span<const double> x) noexcept
{
   constexpr int max_terms = 16;
   const double lo = x.front();
   const double hi = x.back();
   const int order = static_cast<int>(x.size()) - 1;
   const double c = 0.5 * (lo + hi);
   const double log_c = std::log(c);
   const double u_max = 0.5 * (hi - lo) / c;

   int n_terms = 0;
   double bound = 1.;
   for (n_terms = std::max(1, power(k) + 1 - order); n_terms < max_terms;
        n_terms++) {
      bound *= u_max * (order + n_terms) / n_terms;
      if (bound <= 1e-18) {
         break;
      }
   }

   // complete homogeneous symmetric polynomials h_0..h_{n_terms-1}
   // of the scaled nodes u_i = (x_i - c)/c, |u_i| <= 0.005
   std::array<double, max_terms> h{};
   h[0] = 1.;
   for (const double xi : x) {
      const double u = (xi - c) / c;
      for (int m = 1; m < n_terms; m++) {
         h[m] += u * h[m - 1];
      }
   }
   double sum = 0.;
   for (int m = 0; m < n_terms; m++) {
      sum += taylor_coefficient(k, order + m, log_c) * h[m];
   }
   // the coefficient of (x - c)^n is b_n c^(p-n), and h_m of the x_i - c
   // is c^m h_m of the u_i: together c^(p - order)
   return sum * std::pow(c, power(k) - order);
}

/// whether f[x_i..x_j] (i < j) is calculated from its Taylor series
bool is_clustered(std::span<const double> x, std::size_t i,
                  std::size_t j) noexcept
{
   const double lo = x[i];
   return lo > 0. && x[j] - lo <= 1e-2 * lo;
}

/**
 * Whether f[x_i..x_j] enters the divided difference of all nodes: either
 * it is f[x_0..x_{n-1}] itself, or one of the two divided differences with
 * one more node is calculated from the recursion (not from its Taylor
 * series).
 */
bool is_needed(std::span<const double> x, std::size_t i, std::size_t j) noexcept
{
   const std::size_t n = x.size();
   return (i == 0 && j == n - 1) || (i > 0 && !is_clustered(x, i - 1, j)) ||
          (j + 1 < n && !is_clustered(x, i, j + 1));
}

/**
 * Divided difference f[x_0..x_{n-1}] of the sorted nodes x.  Nodes within
 * a relative spread of 1e-2 are expanded in a Taylor series, otherwise the
 * recursion f[x_i..x_j] = (f[x_{i+1}..x_j] - f[x_i..x_{j-1}])/(x_j - x_i)
 * is used, which divides by the largest difference of the sorted nodes.
 *
 * The divided differences of the sub-ranges are built up level by level
 * in d (n entries), so that each is calculated once (a recursion from the
 * top would reach the same sub-ranges along several paths, with 2^(n-1)
 * kernel evaluations).  As every sub-range of a clustered range is
 * clustered too, a sub-range is needed only if a range with one more node
 * isn't clustered (see is_needed()), and the others are skipped.
 */
double divided_difference_table(Log_kernel k, std::span<const double> x,
                                std::span<double> d) noexcept
{
   const std::size_t n = x.size();

   for (std::size_t i = 0; i < n; i++) {
      if (is_needed(x, i, i)) {
         d[i] = kernel(k, x[i]);
      }
   }

   // level l: d[i] = f[x_i..x_{i+l}]
   for (std::size_t l = 1; l < n; l++) {
      for (std::size_t i = 0; i + l < n; i++) {
         const std::size_t j = i + l;
         if (!is_clustered(x, i, j)) {
            d[i] = (d[i + 1] - d[i]) / (x[j] - x[i]);
         } else if (is_needed(x, i, j)) {
            d[i] = divided_difference_taylor(k, x.subspan(i, l + 1));
         }
      }
   }

   return d[0];
}

} // anonymous namespace

/**
 * For divided differences of order > p the nodes are scaled by the largest
 * one, c, before the divided difference is calculated: x^p log(x) =
 * c^p (u^p log(u) + log(c) u^p) with u = x/c, and the divided difference
 * of the polynomial u^p vanishes.  Unscaled, the polynomial part
 * x^p log(c) is still there in each kernel value, and its rounding errors
 * are amplified by the recursion (for squared masses of 1 TeV^2 and a
 * relative spread of 4%, a relative error of 2.5e-9 in D0).
 */
double divided_difference(Log_kernel k, std::span<const double> x) noexcept
{
   const std::size_t n = x.size();

   if (n == 0) {
      return 0.;
   }

   // the loop functions need up to 6 nodes
   constexpr std::size_t max_stack_nodes = 8;

   const int order = static_cast<int>(n) - 1;
   const double c = x[n - 1];

   if (order <= power(k) || !(c > 0.)) {
      if (n <= max_stack_nodes) {
         std::array<double, max_stack_nodes> d{};
         return divided_difference_table(k, x, d);
      }
      std::vector<double> d(n);
      return divided_difference_table(k, x, d);
   }

   const auto scaled = [k, c, x, order](std::span<double> u,
                                        std::span<double> d) {
      for (std::size_t i = 0; i < x.size(); i++) {
         u[i] = x[i] / c;
      }
      // times c^(p - order), the exponent is small and negative
      double scale = 1.;
      for (int e = power(k); e < order; e++) {
         scale *= c;
      }
      return divided_difference_table(k, u, d) / scale;
   };

   if (n <= max_stack_nodes) {
      std::array<double, max_stack_nodes> u{};
      std::array<double, max_stack_nodes> d{};
      return scaled(std::span<double>(u).first(n), d);
   }

   std::vector<double> u(n);
   std::vector<double> d(n);
   return scaled(u, d);
}

/**
 * The r zero nodes come first.  With y_1..y_m the non-zero nodes,
 * F(r, m) = f[0 (r times), y_1, ..., y_m] follows from the recursion
 * F(r, m) = (F(r - 1, m) - F(r, m - 1))/y_m, starting from
 * F(0, m) = f[y_1, ..., y_m] and F(r, 0) = f^(r-1)(0)/(r-1)!.
 */
double divided_difference_dimreg(Log_kernel k, std::span<const double> x,
                                 double log_q2) noexcept
{
   const std::size_t n = x.size();
   std::size_t r = 0;
   while (r < n && x[r] == 0.) {
      r++;
   }

   if (r == 0) {
      return divided_difference(k, x);
   }

   const auto y = x.subspan(r);
   const std::size_t m = y.size();
   const int p = power(k);

   // Taylor coefficient f^(j)(0)/j!
   const auto taylor_at_zero = [p, log_q2](std::size_t j) {
      constexpr std::array<double, 4> harmonic{0., 1., 1.5, 11. / 6.};
      return j == static_cast<std::size_t>(p) ? harmonic.at(p) + log_q2 : 0.;
   };

   // F(i, l) for i = 0..r, l = 0..m, stored row by row in f (on the stack
   // for up to 8 nodes, as the loop functions need)
   constexpr std::size_t max_stack_entries = 25;
   const std::size_t entries = (r + 1) * (m + 1);
   std::array<double, max_stack_entries> stack{};
   std::vector<double> heap;
   std::span<double> f(stack);
   if (entries > max_stack_entries) {
      heap.resize(entries);
      f = heap;
   }
   const auto at = [m](std::size_t i, std::size_t l) {
      return i * (m + 1) + l;
   };

   for (std::size_t l = 1; l <= m; l++) {
      f[at(0, l)] = divided_difference(k, y.first(l));
   }
   for (std::size_t i = 1; i <= r; i++) {
      f[at(i, 0)] = taylor_at_zero(i - 1);
      for (std::size_t l = 1; l <= m; l++) {
         f[at(i, l)] = (f[at(i - 1, l)] - f[at(i, l - 1)]) / y[l - 1];
      }
   }

   return f[at(r, m)];
}

} // namespace flexiblesusy
