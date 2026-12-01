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

#include <array>
#include <cmath>
#include <span>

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
   }
   return 0;
}

double kernel(Log_kernel k, double x) noexcept
{
   const int p = power(k);
   if (x == 0. && p > 0) {
      return 0.;
   }
   return std::pow(x, p) * std::log(x);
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
   }
   return 0.;
}

/**
 * Nodes within a relative spread of 1e-2 are expanded in a Taylor series
 * around their centre c (the divided difference of (x - c)^n is the
 * complete homogeneous symmetric polynomial h_{n-r} of the x_i - c),
 * otherwise the recursion f[x_0..x_n] = (f[x_1..x_n] - f[x_0..x_{n-1}])/
 * (x_n - x_0) is used, which divides by the largest difference of the
 * sorted nodes.
 */
double divided_difference_sorted(Log_kernel k,
                                 std::span<const double> x) noexcept
{
   const double lo = x.front();
   const double hi = x.back();

   if (x.size() == 1) {
      return kernel(k, lo);
   }

   const double spread = hi - lo;

   if (lo > 0. && spread <= 1e-2 * lo) {
      constexpr int n_terms = 16;
      const int order = static_cast<int>(x.size()) - 1;
      const double c = 0.5 * (lo + hi);
      const double log_c = std::log(c);
      // complete homogeneous symmetric polynomials h_0..h_{n_terms-1}
      // of the scaled nodes u_i = (x_i - c)/c, |u_i| <= 0.005
      std::array<double, n_terms> h{};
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

   return (divided_difference_sorted(k, x.subspan(1)) -
           divided_difference_sorted(k, x.first(x.size() - 1))) /
          spread;
}

} // anonymous namespace

double divided_difference(Log_kernel k, std::span<const double> x) noexcept
{
   if (x.empty()) {
      return 0.;
   }
   return divided_difference_sorted(k, x);
}

} // namespace flexiblesusy
