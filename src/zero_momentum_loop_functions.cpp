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

#include "zero_momentum_loop_functions.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

namespace flexiblesusy {
namespace zero_momentum_loop_functions {

namespace {

/// squared masses below this fraction of q2 are treated as zero
constexpr double zero_threshold = 1e-15;

/// relative distance |y - x|/|x| below which series expansions are used
constexpr double series_threshold = 0.2;

/// number of terms of the series expansions (|u| <= 0.2)
constexpr int series_terms = 30;

bool is_zero(double x, double q2) noexcept
{
   return std::abs(x) < zero_threshold * q2;
}

/// real part of log(x/q2) for x != 0
double logabs(double x, double q2) noexcept
{
   return std::log(std::abs(x) / q2);
}

/// true if y is close to x (relative to |x|), which implies sign(x) == sign(y)
bool is_close(double x, double y) noexcept
{
   return std::abs(y - x) <= series_threshold * std::abs(x);
}

} // anonymous namespace

double A0(double x, double q2) noexcept
{
   if (is_zero(x, q2)) {
      return 0.;
   }
   return x * (1. - logabs(x, q2));
}

/**
 * B0(0, x, y) = (A0(x) - A0(y))/(x - y)
 *
 * For y = x (1 + u) with small u the divided difference is expanded:
 * B0 = -log(|x|/q2) + sum_{n>=1} (-1)^n u^n / (n (n+1)).
 */
double B0(double x, double y, double q2) noexcept
{
   const bool zx = is_zero(x, q2);
   const bool zy = is_zero(y, q2);

   if (zx && zy) {
      return 0.; // IR divergent, set to zero as in SARAH (BB with NewGBC)
   }
   if (zx) {
      return 1. - logabs(y, q2);
   }
   if (zy) {
      return 1. - logabs(x, q2);
   }
   if (is_close(x, y)) {
      const double u = (y - x) / x;
      double sum = 0., un = 1.;
      for (int n = 1; n <= series_terms; n++) {
         un *= -u;
         sum += un / (n * (n + 1.));
      }
      return -logabs(x, q2) + sum;
   }

   return (A0(x, q2) - A0(y, q2)) / (x - y);
}

/**
 * dB0(p^2, x, y)/dp^2 at p^2 = 0,
 * = int_0^1 dt t (1 - t) / (x (1 - t) + y t)
 * = [x^2 - y^2 - 2 x y log(x/y)] / [2 (x - y)^3]
 *
 * For y = x (1 + u) with small u:
 * (1/x) sum_{n>=0} (-u)^n / ((n+2) (n+3)).
 */
double DB0(double x, double y) noexcept
{
   // use the larger argument as reference for "zero"
   const double ref = std::max(std::abs(x), std::abs(y));

   if (ref == 0.) {
      return 0.; // IR divergent
   }

   const bool zx = std::abs(x) < zero_threshold * ref;
   const bool zy = std::abs(y) < zero_threshold * ref;

   if (zx) {
      return 1. / (2. * y);
   }
   if (zy) {
      return 1. / (2. * x);
   }
   if (is_close(x, y)) {
      const double u = (y - x) / x;
      double sum = 0., un = 1.;
      for (int n = 0; n <= series_terms; n++) {
         sum += un / ((n + 2.) * (n + 3.));
         un *= -u;
      }
      return sum / x;
   }

   const double d = x - y;

   return (x*x - y*y - 2.*x*y*std::log(std::abs(x/y))) / (2.*d*d*d);
}

/**
 * B1(0, x, y) = -1/2 [B0(0, x, y) + (x - y) dB0(0, x, y)/dp^2]
 * (LoopTools convention, x = m0^2, y = m1^2)
 */
double B1(double x, double y, double q2) noexcept
{
   return -0.5 * (B0(x, y, q2) + (x - y) * DB0(x, y));
}

/**
 * B00(0, x, y) = 1/6 [A0(y) + 2 x B0(0, x, y) + (x - y) B1(0, x, y) + x + y]
 * (LoopTools convention)
 */
double B00(double x, double y, double q2) noexcept
{
   return (A0(y, q2) + 2.*x*B0(x, y, q2) + (x - y)*B1(x, y, q2) + x + y) / 6.;
}

double B22(double x, double y, double q2) noexcept
{
   return B00(x, y, q2) - 0.25*A0(x, q2) - 0.25*A0(y, q2);
}

double F0(double x, double y, double q2) noexcept
{
   return A0(x, q2) - 2.*A0(y, q2) - (2.*x - y)*B0(x, y, q2);
}

double G0(double x, double y, double q2) noexcept
{
   return -(x + y)*B0(x, y, q2) - A0(x, q2) - A0(y, q2);
}

double H0(double x, double y, double q2) noexcept
{
   return 4.*B00(x, y, q2) + G0(x, y, q2);
}

/**
 * C0(0,0,0; x, y, z) = A0[x, y, z], the second divided difference of
 * A0, i.e. the divided difference of B0(0, ., z) in its first
 * argument,
 *
 *    C0 = (B0(0, x, y) - B0(0, y, z))/(x - z)
 *       = -sum_i x_i log|x_i| / prod_{j != i} (x_i - x_j) .
 *
 * Unless two arguments vanish, it is independent of q2, which then only
 * enters the test for vanishing arguments.  If all arguments are close
 * to each other, the Hermite-Genocchi representation
 * C0 = -int_simplex 1/(t.x) is expanded around x_ref = min(x, y, z):
 *
 *    C0 = -(1/x_ref) sum_{n>=0} (-1)^n h_n(u, v) / ((n+1) (n+2)),
 *
 * with u, v the relative distances of the other two arguments to
 * x_ref and h_n(u, v) = sum_{j+k=n} u^j v^k.
 *
 * If two arguments vanish, C0 is IR divergent.  It is defined as the
 * divided difference with the convention B0(0, 0, 0) = 0 of B0():
 *
 *    C0(0, w, 0) = (B0(0, 0, 0) - B0(0, w, 0))/(0 - w) = B0(0, w, 0)/w .
 *
 * This is the derivative of a loop with two massless (frozen) Goldstone
 * bosons along a mass insertion which mixes one of them with a massive
 * state: the Goldstone masses stay zero, the mixing changes.  An
 * insertion between the two massless states is IR divergent too; it
 * only occurs with a vanishing (frozen) shift and gets the same value.
 * If all arguments vanish, C0 = 0.
 */
double C0(double x, double y, double z, double q2) noexcept
{
   double a = x, b = y, c = z;

   // sort, a <= b <= c
   if (a > b) { std::swap(a, b); }
   if (b > c) { std::swap(b, c); }
   if (a > b) { std::swap(a, b); }

   const int n_zero = is_zero(a, q2) + is_zero(b, q2) + is_zero(c, q2);

   if (n_zero == 3) {
      return 0.; // IR divergent
   }
   if (n_zero == 2) {
      // IR divergent, divided difference with B0(0, 0, 0) = 0; the
      // non-vanishing argument is the smallest (negative) or the largest
      const double w = is_zero(a, q2) ? c : a;
      return B0(0., w, q2) / w;
   }

   if (n_zero == 0 && is_close(a, c)) {
      const double u = (b - a) / a;
      const double v = (c - a) / a;
      double sum = 0., h = 1., vn = 1., sign = 1.;
      for (int n = 0; n <= series_terms; n++) {
         if (n > 0) {
            vn *= v;
            h = u * h + vn;
         }
         sum += sign * h / ((n + 1.) * (n + 2.));
         sign = -sign;
      }
      return -sum / a;
   }

   // the largest difference is c - a, so the denominator does not
   // cancel; the near-degenerate pairs are treated by B0
   return (B0(a, b, q2) - B0(b, c, q2)) / (a - c);
}

} // namespace zero_momentum_loop_functions
} // namespace flexiblesusy
