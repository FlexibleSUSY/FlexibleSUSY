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

#include "threshold_loop_functions.hpp"
#include "Cl2.hpp"
#include "Li2.hpp"
#include "divided_difference.hpp"
#include "logger.hpp"
#include "loop_libraries/loop_library.hpp"
#include "numerics.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace flexiblesusy {
namespace threshold_loop_functions {

namespace {
   template <typename T> constexpr T sqr(T x) noexcept { return x*x; }
   template <typename T> constexpr T cube(T x) noexcept { return x*x*x; }
   template <typename T> constexpr T quad(T x) noexcept { return sqr(sqr(x)); }
   template <typename T> constexpr T pow5(T x) noexcept { return x*quad(x); }
   template <typename T> constexpr T pow6(T x) noexcept { return sqr(cube(x)); }
   template <typename T> constexpr T pow7(T x) noexcept { return x*pow6(x); }
   template <typename T> constexpr T pow8(T x) noexcept { return sqr(quad(x)); }
   template <typename T> constexpr T pow9(T x) noexcept { return x*pow8(x); }


   template <typename T>
   bool is_zero(T a, T prec) noexcept
   {
      return std::fabs(a) < prec;
   }

   template <typename T>
   bool is_equal(T a, T b, T prec) noexcept
   {
      return is_zero(a - b, prec);
   }

   template <typename T>
   bool is_equal_rel(T a, T b, T prec) noexcept
   {
      if (is_equal(a, b, std::numeric_limits<T>::epsilon())) {
         return true;
      }

      const T min = std::min(std::abs(a), std::abs(b));

      if (min < std::numeric_limits<T>::epsilon()) {
         return is_equal(a, b, prec);
      }

      const double max = std::max(std::fabs(a), std::fabs(b));

      return is_equal(a, b, prec*max);
   }

   bool is_close(double a, double b, double prec) noexcept
   {
      const double max = std::max(std::abs(a), std::abs(b));
      return is_zero(a - b, prec*(1.0 + max));
   }

   void sort(double& x, double& y, double& z) noexcept
   {
      if (x > y) { std::swap(x, y); }
      if (y > z) { std::swap(y, z); }
      if (x > y) { std::swap(x, y); }
   }

   /// value and derivatives w.r.t. u = x^2 of a function
   struct Value_and_derivatives {
      double f{0.};  ///< value
      double d1{0.}; ///< first derivative
      double d2{0.}; ///< second derivative
   };

   /**
    * Whether x^2 is so close to 1 that the closed forms of the loop
    * functions, which contain powers of 1/(x^2 - 1), lose digits.
    */
   bool is_near_one(double x) noexcept { return std::abs(x * x - 1.) < 0.3; }

   /**
    * Power series sum_{m >= 0} c(m) d^m with d = x^2 - 1 and its
    * derivatives, for is_near_one(x).  The c(m) are combinations of
    * log_coeff() and xlog_coeff() and don't grow with m, so the terms
    * left out are below 0.3^38 ~ 1e-20 (times m^2 in the second derivative).
    */
   template <typename Coefficient>
   Value_and_derivatives series_near_one(double x, Coefficient c) noexcept
   {
      constexpr int max_order = 40;
      const double d = (x - 1.) * (x + 1.);
      Value_and_derivatives s;
      for (int m = max_order; m >= 0; m--) {
         const double cm = c(m);
         s.f = s.f * d + cm;
         if (m >= 1) {
            s.d1 = s.d1 * d + m * cm;
         }
         if (m >= 2) {
            s.d2 = s.d2 * d + m * (m - 1.) * cm;
         }
      }
      return s;
   }

   /// coefficient of (u - 1)^n in log(u)
   double log_coeff(int n) noexcept
   {
      if (n == 0) {
         return 0.;
      }
      return (n % 2 == 0 ? -1. : 1.) / n;
   }

   /// coefficient of (u - 1)^n in u log(u)
   double xlog_coeff(int n) noexcept
   {
      if (n <= 1) {
         return n;
      }
      return (n % 2 == 0 ? 1. : -1.) / (n * (n - 1.));
   }

   // The functions F1-F5, F7 and f1-f4 are, with u = x^2 and
   // L_n(u) = [log(u)](u, 1, ..., 1), X_n(u) = [u log(u)](u, 1, ..., 1)
   // (divided differences with n nodes 1), linear combinations of log(u),
   // L_n and X_n, up to a factor x or x^2.  The coefficient of (u - 1)^m in
   // L_n and X_n is log_coeff(m + n) and xlog_coeff(m + n), respectively.

   /// F1(x)/x = L_1
   Value_and_derivatives F1_series(double x) noexcept
   {
      return series_near_one(x, [](int m) { return log_coeff(m + 1); });
   }

   /// F2(x)/x^2 = 6 (L_3 + X_3)
   Value_and_derivatives F2_series(double x) noexcept
   {
      return series_near_one(
         x, [](int m) { return 6. * (log_coeff(m + 3) + xlog_coeff(m + 3)); });
   }

   /// F3(x)/x = 2/3 (L_2 + 4 X_2)
   Value_and_derivatives F3_series(double x) noexcept
   {
      return series_near_one(x, [](int m) {
         return 2. / 3. * (log_coeff(m + 2) + 4. * xlog_coeff(m + 2));
      });
   }

   /// F4(x)/x = -2 L_2
   Value_and_derivatives F4_series(double x) noexcept
   {
      return series_near_one(x, [](int m) { return -2. * log_coeff(m + 2); });
   }

   /// F5(x)/x = -6 X_3
   Value_and_derivatives F5_series(double x) noexcept
   {
      return series_near_one(x, [](int m) { return -6. * xlog_coeff(m + 3); });
   }

   /**
    * Derivative w.r.t. x of a log(u) + b L_1 + c X_3 + d L_3.  F7 and f1-f4
    * have this form (up to a constant and the normalization).
    */
   double derivative_near_one(double x, double a, double b, double c,
                              double d) noexcept
   {
      return 2. * x * series_near_one(x, [=](int m) {
                         return a * log_coeff(m) + b * log_coeff(m + 1) +
                                c * xlog_coeff(m + 3) + d * log_coeff(m + 3);
                      }).d1;
   }

   /// first derivative of x s(x^2)
   double derivative_x(double x, const Value_and_derivatives& s) noexcept
   {
      return s.f + 2. * sqr(x) * s.d1;
   }

} // anonymous namespace

double F1(double x) noexcept
{
   const double eps = std::numeric_limits<double>::epsilon();

   if (is_zero(x, eps)) {
      return 0.;
   }

   if (is_near_one(x)) {
      return x * F1_series(x).f;
   }

   const double x2 = sqr(x);

   return x*std::log(x2)/(x2 - 1);
}

double F2(double x) noexcept
{
   const double eps = std::numeric_limits<double>::epsilon();

   if (is_zero(x, eps)) {
      return 0.;
   }

   if (is_near_one(x)) {
      return sqr(x) * F2_series(x).f;
   }

   const double x2 = sqr(x);

   return 6*x2*(2 - 2*x2 + (1 + x2)*std::log(x2))/cube(x2 - 1);
}

double F3(double x) noexcept
{
   const double eps = std::numeric_limits<double>::epsilon();

   if (is_zero(x, eps)) {
      return 0.;
   }

   if (is_near_one(x)) {
      return x * F3_series(x).f;
   }

   const double x2 = sqr(x);

   return 2*x*(5*(1 - x2) + (1 + 4*x2)*std::log(x2))/(3*sqr(x2 - 1));
}

double F4(double x) noexcept
{
   const double eps = std::numeric_limits<double>::epsilon();

   if (is_zero(x, eps)) {
      return 0.;
   }

   if (is_near_one(x)) {
      return x * F4_series(x).f;
   }

   const double x2 = sqr(x);

   return 2*x*(x2 - 1 - std::log(x2))/sqr(x2 - 1);
}

double F5(double x) noexcept
{
   const double eps = std::numeric_limits<double>::epsilon();

   if (is_zero(x, eps)) {
      return 0.;
   }

   if (is_equal(x, 1., 0.01)) {
      const double d = x - 1;
      const double d2 = sqr(d);
      return 1 + d2*(-0.3 + d*(0.3 - 3/14.*d));
   }

   if (is_equal(x, -1., 0.01)) {
      const double d = x + 1;
      const double d2 = sqr(d);
      return -1 + d2*(0.3 + d*(0.3 + 3/14.*d));
   }

   const double x2 = sqr(x);
   const double x4 = sqr(x2);

   return 3*x*(1 - x4 + 2*x2*std::log(x2))/cube(1 - x2);
}

double F6(double x) noexcept
{
   const double eps = std::numeric_limits<double>::epsilon();

   if (is_zero(x, eps)) {
      return -0.75;
   }

   const double x2 = sqr(x);

   if (is_equal(x2, 1., 0.01)) {
      const double d = (x - 1)*(x + 1);
      return d*(1/3. + d*(-1/8. + d*(1/15. + d/24.)));
   }

   return (x2 - 3)/(4*(1 - x2)) + x2*(x2 - 2)/(2*sqr(1 - x2))*std::log(x2);
}

double F7(double x) noexcept
{
   const double eps = std::numeric_limits<double>::epsilon();

   if (is_zero(x, eps)) {
      return -1.5;
   }

   const double x2 = sqr(x);

   if (is_equal(x2, 1., 0.01)) {
      const double d = (x - 1)*(x + 1);
      return 1 + d*(3/2. + d*(-9/20. + d*(0.2 - 3/28.*d)));
   }

   const double x4 = sqr(x2);

   return -3*(x4 - 6*x2 + 1)/(2*sqr(x2 - 1))
      + 3*x4*(x2 - 3)/cube(x2 - 1)*std::log(x2);
}

/// F8(x1,x2) in the limit x1 -> 1 and x2 -> 1
static double F8_1_1(double x1, double x2) noexcept
{
   const double d1 = (x1 - 1)*(x1 + 1);
   const double d2 = (x2 - 1)*(x2 + 1);
   const double d12 = sqr(d1);
   const double d22 = sqr(d2);
   const double d13 = d1*d12;
   const double d23 = d2*d22;
   const double d14 = sqr(d12);
   const double d24 = sqr(d22);

   return 1 + 2/3.*(d1 + d2) + 1/6.*(-d12 - d1*d2 - d22)
      + (d13 + d12*d2 + d1*d22 + d23)/15.
      + (-d14 - d13*d2 - d12*d22 - d1*d23 - d24)/30.;
}

/// F8(x1,x2) in the limit x1 -> 1, x2 != 1
static double F8_1_x2(double x1, double x2) noexcept
{
   const double x22 = sqr(x2);
   const double d = (x1 - 1)*(x1 + 1);

   if (is_zero(x2, 0.01)) {
      return 2*x22 + d*(1 - x22 + d*(-1/3. + 2/3.*x22));
   }

   const double d2 = sqr(d);
   const double d3 = d*d2;
   const double d4 = sqr(d2);
   const double y = (x2 - 1)*(x2 + 1);
   const double y2 = sqr(y);
   const double y3 = y*y2;
   const double y4 = sqr(y2);
   const double y5 = y2*y3;
   const double y6 = sqr(y3);
   const double lx22 = std::log(x22);

   return
      - 2 + 2*(1 + x22*(-1 + lx22*x22))/y2
      + d*(-1 + x22*(4 + x22*(-3 + 2*lx22)))/y3
      + d2*(-1 + x22*(6 + x22*(-3 + 6*lx22 + -2*x22)))/(3*y4)
      + d3*(-1 + x22*(8 + x22*(12*lx22 + x22*(-8 + x22))))/(6*y5)
      + d4*(-3 + x22*(30 + x22*(20 + 60*lx22 + x22*(-60 + x22*(15 - 2*x22)))))/(30*y6);
}

/// F8(x1,x2) in the limit x1 -> 0, x2 != 0
static double F8_0_x2(double x1, double x2) noexcept
{
   const double x12 = sqr(x1);
   const double x22 = sqr(x2);
   const double lx22 = std::log(x22);

   return 2*(1 - x22 + (x12 + x22)*lx22)/(-1 + x22);
}

// F8(x1,x2) in the limit x1 -> x2, x2 != 1
static double F8_x1_x2(double x1, double x2) noexcept
{
   const double x22 = sqr(x2);
   const double d = (x1 - x2)*(x1 + x2);
   const double d2 = sqr(d);
   const double d3 = d*d2;
   const double y = (x2 - 1)*(x2 + 1);
   const double y2 = sqr(y);
   const double y3 = y*y2;
   const double y4 = sqr(y2);
   const double y5 = y2*y3;
   const double lx22 = std::log(x22);

   return
      + 2*((-2 + x22)*x22*lx22 + y)/y2
      + d*(3 + x22*(-4 + x22) + 2*lx22)/y3
      + d2*(-2 + x22*(-3 - 6*lx22 + x22*(6 - x22)))/(3*x22*y4)
      + d3*(-1 + x22*(8 + x22*(12*lx22 + x22*(-8 + x22))))/(6*x22*x22*y5);
}

double F8(double x1, double x2) noexcept
{
   const double eps = 10.*std::numeric_limits<double>::epsilon();

   if (is_zero(x1, eps) && is_zero(x2, eps)) {
      return -2.;
   }

   const double ax1 = std::fabs(x1);
   const double ax2 = std::fabs(x2);

   if (is_equal(ax1, 1., 0.01) && is_equal(ax2, 1., 0.01)) {
      return F8_1_1(x1, x2);
   }

   if (is_equal(ax1, 1., 0.01)) {
      return F8_1_x2(x1, x2);
   }

   if (is_equal(ax2, 1., 0.01)) {
      return F8_1_x2(x2, x1);
   }

   if (is_zero(x1, 0.00001)) {
      return F8_0_x2(x1, x2);
   }

   if (is_zero(x2, 0.00001)) {
      return F8_0_x2(x2, x1);
   }

   if (is_equal(ax1, ax2, 0.00001)) {
      return F8_x1_x2(x1, x2);
   }

   const double x12 = sqr(x1);
   const double x22 = sqr(x2);
   const double x14 = sqr(x12);
   const double x24 = sqr(x22);

   return -2. + 2./(x12 - x22)*(
      + x14/(x12 - 1)*std::log(x12)
      - x24/(x22 - 1)*std::log(x22));
}

/// F9(x1,x2) in the limit x1 -> 1 and x2 -> 1
static double F9_1_1(double x1, double x2) noexcept
{
   const double d1 = (x1 - 1)*(x1 + 1);
   const double d2 = (x2 - 1)*(x2 + 1);
   const double d12 = sqr(d1);
   const double d22 = sqr(d2);
   const double d13 = d1*d12;
   const double d23 = d2*d22;
   const double d14 = sqr(d12);
   const double d24 = sqr(d22);

   return 1
      + 1/3.*(-d2 - d1)
      + 1/6.*(d12 + d1*d2 + d22)
      + 1/10.*(-d13 - d12*d2 - d1*d22 - d23)
      + 1/15.*(d14 + d13*d2 + d12*d22 + d1*d23 + d24);
}

/// F9(x1,x2) in the limit x1 -> 1
static double F9_1_x2(double x1, double x2) noexcept
{
   const double x22 = sqr(x2);
   const double d = (x1 - 1)*(x1 + 1);
   const double d2 = sqr(d);
   const double d3 = d*d2;
   const double d4 = sqr(d2);
   const double y = (x2 - 1)*(x2 + 1);
   const double y2 = sqr(y);
   const double y3 = y*y2;
   const double y4 = sqr(y2);
   const double y5 = y2*y3;
   const double y6 = sqr(y3);
   const double lx22 = std::log(x22);

   if (is_zero(x2, 0.01)) {
      return 2 + d;
   }

   return
      + 2*(1 + x22*(-1 + lx22))/y2
      + d*(1 + x22*(2*lx22 - x22))/y3
      + d2*(2 + x22*(3 + 6*lx22 + x22*(-6 + x22)))/(3*y4)
      + d3*(3 + x22*(10 + 12*lx22 + x22*(-18 + x22*(6 - x22))))/(6*y5)
      + d4*(12 + x22*(65 + 60*lx22 + x22*(-120 + x22*(60 + x22*(-20 + 3*x22)))))/(30*y6);
}

/// F9(x1,x2) in the limit x1 -> 0, x2 != 1, x2 != 0
static double F9_0_x2(double /* x1 */, double x2) noexcept
{
   const double x22 = sqr(x2);

   return 2*std::log(x22)/(-1 + x22);
}

/// F9(x1,x2) in the limit x1 -> x2, x2 != 0
static double F9_x1_x2(double x1, double x2) noexcept
{
   const double x22 = sqr(x2);
   const double d = (x1 - x2)*(x1 + x2);
   const double d2 = sqr(d);
   const double d3 = d*d2;
   const double y = (x2 - 1)*(x2 + 1);
   const double y2 = sqr(y);
   const double y3 = y*y2;
   const double y4 = sqr(y2);
   const double y5 = y2*y3;
   const double lx22 = std::log(x22);

   return
      + 2*(y - lx22)/y2
      + d*(1 + x22*(2*lx22 - x22))/(x22*y3)
      + d2*(1 + x22*(-6 + x22*(3 - 6*lx22 + 2*x22)))/(3*x22*x22*y4)
      + d3*(1 + x22*(-6 + x22*(18 + x22*(-10 + 12*lx22 - 3*x22))))/(6*x22*x22*x22*y5);
}

double F9(double x1, double x2) noexcept
{
   const double ax1 = std::fabs(x1);
   const double ax2 = std::fabs(x2);

   if (is_equal(ax1, 1., 0.01) && is_equal(ax2, 1., 0.01)) {
      return F9_1_1(x1, x2);
   }

   if (is_equal(ax1, 1., 0.01)) {
      return F9_1_x2(x1, x2);
   }

   if (is_equal(ax2, 1., 0.01)) {
      return F9_1_x2(x2, x1);
   }

   if (is_zero(x1, 0.0001)) {
      return F9_0_x2(x1, x2);
   }

   if (is_zero(x2, 0.0001)) {
      return F9_0_x2(x2, x1);
   }

   if (is_equal(ax1, ax2, 0.00001)) {
      return F9_x1_x2(x1, x2);
   }

   const double x12 = sqr(x1);
   const double x22 = sqr(x2);

   return 2/(x12 - x22)*(
      + x12/(x12 - 1)*std::log(x12)
      - x22/(x22 - 1)*std::log(x22));
}

double f(double r) noexcept
{
   return F5(r);
}

double g(double r) noexcept
{
   return F7(r);
}

double f1(double r) noexcept
{
   const double r2 = sqr(r);

   if (is_zero(r, 0.01)) {
      return 18./7.*r2;
   }

   const double d = r2 - 1;

   if (is_equal(std::fabs(r), 1., 0.01)) {
      return 1 + d*(4/7. + d*(-13/70. + d*(3/35. - 23/490.*d)));
   }

   const double d2 = sqr(d);
   const double d3 = d*d2;

   return 6*(r2 + 3)*r2/(7*d2) + 6*(r2 - 5)*sqr(r2)*std::log(r2)/(7*d3);
}

double f2(double r) noexcept
{
   const double r2 = sqr(r);

   if (is_zero(r, 0.01)) {
      return 22./9.*r2;
   }

   const double d = r2 - 1;

   if (is_equal(std::fabs(r), 1., 0.01)) {
      return 1 + d*(16/27. + d*(-49/270. + d*(11/135. - 83/1890.*d)));
   }

   const double d2 = sqr(d);
   const double d3 = d*d2;

   return 2*(r2 + 11)*r2/(9*d2) + 2*(5*r2 - 17)*sqr(r2)*std::log(r2)/(9*d3);
}

double f3(double r) noexcept
{
   if (is_zero(r, 1e-6)) {
      return 4./3.;
   }

   const double r2 = sqr(r);
   const double d = r2 - 1;

   if (is_equal(std::fabs(r), 1., 0.01)) {
      return 1 + d*(2/9. + d*(1/90. + d*(-2/45. + 29/630.*d)));
   }

   const double r4 = sqr(r2);
   const double d2 = sqr(d);
   const double d3 = d*d2;

   return 2*(r4 + 9*r2 + 2)/(3*d2) + 2*(r4 - 7*r2 - 6)*r2*std::log(r2)/(3*d3);
}

double f4(double r) noexcept
{
   if (is_zero(r, 1e-6)) {
      return 12./7.;
   }

   const double r2 = sqr(r);
   const double d = r2 - 1;

   if (is_equal(std::fabs(r), 1., 0.01)) {
      return 1 + d*(2/21. + d*(13/210. + d*(-8/105. + 101/1470.*d)));
   }

   const double r4 = sqr(r2);
   const double d2 = sqr(d);
   const double d3 = d*d2;

   return 2*(5*r4 + 25*r2 + 6)/(7*d2) + 2*(r4 - 19*r2 - 18)*r2*std::log(r2)/(7*d3);
}

namespace
{

/**
 * phi(x) = (x log(x) - x + 1)/(x - 1)^2 = [x log(x)](x, 1, 1)
 *
 * This is a divided difference, so it is regular at x = 1.
 */
double phi(double x) noexcept
{
   return divided_difference(Log_kernel::x_log_x, std::array{x, 1., 1.});
}

/// divided difference (phi(x1) - phi(x2))/(x1 - x2)
double phi(double x1, double x2) noexcept
{
   return divided_difference(Log_kernel::x_log_x, std::array{x1, x2, 1., 1.});
}

/**
 * Whether |r1| and |r2| are so close that the difference of a function of
 * r1^2 and r2^2 must be calculated from its divided difference.
 */
bool use_divided_difference(double r1, double r2) noexcept
{
   const double a1 = std::abs(r1);
   const double a2 = std::abs(r2);

   return std::abs(a1 - a2) < 0.5 * std::max(a1, a2);
}

/**
 * (r1 P(r1^2) - r2 P(r2^2))/(r1 - r2) with P(x) = (a + b x) phi(x).
 *
 * The functions f5, f6 and f7 have this form.  P is regular at x = 1, so
 * r1 and r2 can be (close to) 1 or -1, separately or both.
 */
double f567(double a, double b, double r1, double r2) noexcept
{
   const double x1 = sqr(r1);
   const double x2 = sqr(r2);

   if (x1 == 0. && x2 == 0.) {
      return a;
   }

   const double phi1 = phi(x1);
   const double P1 = (a + b * x1) * phi1;

   if (use_divided_difference(r1, r2)) {
      const double P12 = b * phi1 + (a + b * x2) * phi(x1, x2);
      return P1 + r2 * (r1 + r2) * P12;
   }

   const double P2 = (a + b * x2) * phi(x2);

   return (r1 * P1 - r2 * P2) / (r1 - r2);
}

} // anonymous namespace

/// f5(r1,r2)
double f5(double r1, double r2) noexcept { return 0.75 * f567(1., 1., r1, r2); }

/// f6(r1,r2)
double f6(double r1, double r2) noexcept
{
   return 6. / 7. * f567(0., 1., r1, r2);
}

/// f7(r1,r2)
double f7(double r1, double r2) noexcept { return 6. * f567(1., 0., r1, r2); }

/// f8(r1,r2) = 3/2 (x1 phi(x1) - x2 phi(x2))/(r1 - r2) with xi = ri^2
double f8(double r1, double r2) noexcept
{
   const double x1 = sqr(r1);
   const double x2 = sqr(r2);

   if (x1 == 0. && x2 == 0.) {
      return 0.;
   }

   const double phi1 = phi(x1);

   if (use_divided_difference(r1, r2)) {
      return 1.5 * (r1 + r2) * (phi1 + x2 * phi(x1, x2));
   }

   return 1.5 * (x1 * phi1 - x2 * phi(x2)) / (r1 - r2);
}

double fth1(double y) noexcept
{
   const double eps = 10.*std::numeric_limits<double>::epsilon();

   if (is_zero(y, eps)) {
      return 0.;
   }

   if (is_equal(std::abs(y), 1.0, eps)) {
      return -1.;
   }

   if (!is_zero(y, eps) && !is_equal(std::abs(y), 1.0, eps)) {
      const double y2 = sqr(y);

      return y2*std::log(y2) / (1. - y2);
   }

   return 0.;
}

double fth2(double y) noexcept
{
   const double eps = 10.*std::numeric_limits<double>::epsilon();

   if (is_zero(y, eps)) {
      return 0.;
   }

   if (is_near_one(y)) {
      return series_near_one(y, [](int m) { return xlog_coeff(m + 2); }).f;
   }

   const double y2 = sqr(y);

   return (1. + y2 * std::log(y2) / (1. - y2)) / (1 - y2);
}

double fth3(double y) noexcept
{
   const double eps = 10.*std::numeric_limits<double>::epsilon();
   const double z2 = 1.644934066848226;

   if (is_zero(y, eps)) {
      return z2;
   }

   const double y2 = sqr(y);
   const double pre = -1. + 2 * y2 + 2 * sqr(y2);

   // With Li2(y2) = z2 - log(y2) log(1 - y2) - Li2(1 - y2) the bracket is
   // -y2 log(y2) - Li2(1 - y2), which is real for y2 > 1, too.
   if (is_near_one(y)) {
      // (-y2 log(y2) - Li2(1 - y2))/(1 - y2)^2
      const auto bracket = [](int m) {
         const int n = m + 2;
         return -xlog_coeff(n) - (n % 2 == 0 ? 1. : -1.) / (1. * n * n);
      };
      return pre * series_near_one(y, bracket).f;
   }

   return pre * (-y2 * std::log(y2) - Li2(1. - y2)) / sqr(1 - y2);
}

/// First derivative of F1
double D1F1(double x) noexcept
{
   if (is_near_one(x)) {
      return derivative_x(x, F1_series(x));
   }

   return (2*(-1 + sqr(x)) - std::log(sqr(x))*(1 + sqr(x)))/sqr(-1 + sqr(x));
}

/// First derivative of F2
double D1F2(double x) noexcept
{
   if (is_near_one(x)) {
      const auto s = F2_series(x);
      return 2. * x * (s.f + sqr(x) * s.d1);
   }

   return (-12*x*(3 - 3*quad(x) + std::log(sqr(x))*(1 + quad(x) + 4*sqr(x)))) /
      quad(-1 + sqr(x));
}

/// First derivative of F3
double D1F3(double x) noexcept
{
   if (is_near_one(x)) {
      return derivative_x(x, F3_series(x));
   }

   return (-2*(7 - 13*quad(x) + 6*sqr(x) + std::log(sqr(x))*(1 + 4*quad(x)
      + 15*sqr(x))))/(3.*cube(-1 + sqr(x)));
}

/// First derivative of F4
double D1F4(double x) noexcept
{
   if (is_near_one(x)) {
      return derivative_x(x, F4_series(x));
   }

   return (-2*(-3 + quad(x) + 2*sqr(x)) + std::log(sqr(x))*(2 + 6*sqr(x))) /
         cube(-1 + sqr(x));
}

/// First derivative of F5
double D1F5(double x) noexcept
{
   if (is_near_one(x)) {
      return derivative_x(x, F5_series(x));
   }

   return (-3*(-1 + pow6(x) + 9*quad(x) - 9*sqr(x) - 6*std::log(sqr(x))*(quad(x)
      + sqr(x))))/quad(-1 + sqr(x));
}

/// First derivative of f
double D1f(double x) noexcept { return D1F5(x); }

/// First derivative of g
double D1g(double x) noexcept
{
   if (is_near_one(x)) {
      return 3. * derivative_near_one(x, 1., 0., -3., 1.);
   }

   return (6*x*(2 + pow6(x) - 6*quad(x) + 3*sqr(x)
      + 6*std::log(sqr(x))*sqr(x)))/quad(-1 + sqr(x));
}

/// First derivative of f1
double D1f1(double x) noexcept
{
   if (is_near_one(x)) {
      return 6. / 7. * derivative_near_one(x, 1., -2., -7., 3.);
   }

   return (12*x*(3 + pow6(x) - 11*quad(x) + 7*sqr(x)
      + 2*std::log(sqr(x))*sqr(x)*(5 + sqr(x))))/(7.*quad(-1 + sqr(x)));
}

/// First derivative of f2
double D1f2(double x) noexcept
{
   if (is_near_one(x)) {
      return 2. / 9. * derivative_near_one(x, 5., -2., -19., 7.);
   }

   return (4*x*(11 + 5*pow6(x) - 35*quad(x) + 19*sqr(x)
      + 2*std::log(sqr(x))*sqr(x)*(17 + sqr(x))))/(9.*quad(-1 + sqr(x)));
}

/// First derivative of f3
double D1f3(double x) noexcept
{
   if (is_near_one(x)) {
      return 2. / 3. * derivative_near_one(x, 1., -4., -17., 5.);
   }

   return (4*x*(19 + pow6(x) - 19*quad(x) - sqr(x)
      + std::log(sqr(x))*(6 + 4*quad(x) + 26*sqr(x))))/(3.*quad(-1 + sqr(x)));
}

/// First derivative of f4
double D1f4(double x) noexcept
{
   if (is_near_one(x)) {
      return 2. / 7. * derivative_near_one(x, 1., -16., -53., 17.);
   }

   return (4*x*(55 + pow6(x) - 55*quad(x) - sqr(x)
      + 2*std::log(sqr(x))*(9 + 8*quad(x) + 37*sqr(x))))/(7.*quad(-1 + sqr(x)));
}

namespace
{

/// divided difference of x log(x) over the given nodes and (1, 1)
template <typename... T>
double phi_dd(T... u) noexcept
{
   return divided_difference(Log_kernel::x_log_x, std::array{u..., 1., 1.});
}

/**
 * The functions f5-f8 are, up to their normalization, divided differences
 * G[x,y] = (G(x) - G(y))/(x - y) of
 *
 *    G(x) = x P(x^2)  (f5, f6, f7)    or    G(x) = P(x^2)  (f8),
 *
 * with P(u) = (a + b u) phi(u) and phi(u) = (u log(u) - u + 1)/(u - 1)^2 =
 * [u log(u)](u, 1, 1), which is regular at u = 1.
 */
struct Numerator {
   double a, b;
   bool times_x; ///< G(x) = x P(x^2) if true, P(x^2) otherwise
};

/**
 * Derivative of G[x,y] w.r.t. x.  As G[x,y] is symmetric, the derivative
 * w.r.t. y is the same function with x and y interchanged.
 */
double derivative_dd(const Numerator& n, double x, double y) noexcept
{
   const double ux = sqr(x);
   const double uy = sqr(y);

   if (ux == 0. && uy == 0.) {
      // G[0,0,0], where G is odd (times_x) or P(u) = b u + O(u^2 log(u))
      return n.times_x ? 0. : n.b;
   }

   const double phi_x = phi_dd(ux);
   const double P_x = (n.a + n.b * ux) * phi_x;
   // x P'(x^2), which vanishes for x -> 0
   const double x_dP_x =
      ux == 0. ? 0. : x * (n.b * phi_x + (n.a + n.b * ux) * phi_dd(ux, ux));

   if (std::abs(x - y) < 0.5 * std::max(std::abs(x), std::abs(y))) {
      // x and y have the same sign and are both non-zero
      const double c = n.a + n.b * uy;
      // P[ux,uy] and P[ux,ux,uy]
      const double P_xy = n.b * phi_x + c * phi_dd(ux, uy);
      const double P_xxy = n.b * phi_dd(ux, ux) + c * phi_dd(ux, ux, uy);
      if (n.times_x) {
         return 2. * x_dP_x + y * (P_xy + 2. * x * (x + y) * P_xxy);
      }
      return P_xy + 2. * x * (x + y) * P_xxy;
   }

   const double P_y = (n.a + n.b * uy) * phi_dd(uy);

   if (n.times_x) {
      return (P_x + 2. * x * x_dP_x - (x * P_x - y * P_y) / (x - y)) / (x - y);
   }
   return (2. * x_dP_x - (P_x - P_y) / (x - y)) / (x - y);
}

constexpr Numerator numerator_f5{1., 1., true};
constexpr Numerator numerator_f6{0., 1., true};
constexpr Numerator numerator_f7{1., 0., true};
constexpr Numerator numerator_f8{0., 1., false};

} // anonymous namespace

/// First derivative of f5 w.r.t. 1st argument
double D10f5(double x, double y) noexcept
{
   return 0.75 * derivative_dd(numerator_f5, x, y);
}

/// First derivative of f5 w.r.t. 2nd argument
double D01f5(double x, double y) noexcept
{
   return 0.75 * derivative_dd(numerator_f5, y, x);
}

/// First derivative of f6 w.r.t. 1st argument
double D10f6(double x, double y) noexcept
{
   return 6. / 7. * derivative_dd(numerator_f6, x, y);
}

/// First derivative of f6 w.r.t. 2nd argument
double D01f6(double x, double y) noexcept
{
   return 6. / 7. * derivative_dd(numerator_f6, y, x);
}

/// First derivative of f7 w.r.t. 1st argument
double D10f7(double x, double y) noexcept
{
   return 6. * derivative_dd(numerator_f7, x, y);
}

/// First derivative of f7 w.r.t. 2nd argument
double D01f7(double x, double y) noexcept
{
   return 6. * derivative_dd(numerator_f7, y, x);
}

/// First derivative of f8 w.r.t. 1st argument
double D10f8(double x, double y) noexcept
{
   return 1.5 * derivative_dd(numerator_f8, x, y);
}

/// First derivative of f8 w.r.t. 2nd argument
double D01f8(double x, double y) noexcept
{
   return 1.5 * derivative_dd(numerator_f8, y, x);
}

/// Second derivative of F1
double D2F1(double x) noexcept
{
   if (is_near_one(x)) {
      const auto s = F1_series(x);
      return 2. * x * (3. * s.d1 + 2. * sqr(x) * s.d2);
   }

   return (2 - 6*quad(x) + 4*sqr(x) + 2*std::log(sqr(x))*sqr(x)*(3 +
      sqr(x)))/(x*cube(-1 + sqr(x)));
}

/// Second derivative of F2
double D2F2(double x) noexcept
{
   if (is_near_one(x)) {
      const auto s = F2_series(x);
      const double u = sqr(x);
      return 2. * s.f + 10. * u * s.d1 + 4. * sqr(u) * s.d2;
   }

   return (12*(5 - 11*pow6(x) - 21*quad(x) + 27*sqr(x) + std::log(sqr(x))*(1 +
      3*pow6(x) + 25*quad(x) + 19*sqr(x))))/pow5(-1 + sqr(x));
}

namespace {

/// Ixy(0,y), squared arguments, y != 0
double I0y(double y) noexcept {
   if (is_close(y, 1, 10*std::numeric_limits<double>::epsilon())) {
      const double d = y - 1;
      return 1 + d*(-0.5 + d/3);
   }

   return std::log(y)/(y - 1);
}

/// I(x,y), squared arguments, x == 1, y != 0
double I1y(double x, double y) noexcept {
   const double dy = y - 1;
   const double dy2 = sqr(dy);
   const double dx = (x - 1)/dy2;
   const double y2 = sqr(y);
   const double yly = y*std::log(y);

   return (1 - y + yly)/dy2
      + dx*(0.5 - y2/2 + yly)/dy
      + sqr(dx)*(1./3 + y/2 + yly + y2*(y/6 - 1));
}

/// I(x,y), squared arguments, x == y, x != 0, y != 0
double Ixx(double x, double y) noexcept {
   const double eps_eq = 0.001;

   if (is_close(y, 1, eps_eq)) {
      const double dx = x - 1;
      const double dy = y - 1;
      const double dy2 = sqr(dy);

      return 0.5 + dx*(-1./6 + dy/12 - dy2/20)
         + sqr(dx)*(1./12 - dy/20 + dy2/30)
         - dy/6 + dy2/12;
   }

   const double y2 = sqr(y);
   const double dy = y - 1;
   const double dy2 = sqr(dy);
   const double dxy = (x - y)/dy2;
   const double ly = std::log(y);

   return (dy - ly)/dy2
      + dxy*(0.5 - y2/2 + y*ly)/(dy*y)
      + sqr(dxy)*(1./6 - y + y2*(0.5 + y/3 - ly))/y2;
}

/// I(x,y), x < y, x and y are squared arguments
double Ixy(double x, double y) noexcept {
   const double eps_eq = 0.001;

   if (is_zero(y, 10*std::numeric_limits<double>::epsilon())) {
      return 0;
   }

   if (is_zero(x, 10*std::numeric_limits<double>::epsilon())) {
      return I0y(y);
   }

   if (is_close(x/y, 1, eps_eq)) {
      return Ixx(x, y);
   }

   if (is_close(x, 1, eps_eq)) {
      return I1y(x, y);
   }

   if (is_close(y, 1, eps_eq)) {
      return I1y(y, x);
   }

   const double lx = std::log(x);
   const double ly = std::log(y);

   return (x*(y - 1)*lx - y*(x - 1)*ly)/((x - 1)*(x - y)*(y - 1));
}

/// I(x,y,z), x, y and z are squared arguments
double Ixyz(double x, double y, double z) noexcept {
   sort(x, y, z);

   if (is_zero(z, 10*std::numeric_limits<double>::epsilon())) {
      return 0;
   }

   return Ixy(x/z, y/z)/z;
}

} // anonymous namespace

double Iabc(double a, double b, double c) noexcept {
   return Ixyz(sqr(a), sqr(b), sqr(c));
}

/// Delta function from hep-ph/0907.47682v1
double delta_xyz(double x, double y, double z) noexcept
{
   return sqr(x)+sqr(y)+sqr(z)-2*(x*y+x*z+y*z);
}

namespace {
   /// lambda^2(u,v)
   double lambda_2(double u, double v) noexcept
   {
      return sqr(1 - u - v) - 4*u*v;
   }

   /// u < 1 && v < 1, lambda^2(u,v) > 0; note: phi_pos(u,v) = phi_pos(v,u)
   /// Davydychev Eq.(4.10)
   double phi_pos(double u, double v) noexcept
   {
      const double eps = 1.0e-7;

      if (is_equal(u, 1.0, eps) && is_equal(v, 1.0, eps)) {
         return 2.343907238689459;
      }

      const double pi23 = 3.2898681336964529; // Pi^2/3
      const auto lambda = std::sqrt(lambda_2(u,v));

      if (is_equal(u, v, eps)) {
         return (- sqr(std::log(u))
                 + 2*sqr(std::log(0.5*(1 - lambda)))
                 - 4*Li2(0.5*(1 - lambda))
                 + pi23)/lambda;
      }

      return (- std::log(u)*std::log(v)
              + 2*std::log(0.5*(1 - lambda + u - v))*std::log(0.5*(1 - lambda - u + v))
              - 2*Li2(0.5*(1 - lambda + u - v))
              - 2*Li2(0.5*(1 - lambda - u + v))
              + pi23)/lambda;
   }

   /// Cl2(2*acos(x))
   double cl2acos(double x) noexcept
   {
      return Cl2(2*std::acos(x));
   }

   /// lambda^2(u,v) < 0, u = 1
   double phi_neg_1v(double v) noexcept
   {
      return 2*(cl2acos(1 - 0.5*v) + 2*cl2acos(0.5*std::sqrt(v)));
   }

   /// lambda^2(u,v) < 0; note: phi_neg(u,v) = phi_neg(v,u)
   /// Davydychev Eq.(4.15)
   double phi_neg(double u, double v) noexcept
   {
      const double eps = 1.0e-7;

      if (is_equal(u, 1.0, eps) && is_equal(v, 1.0, eps)) {
         // -I/9 (Pi^2 - 36 PolyLog[2, (1 - I Sqrt[3])/2])/Sqrt[3]
         return 2.343907238689459;
      }

      const auto lambda = std::sqrt(-lambda_2(u,v));

      if (is_equal(u, v, eps)) {
         return 4*Cl2(2*std::asin(std::sqrt(0.25/u)))/lambda;
      }

      if (is_equal(u, 1.0, eps)) {
         return phi_neg_1v(v)/lambda;
      }

      if (is_equal(v, 1.0, eps)) {
         return phi_neg_1v(u)/lambda;
      }

      const auto sqrtu = std::sqrt(u);
      const auto sqrtv = std::sqrt(v);

      return 2*(+ cl2acos(0.5*(1 + u - v)/sqrtu)
                + cl2acos(0.5*(1 - u + v)/sqrtv)
                + cl2acos(0.5*(-1 + u + v)/(sqrtu*sqrtv)))/lambda;
   }

   /**
    * Phi(u,v) with u = x/z, v = y/z.
    *
    * The following identities hold:
    * Phi(u,v) = Phi(v,u) = Phi(1/u,v/u)/u = Phi(1/v,u/v)/v
    */
   double phi_uv(double u, double v) noexcept
   {
      const auto lambda = lambda_2(u,v);

      if (is_zero(lambda, 1e-11)) {
         // phi_uv is always multiplied by lambda.  So, in order to
         // avoid nans if lambda == 0, we simply return 0
         return 0.0;
      }

      if (lambda > 0.) {
         if (u <= 1 && v <= 1) {
            return phi_pos(u,v);
         }
         const auto oou = 1/u;
         const auto vou = v/u;
         if (u >= 1 && vou <= 1) {
            return phi_pos(oou,vou)*oou;
         }
         // v >= 1 && u/v <= 1
         const auto oov = 1/v;
         return phi_pos(oov,1/vou)*oov;
      }

      return phi_neg(u,v);
   }
} // anonymous namespace

/**
 * \f$\Phi(x,y,z)\f$ function.  The arguments x, y and z are
 * interpreted as squared masses.
 *
 * Davydychev and Tausk, Nucl. Phys. B397 (1993) 23
 *
 * @param x squared mass
 * @param y squared mass
 * @param z squared mass
 *
 * @return \f$\Phi(x,y,z)\f$
 */
double phi_xyz(double x, double y, double z) noexcept
{
   const auto u = x/z, v = y/z;
   return phi_uv(u,v);
}

/**
 * B0 function for zero momentum, arxiv:0901.2065 Eq (130)
 *
 * @param m1 \f$m_1\f$ (not squared)
 * @param m2 \f$m_2\f$ (not squared)
 * @param scale \f$Q\f$ (not squared)
 *
 * @return \f$B_0(p=0,m_1,m_2,Q)\f$
 */
double B0(double m1, double m2, double scale) noexcept
{
   return Loop_library::get().B0(0, m1*m1, m2*m2, scale*scale).real();
}

/**
 * B0' function for zero momentum, Eqs. (B16)-(B17) of
 * Phys. Rev. D 84 (2011) 034030
 *
 * @note The sign is the one of the published version, which the
 * formulas for the THDM threshold corrections assume (see
 * meta/THDM/Thresholds_1L_full.m).  It is opposite to Eq (130) of
 * arxiv:0901.2065v1 and to the derivative of B0 w.r.t. \f$p^2\f$.
 *
 * @param m1 \f$m_1\f$ (not squared)
 * @param m2 \f$m_2\f$ (not squared)
 *
 * @return \f$B_0'(p=0,m_1,m_2) = -\partial B_0/\partial p^2\f$
 */
double DB0(double m1, double m2) noexcept
{
   const double eps = 10.*std::numeric_limits<double>::epsilon();
   const double m12 = sqr(m1);
   const double m14 = sqr(m12);
   const double m22 = sqr(m2);
   const double m24 = sqr(m22);

   if (is_zero(m12, eps) || is_zero(m22, eps)) {
      return 0.;
   }

   if (is_equal_rel(m12, m22, 1e-3)) {
      return -1. / (6. * m22);
   }

   return -(m14 - m24 + 2 * m12 * m22 * std::log(m22 / m12)) /
          (2 * cube(m12 - m22));
}

/**
 * C0 function for zero momentum, arxiv:0901.2065 Eq (130)
 *
 * \f$C_0(0,m_1,m_2,m_3) = -I_{abc}(m_1,m_2,m_3)\f$
 *
 * @param m1 \f$m_1\f$ (not squared)
 * @param m2 \f$m_2\f$ (not squared)
 * @param m3 \f$m_3\f$ (not squared)
 *
 * @return \f$C_0(p=0,m_1,m_2,m_3)\f$
 */
double C0(double m1, double m2, double m3) noexcept
{
   return softsusy::c0(m1, m2, m3);
}

double D0(double m1, double m2, double m3, double m4) noexcept
{
   return softsusy::d0(m1,m2,m3,m4);
}

/**
 * \f$\tilde{D}_2\f$ for zero momentum, arxiv:0901.2065 Eq (131)
 *
 * @param m1  \f$m_1\f$ (not squared)
 * @param m2  \f$m_2\f$ (not squared)
 * @param m3  \f$m_3\f$ (not squared)
 * @param m4  \f$m_4\f$ (not squared)
 *
 * @return \f$\tilde{D}_2(m_1,m_2,m_3,m_4)\f$
 */
double D2t(double m1, double m2, double m3, double m4) noexcept
{
   return C0(m2, m3, m4) + m1*m1 * D0(m1, m2, m3, m4);
}

/**
 * \f$\tilde{D}_4\f$ for zero momentum, arxiv:0901.2065 Eq (131)
 *
 * @param m1  \f$m_1\f$ (not squared)
 * @param m2  \f$m_2\f$ (not squared)
 * @param m3  \f$m_3\f$ (not squared)
 * @param m4  \f$m_4\f$ (not squared)
 * @param scale \f$Q\f$ (not squared)
 *
 * @return \f$\tilde{D}_4(m_1,m_2,m_3,m_4,Q)\f$
 */
double D4t(double m1, double m2, double m3, double m4, double scale) noexcept
{
   return B0(m3, m4, scale) + (m1*m1 + m2*m2) * C0(m2, m3, m4)
      + quad(m1) * D0(m1, m2, m3, m4);
}

/**
 * \f$W\f$ for zero momentum, Eqs. (B16)-(B17) of
 * Phys. Rev. D 84 (2011) 034030
 *
 * @note The sign is the one of the published version, opposite to
 * Eq (130) of arxiv:0901.2065v1, see DB0().
 *
 * @param m1 \f$m_1\f$ (not squared)
 * @param m2 \f$m_2\f$ (not squared)
 * @param scale \f$Q\f$ (not squared)
 *
 * @return \f$W(m_1,m_2,Q)\f$
 */
double W(double m1, double m2, double scale) noexcept
{
   const double eps = 10.*std::numeric_limits<double>::epsilon();
   const double m12 = sqr(m1);
   const double m14 = sqr(m12);
   const double m22 = sqr(m2);
   const double m24 = sqr(m22);
   const double m26 = m24 * m22;
   const double Q2  = sqr(scale);

   if (is_zero(m12, eps) || is_zero(m22, eps) || is_zero(Q2, eps)) {
      return 0.;
   }

   if (is_equal_rel(m12, m22, 1e-3)) {
      return -2. / 3. + 2. * std::log(Q2 / m22);
   }

   return 2 * std::log(Q2 / m12) +
          std::log(m22 / m12) * (2 * m26 - 6 * m12 * m24) / cube(m12 - m22) +
          (m14 - 6 * m22 * m12 + m24) / sqr(m12 - m22);
}

} // namespace threshold_loop_functions
} // namespace flexiblesusy
