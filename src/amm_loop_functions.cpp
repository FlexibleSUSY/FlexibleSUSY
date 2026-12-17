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

#include "amm_loop_functions.hpp"
#include "Cl2.hpp"
#include "Li2.hpp"
#include "divided_difference.hpp"
#include "error.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <utility>

namespace flexiblesusy {
namespace amm_loop_functions {
namespace two_loop {

namespace {

void sort(double& x, double& y)
{
   if (x > y) {
      std::swap(x, y);
   }
}

/// adds a * x to y component-wise
template <std::size_t N>
void add_scaled(std::array<double, N>& y, double a,
                const std::array<double, N>& x)
{
   for (std::size_t i = 0; i < N; i++) {
      y[i] += a * x[i];
   }
}

/**
 * Sum of the tanh-sinh weights times the integrand f(t, 1 - t) over the
 * nodes s = k h of one level: all k >= 0 on the first level, the odd k
 * on the following ones (the even ones are those of the previous level).
 * t = (1 + tanh(u))/2, u = pi/2 sinh(s), s in [-s_max, s_max].
 */
template <std::size_t N, class F>
std::array<double, N> tanh_sinh_level_sum(const F& f, double h,
                                          bool first_level)
{
   constexpr double pi_2 = 1.5707963267948966;
   constexpr double s_max = 4; // 1 - t > exp(-2 u) ~ 1e-37

   std::array<double, N> sum{};
   const int k_step = first_level ? 1 : 2;

   for (int k = first_level ? 0 : 1; k * h <= s_max; k += k_step) {
      const double s = k * h;
      const double u = pi_2 * std::sinh(s);
      const double em = std::exp(-2 * u);
      // dt/ds = pi/4 cosh(s) / cosh(u)^2 = pi cosh(s) em/(1 + em)^2
      const double w = 2 * pi_2 * std::cosh(s) * em / ((1 + em) * (1 + em));
      // t(s) and 1 - t(s) = t(-s), each calculated without cancellation
      const double t_plus = 1 / (1 + em);
      const double t_minus = em / (1 + em);
      add_scaled(sum, w, f(t_plus, t_minus));
      if (k != 0) {
         add_scaled(sum, w, f(t_minus, t_plus));
      }
   }

   return sum;
}

/**
 * Integral over t in (0, 1) of the vector-valued function f(t, 1 - t)
 * by tanh-sinh quadrature, which converges fast also for integrable
 * singularities at the end points.  The step is halved until all
 * components change by less than rel_eps (relative).
 */
template <std::size_t N, class F>
std::array<double, N> integrate_tanh_sinh(const F& f, double rel_eps)
{
   constexpr int max_levels = 9;
   double h = 0.5;
   std::array<double, N> result{};
   add_scaled(result, h, tanh_sinh_level_sum<N>(f, h, true));

   for (int level = 1; level < max_levels; level++) {
      h /= 2;
      std::array<double, N> new_result{};
      add_scaled(new_result, 0.5, result);
      add_scaled(new_result, h, tanh_sinh_level_sum<N>(f, h, false));
      bool converged = true;
      for (std::size_t i = 0; i < N; i++) {
         if (std::abs(new_result[i] - result[i]) >
             rel_eps * std::abs(new_result[i])) {
            converged = false;
         }
      }
      result = new_result;
      if (converged) {
         break;
      }
   }

   return result;
}

} // anonymous namespace

/**
 * Barr-Zee 2-loop function with fermion loop and pseudoscalar and
 * photon mediators (arXiv:1502.04199 Eq 26).
 *
 * @param z squared mass ratio
*/
double BarrZeeLoopFP(double z)
{
   if (z < 0) {
      throw OutOfBoundsError("BarrZeeLoopFP: argument must not be negative.");
   } else if (z == 0) {
      return 0;
   } else if (z < std::numeric_limits<double>::epsilon()) {
      constexpr double pi26 = 1.6449340668482264; // Pi^2/6
      const double lz = std::log(z);
      return z*(pi26 + 0.5*lz*lz);
   } else if (z < 0.25) {
      const double y = std::sqrt(1 - 4*z); // 0 < y < 1
      constexpr double c = -4.9348022005446793; // -Pi^2/2
      const double q = (1 + y)/(1 - y);
      const double lq = std::log(q);
      return z/y*(2*Li2(1 + q) - lq*(std::log(z) - 0.5*lq) + c);
   } else if (z == 0.25) {
      return 0.69314718055994531; // Log[4]
   }

   // z > 0.25
   const double y = std::sqrt(-1 + 4*z);
   const double theta = std::atan2(y, 2*z - 1);
   return 2*z/y*Cl2(theta);
}

/**
 * Barr-Zee 2-loop function with fermion loop and scalar and photon
 * mediators (arXiv:1502.04199 Eq 25).
 *
 * @param z squared mass ratio.
 */
double BarrZeeLoopFS(double z)
{
   if (z < 0) {
      throw OutOfBoundsError("BarrZeeLoopFS: argument must not be negative.");
   } else if (z == 0) {
      return 0;
   } if (z > 1e2) {
      const double lz = std::log(z);
      const double iz = 1/z;
      return (-13./18 - 1./3*lz) + iz*(-26./300 - 15./300*lz
         + iz*(-673./44100 - 420./44100*lz + iz*(-971./317520 - 630./317520*lz)));
   }

   return (2*z - 1)*BarrZeeLoopFP(z) - z*(2 + std::log(z));
}

/**
 * Barr-Zee 2-loop function with fermion loop and pseudoscalar and Z
 * boson mediators.
 *
 * @param x squared mass ratio (mf/ms)^2.
 * @param y squared mass ratio (mf/mz)^2.
 */
double BarrZeeLoopFPZ(double x, double y)
{
   if (x < 0 || y < 0) {
      throw OutOfBoundsError("BarrZeeLoopFPZ: arguments must not be negative.");
   }

   sort(x, y);

   constexpr double eps = 1e-8;

   if (x == 0 || y == 0) {
      return 0;
   } else if (std::abs(1 - x/y) < eps) {
      if (std::abs(x - 0.25) < eps) {
         // -(1 + 2*Log[2])/6 + O(x - 1/4)
         return -0.39771572685331510 - 0.87269032593060833*(x - 0.25);
      }
      return x*(2*BarrZeeLoopFP(x) + std::log(x))/(1 - 4*x);
   }

   return (y*BarrZeeLoopFP(x) - x*BarrZeeLoopFP(y))/(x - y);
}

/**
 * Barr-Zee 2-loop function with fermion loop and scalar and Z boson
 * mediators.
 *
 * @param x squared mass ratio (mf/ms)^2.
 * @param y squared mass ratio (mf/mz)^2.
 */
double BarrZeeLoopFSZ(double x, double y)
{
   if (x < 0 || y < 0) {
      throw OutOfBoundsError("BarrZeeLoopFSZ: arguments must not be negative.");
   }

   sort(x, y);

   constexpr double eps = 1e-8;

   if (x == 0 || y == 0) {
      return 0;
   } else if (std::abs(1 - x/y) < eps) {
      if (std::abs(x - 0.25) < eps) {
         // (-1 + 4*Log[2])/6 + O(x - 1/4)
         return 0.29543145370663021 + 0.61807097779182499*(x - 0.25);
      } else if (x >= 1e3) {
         const double ix = 1/x;
         const double lx = std::log(x);
         return 7./18 + 1./3*lx
            + ix*(37./300 + 1./10*lx
            + ix*(533./14700 + 1./35*lx
            + ix*(1627./158760 + 1./126*lx
            + ix*(18107./6.40332e6 + 1./462*lx))));
      }
      return x*(1 - 4*x + 4*x*BarrZeeLoopFP(x) + std::log(x)*(1 - 2*x))/(4*x - 1);
   }

   return (y*BarrZeeLoopFS(x) - x*BarrZeeLoopFS(y))/(x - y);
}

/**
 * Barr-Zee 2-loop function with scalar loop and scalar and photon
 * mediators (arXiv:1502.04199 Eq 27).
 *
 * @param z squared mass ratio
 */
double BarrZeeLoopS(double z)
{
   if (z < 0) {
      throw OutOfBoundsError("BarrZeeLoopS: argument must not be negative.");
   } else if (z == 0) {
      return 0;
   }

   return 1 + 0.5*std::log(z) - BarrZeeLoopFP(z);
}

/**
 * Barr-Zee 2-loop function with vector loop and scalar and photon
 * mediators (arXiv:1502.04199 Eq 28).
 *
 * @param z squared mass ratio
 */
double BarrZeeLoopV(double z)
{
   if (z < 0) {
      throw OutOfBoundsError("BarrZeeLoopV: argument must not be negative.");
   } else if (z == 0) {
      return 0; // actually -inf; return 0 to avoid propagation of inf
   } if (z >= 1e2) {
      const double lz = std::log(z);
      const double iz = 1/z;
      return 89./12 + 42./12*lz + iz*(284./360 + 165./360*lz
         + iz*(6199./44100 + 3885./44100*lz
         + iz*(30017./1.0584e6 + 19530./1.0584e6*lz
         + iz*(83351./1.37214e7 + 55440./1.37214e7*lz
         + iz*(34978051./2.597186592e10 + 23603580./2.597186592e10*lz)))));
   }

   return (17./2 - 15*z)*BarrZeeLoopFP(z) + (0.5 + 7.5*z)*(2 + std::log(z));
}

/**
 * Barr-Zee 2-loop functions with a loop of two different fermions F_x,
 * F_y (masses m_x, m_y) and scalar and Z boson mediators, for
 * off-diagonal Z couplings Z-F_y-F_x.  The photon couples to F_x or to
 * F_y; the sum of both diagrams is
 *
 *    A = int_0^1 dt (1 - t)(2 - t) J(t),
 *    B = int_0^1 dt t (1 + t) J(t),
 *    C = int_0^1 dt t (1 - t) J(t),
 *
 *    J(t) = [x log x](m_S^2, m_Z^2, c(t)) / (t (1 - t)),
 *    c(t) = ((1 - t) m_x^2 + t m_y^2) / (t (1 - t)),
 *
 * where [x log x](a, b, c) is the second divided difference of x log x
 * (= -C0 at zero external momenta).  The functions have dimension
 * 1/mass^2.  In the contribution to a_l (see templates/amm.cpp.in), A is
 * multiplied by m_x and B by m_y, so A = 0 is returned for m_x = 0 and
 * B = 0 for m_y = 0, where the integrals diverge.  Under the exchange
 * x <-> y, A and B swap and C stays.
 *
 * The integrals are calculated by tanh-sinh quadrature, which handles
 * the integrable logarithmic singularities of J(t) at the end points.
 *
 * @param mx2 squared mass m_x^2
 * @param my2 squared mass m_y^2
 * @param ms2 squared scalar mass m_S^2
 * @param mz2 squared Z boson mass m_Z^2
 *
 * @return {A, B, C}
 */
std::array<double, 3> BarrZeeLoopFFZ(double mx2, double my2, double ms2,
                                     double mz2)
{
   if (mx2 < 0 || my2 < 0 || ms2 < 0 || mz2 < 0) {
      throw OutOfBoundsError("BarrZeeLoopFFZ: arguments must not be negative.");
   }

   if (mx2 == 0 && my2 == 0) {
      return {0, 0, 0};
   }

   // the divided difference of x log x is homogeneous of degree -1:
   // scale the nodes to O(1)
   const double scale = std::max({mx2, my2, ms2, mz2});
   const double x = mx2 / scale;
   const double y = my2 / scale;
   const double a = ms2 / scale;
   const double b = mz2 / scale;

   // integrand at t, with 1 - t given separately for precision near t = 1
   const auto integrand = [&](double t, double tm) {
      const double tt = t * tm;
      const double c = (tm * x + t * y) / tt;
      const double j = divided_difference(Log_kernel::x_log_x,
                                          std::array<double, 3>{a, b, c}) /
                       tt;
      return std::array<double, 3>{mx2 == 0 ? 0 : tm * (1 + tm) * j,
                                   my2 == 0 ? 0 : t * (1 + t) * j, t * tm * j};
   };

   auto result = integrate_tanh_sinh<3>(integrand, 1e-13);

   for (auto& r : result) {
      r /= scale;
   }

   return result;
}

} // namespace two_loop
} // namespace amm_loop_functions
} // namespace flexiblesusy
