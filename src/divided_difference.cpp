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
#include <cstdlib>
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
 * Largest relative spread (x_max - x_min)/x_min of nodes whose divided
 * difference is calculated from its Taylor series.  The recursion loses
 * about (x_min/(x_max - x_min))^order of the precision to cancellations
 * (1e-9 with 4 nodes at a spread of 1e-2), while the series converges for
 * any spread, as the singularity of log(x) at 0 lies outside the nodes;
 * at a spread of 1 it needs up to ~50 terms.  With this threshold up to 4
 * nodes are accurate to ~1e-13 relative.
 */
constexpr double taylor_threshold = 1.;

/// maximum number of terms of the Taylor series
constexpr int max_taylor_terms = 128;

/// 1/n for n < inverse_table_size (0 for n = 0)
constexpr int inverse_table_size = 128;
constexpr std::array<double, inverse_table_size> inverse_table = [] {
   std::array<double, inverse_table_size> a{};
   for (int n = 1; n < inverse_table_size; n++) {
      a[n] = 1. / n;
   }
   return a;
}();

double inverse(int n) noexcept
{
   return n < inverse_table_size ? inverse_table[n] : 1. / n;
}

/// c^e for an integer e
double integer_power(double c, int e) noexcept
{
   double r = 1.;
   for (int i = 0; i < std::abs(e); i++) {
      r *= c;
   }
   return e >= 0 ? r : 1. / r;
}

/**
 * Largest n of the Taylor coefficients given by low_coefficient().  The
 * coefficients of x^p log(x) with n <= p contain log(c), so it is at least
 * p.
 */
template <Log_kernel K>
constexpr int max_low_order = K == Log_kernel::x3_log_x ? 3 : 2;

/**
 * Scaled Taylor coefficient b_n of x^p log(x) at c > 0 for
 * n <= max_low_order, which can contain log(c): the coefficient of
 * (x - c)^n is b_n c^(p-n) (the powers of c are applied by the caller, so
 * that none of them under- or overflows).  The coefficients of larger n
 * don't contain log(c) and are given by high_coefficient(); the caller
 * (taylor_sum()) only passes n <= max_low_order here.
 */
double low_coefficient(Log_kernel k, int n, double log_c) noexcept
{
   std::array<double, 4> b{};
   switch (k) {
   case Log_kernel::log_x:
      b = {log_c, 1., -0.5};
      break;
   case Log_kernel::x_log_x:
      b = {log_c, log_c + 1., 0.5};
      break;
   case Log_kernel::x2_log_x:
      b = {log_c, 2. * log_c + 1., log_c + 1.5};
      break;
   case Log_kernel::x3_log_x:
      b = {log_c, 3. * log_c + 1., 3. * log_c + 2.5, log_c + 11. / 6.};
      break;
   }
   return b[n];
}

/// scaled Taylor coefficient b_n of x^p log(x) for n > max_low_order, see
/// low_coefficient()
template <Log_kernel K>
constexpr double high_coefficient_exact(int n) noexcept
{
   const double sgn = (n % 2 == 0) ? 1. : -1.;
   if constexpr (K == Log_kernel::log_x) {
      return -sgn / n;
   } else if constexpr (K == Log_kernel::x_log_x) {
      return sgn / (n * (n - 1.));
   } else if constexpr (K == Log_kernel::x2_log_x) {
      return -2. * sgn / (n * (n - 1.) * (n - 2.));
   } else {
      static_assert(K == Log_kernel::x3_log_x);
      return 6. * sgn / (n * (n - 1.) * (n - 2.) * (n - 3.));
   }
}

constexpr int coefficient_table_size = 160;

template <Log_kernel K>
constexpr std::array<double, coefficient_table_size> coefficient_table = [] {
   std::array<double, coefficient_table_size> a{};
   for (int n = max_low_order<K> + 1; n < coefficient_table_size; n++) {
      a[n] = high_coefficient_exact<K>(n);
   }
   return a;
}();

template <Log_kernel K>
double high_coefficient(int n) noexcept
{
   return n < coefficient_table_size ? coefficient_table<K>[n]
                                     : high_coefficient_exact<K>(n);
}

/**
 * Complete homogeneous symmetric polynomials h_m(u_0..u_j), j < N, of the
 * scaled nodes, built up degree by degree with
 * h_m(u_0..u_j) = h_m(u_0..u_{j-1}) + u_j h_{m-1}(u_0..u_j), so that the
 * chain of dependent operations is (number of terms + N) long.  For N <= 4
 * (most loop functions) the state is held in scalars, which the compilers
 * keep in registers (g++ packs the array version into vector registers,
 * which makes it slower); N = 0 stands for a run-time number of nodes.
 */
template <std::size_t N>
class Homogeneous_polynomials
{
public:
   explicit Homogeneous_polynomials(std::span<const double> u) noexcept
   {
      std::copy(u.begin(), u.end(), uu.begin());
      g.fill(1.);
   }
   /// returns h_m(u_0..u_{N-1}) of the next degree m
   double next() noexcept
   {
      g[0] *= uu[0];
      for (std::size_t j = 1; j < N; j++) {
         g[j] = g[j - 1] + uu[j] * g[j];
      }
      return g[N - 1];
   }

private:
   std::array<double, N> uu{};
   std::array<double, N> g{};
};

template <>
class Homogeneous_polynomials<2>
{
public:
   explicit Homogeneous_polynomials(std::span<const double> u) noexcept
      : u0(u[0]), u1(u[1])
   {
   }
   double next() noexcept
   {
      g0 *= u0;
      g1 = g0 + u1 * g1;
      return g1;
   }

private:
   double u0, u1, g0{1.}, g1{1.};
};

template <>
class Homogeneous_polynomials<3>
{
public:
   explicit Homogeneous_polynomials(std::span<const double> u) noexcept
      : u0(u[0]), u1(u[1]), u2(u[2])
   {
   }
   double next() noexcept
   {
      g0 *= u0;
      g1 = g0 + u1 * g1;
      g2 = g1 + u2 * g2;
      return g2;
   }

private:
   double u0, u1, u2, g0{1.}, g1{1.}, g2{1.};
};

template <>
class Homogeneous_polynomials<4>
{
public:
   explicit Homogeneous_polynomials(std::span<const double> u) noexcept
      : u0(u[0]), u1(u[1]), u2(u[2]), u3(u[3])
   {
   }
   double next() noexcept
   {
      g0 *= u0;
      g1 = g0 + u1 * g1;
      g2 = g1 + u2 * g2;
      g3 = g2 + u3 * g3;
      return g3;
   }

private:
   double u0, u1, u2, u3, g0{1.}, g1{1.}, g2{1.}, g3{1.};
};

/// variable number of nodes (more than 8)
template <>
class Homogeneous_polynomials<0>
{
public:
   explicit Homogeneous_polynomials(std::span<const double> u)
      : uu(u.begin(), u.end()), g(u.size(), 1.)
   {
   }
   double next() noexcept
   {
      g[0] *= uu[0];
      for (std::size_t j = 1; j < g.size(); j++) {
         g[j] = g[j - 1] + uu[j] * g[j];
      }
      return g.back();
   }

private:
   std::vector<double> uu;
   std::vector<double> g;
};

/**
 * Sum of the Taylor series sum_m b_{order+m} h_m(u), truncated where the
 * bound C(order + m, m) u_max^m on the h_m falls below 1e-18 (the
 * coefficients b_n with n > max_low_order are at most 1 in magnitude, and
 * the others, which can contain log(c), are always kept).  For coincident
 * nodes (u_max = 0) all higher terms vanish.
 */
template <Log_kernel K, std::size_t N>
double taylor_sum(std::span<const double> u, double u_max,
                  double log_c) noexcept
{
   const int order = static_cast<int>(u.size()) - 1;
   Homogeneous_polynomials<N> h(u);
   double sum = order <= max_low_order<K> ? low_coefficient(K, order, log_c)
                                          : high_coefficient<K>(order);
   int m = 1;
   for (; order + m <= max_low_order<K>; m++) {
      sum += low_coefficient(K, order + m, log_c) * h.next();
   }
   double bound = 1.;
   for (int i = 1; i < m; i++) {
      bound *= u_max * (order + i) * inverse(i);
   }
   for (; m < max_taylor_terms; m++) {
      bound *= u_max * (order + m) * inverse(m);
      if (bound <= 1e-18) {
         break;
      }
      sum += high_coefficient<K>(order + m) * h.next();
   }
   return sum;
}

template <Log_kernel K>
double taylor_sum(std::span<const double> u, double u_max,
                  double log_c) noexcept
{
   switch (u.size()) {
   case 2:
      return taylor_sum<K, 2>(u, u_max, log_c);
   case 3:
      return taylor_sum<K, 3>(u, u_max, log_c);
   case 4:
      return taylor_sum<K, 4>(u, u_max, log_c);
   case 5:
      return taylor_sum<K, 5>(u, u_max, log_c);
   case 6:
      return taylor_sum<K, 6>(u, u_max, log_c);
   case 7:
      return taylor_sum<K, 7>(u, u_max, log_c);
   case 8:
      return taylor_sum<K, 8>(u, u_max, log_c);
   default:
      break;
   }
   return taylor_sum<K, 0>(u, u_max, log_c);
}

/**
 * Divided difference of the nodes x (at least 2, sorted) from the Taylor
 * series around their centre c: the divided difference of (x - c)^n is
 * the complete homogeneous symmetric polynomial h_{n-r} of the x_i - c.
 * Used for nodes within a relative spread of taylor_threshold.
 */
double divided_difference_taylor(Log_kernel k,
                                 std::span<const double> x) noexcept
{
   constexpr std::size_t max_stack_nodes = 8;
   const std::size_t n = x.size();
   const int order = static_cast<int>(n) - 1;
   const double lo = x.front();
   const double hi = x.back();
   const double c = 0.5 * (lo + hi);
   const double log_c = std::log(c);
   const double u_max = 0.5 * (hi - lo) / c;
   const double inv_c = 1. / c;

   // scaled nodes u_i = (x_i - c)/c, |u_i| <= u_max < 1
   std::array<double, max_stack_nodes> u_stack{};
   std::vector<double> u_heap;
   std::span<double> u(u_stack.data(), std::min(n, max_stack_nodes));
   if (n > max_stack_nodes) {
      u_heap.resize(n);
      u = u_heap;
   }
   for (std::size_t i = 0; i < n; i++) {
      u[i] = (x[i] - c) * inv_c;
   }

   double sum = 0.;
   switch (k) {
   case Log_kernel::log_x:
      sum = taylor_sum<Log_kernel::log_x>(u, u_max, log_c);
      break;
   case Log_kernel::x_log_x:
      sum = taylor_sum<Log_kernel::x_log_x>(u, u_max, log_c);
      break;
   case Log_kernel::x2_log_x:
      sum = taylor_sum<Log_kernel::x2_log_x>(u, u_max, log_c);
      break;
   case Log_kernel::x3_log_x:
      sum = taylor_sum<Log_kernel::x3_log_x>(u, u_max, log_c);
      break;
   }

   // the coefficient of (x - c)^n is b_n c^(p-n), and h_m of the x_i - c
   // is c^m h_m of the u_i: together c^(p - order)
   return sum * integer_power(c, power(k) - order);
}

/// whether f[x_i..x_j] (i < j) is calculated from its Taylor series
bool is_clustered(std::span<const double> x, std::size_t i,
                  std::size_t j) noexcept
{
   const double lo = x[i];
   return lo > 0. && x[j] - lo <= taylor_threshold * lo;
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
 * a relative spread of taylor_threshold are expanded in a Taylor series,
 * otherwise the recursion
 * f[x_i..x_j] = (f[x_{i+1}..x_j] - f[x_i..x_{j-1}])/(x_j - x_i) is used,
 * which divides by the largest difference of the sorted nodes.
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
