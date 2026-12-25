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

#ifndef DEGENERATE_MASSES_H
#define DEGENERATE_MASSES_H

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

namespace flexiblesusy
{

/// removable singularity of a formula at |m[moved]| = |m[other]| + offset
template <typename T>
struct Singular_pair {
   std::size_t moved; ///< index of the mass that is moved away from the singularity
   std::size_t other; ///< index of the second mass
   T offset = 0;
};

/**
 * Evaluates f(m) for a formula f that is a smooth function of the
 * masses m, but contains spurious poles, such as 1/(m_i - m_j)^n, i.e.
 * that is 0/0 for m_i = m_j and loses its digits close to it.
 *
 * If no mass is close to a singularity, f(m) is returned.  Otherwise the
 * first mass of each pair that is close to its singularity is moved to
 * m_i (1 + k step_i) with k = -3, ..., 3, and f at k = 0 is interpolated
 * from the 6 points with k != 0.  The error is of the order (step m/M)^6,
 * where M is the mass scale over which f varies.
 *
 * Everything that is kept fixed when the masses move must be a parameter
 * in which f is smooth: X_t, for example, but not the stop mixing angle.
 *
 * @param m masses (or squared masses) of either sign
 * @param step relative step size of each mass, of either sign.  A mass is
 *    close to a singularity if its relative distance is below |step|/2.
 *    The steps must differ if both masses of a pair can be moved.
 * @param pairs singularities
 * @param f function of std::array<T, N>
 */
template <typename T, std::size_t N, std::size_t M, typename F>
auto evaluate_near_degenerate_masses(
   const std::array<T, N>& m, const std::array<T, N>& step,
   const std::array<Singular_pair<T>, M>& pairs, const F& f) -> decltype(f(m))
{
   // distance to the singularity, relative to the mass
   const auto distance = [](const std::array<T, N>& x,
                            const Singular_pair<T>& p) -> T {
      const T a = std::abs(x[p.moved]);
      const T b = std::abs(x[p.other]);
      const T max = std::max(a, b);
      return max > 0 ? std::abs(a - b - p.offset) / max : T(0);
   };

   std::array<bool, N> is_moved{};
   for (const auto& p : pairs) {
      if (distance(m, p) < std::abs(step[p.moved]) / 2) {
         is_moved[p.moved] = true;
      }
   }

   if (std::none_of(is_moved.begin(), is_moved.end(),
                    [](bool b) { return b; })) {
      return f(m);
   }

   const auto shifted = [&](T k) {
      auto result = m;
      for (std::size_t i = 0; i < N; i++) {
         if (is_moved[i]) {
            result[i] *= 1 + k * step[i];
         }
      }
      return result;
   };

   // smallest distance to a singularity in units of the step size
   const auto min_distance = [&](T scale) {
      T result = 1;
      for (const int k : {-3, -2, -1, 1, 2, 3}) {
         const auto x = shifted(k * scale);
         for (const auto& p : pairs) {
            result =
               std::min(result, distance(x, p) / std::abs(step[p.moved]));
         }
      }
      return result;
   };

   // a moved mass can come close to another singularity: choose the step
   // size for which the points stay farthest away from all of them
   T scale = 1;
   T best = min_distance(scale);
   for (const T s : {T(0.7), T(0.8), T(0.9), T(1.1), T(1.2)}) {
      const T d = min_distance(s);
      if (d > best) {
         best = d;
         scale = s;
      }
   }

   const auto even = [&](int k) -> decltype(f(m)) {
      return f(shifted(k * scale)) + f(shifted(-k * scale));
   };

   return (15 * even(1) - 6 * even(2) + even(3)) / 20;
}

} // namespace flexiblesusy

#endif
