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

#ifndef TEST_VECTOR_DECAYS_H
#define TEST_VECTOR_DECAYS_H

/**
 * Helpers for the tests of the 1-loop decays of vectors
 * (test_<M>VectorDecays_FlexibleDecay.cpp): the amplitude of
 * Decay_amplitude_VVV for explicit polarization vectors, and the
 * violation of the Ward identity of a massless final-state vector.
 */

#include "decays/decay_amplitudes.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>

namespace flexiblesusy
{
namespace test_vector_decays
{

inline double rel_diff(std::complex<double> a, std::complex<double> b)
{
   const double scale = std::max(std::abs(a), std::abs(b));
   return scale == 0. ? 0. : std::abs(a - b) / scale;
}

// Minkowski four-vectors, metric (+,-,-,-)
using V4 = std::array<double, 4>;

inline double dot(const V4& a, const V4& b)
{
   return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3];
}

/// eps_{mu nu rho sigma} a^mu b^nu c^rho d^sigma with eps^{0123} = 1
inline double levi_civita(const V4& a, const V4& b, const V4& c, const V4& d)
{
   // lower the indices, then the determinant (eps_{0123} = -1)
   const V4 al{a[0], -a[1], -a[2], -a[3]};
   const V4 bl{b[0], -b[1], -b[2], -b[3]};
   const V4 cl{c[0], -c[1], -c[2], -c[3]};
   const V4 dl{d[0], -d[1], -d[2], -d[3]};
   const std::array<V4, 4> m{al, bl, cl, dl};
   double det = 0.;
   // Laplace expansion via permutations
   const int perms[24][4] = {
      {0, 1, 2, 3}, {0, 1, 3, 2}, {0, 2, 1, 3}, {0, 2, 3, 1}, {0, 3, 1, 2},
      {0, 3, 2, 1}, {1, 0, 2, 3}, {1, 0, 3, 2}, {1, 2, 0, 3}, {1, 2, 3, 0},
      {1, 3, 0, 2}, {1, 3, 2, 0}, {2, 0, 1, 3}, {2, 0, 3, 1}, {2, 1, 0, 3},
      {2, 1, 3, 0}, {2, 3, 0, 1}, {2, 3, 1, 0}, {3, 0, 1, 2}, {3, 0, 2, 1},
      {3, 1, 0, 2}, {3, 1, 2, 0}, {3, 2, 0, 1}, {3, 2, 1, 0}};
   const int signs[24] = {1, -1, -1, 1, 1, -1, -1, 1, 1, -1, -1, 1,
                          1, -1, -1, 1, 1, -1, -1, 1, 1, -1, -1, 1};
   for (int p = 0; p < 24; ++p) {
      double prod = signs[p];
      for (int r = 0; r < 4; ++r) {
         prod *= m[r][perms[p][r]];
      }
      det += prod;
   }
   return -det;
}

/// amplitude of Decay_amplitude_VVV for given polarization vectors
inline std::complex<double> vvv_amplitude(const Decay_amplitude_VVV& a,
                                          const V4& e, const V4& e1,
                                          const V4& e2, const V4& p1,
                                          const V4& p2)
{
   const double ee1 = dot(e, e1), ee2 = dot(e, e2), e1e2 = dot(e1, e2);
   const double ep1 = dot(e, p1), e1p2 = dot(e1, p2), e2p1 = dot(e2, p1);
   return a.form_factor * 2. * (ee1 * e2p1 - ee2 * e1p2 - e1e2 * ep1) +
          a.form_factor_g12 * ee1 * e2p1 + a.form_factor_g13 * ee2 * e1p2 +
          a.form_factor_g23 * e1e2 * ep1 +
          a.form_factor_ppp * ep1 * e1p2 * e2p1 +
          a.form_factor_eps_2 * levi_civita(e, e1, e2, p1) +
          a.form_factor_eps_3 * levi_civita(e, e1, e2, p2) +
          a.form_factor_eps_23 * levi_civita(e1, e2, p1, p2) * ep1 +
          a.form_factor_eps_13 * levi_civita(e, e2, p1, p2) * e1p2 +
          a.form_factor_eps_12 * levi_civita(e, e1, p1, p2) * e2p1;
}

/**
 * Relative violation of the Ward identity of a massless vector 1 in
 * V -> V_1 V_2: sum |M(e_1 -> p_1)|^2 / (|p_1|^2 sum |M|^2), summed over
 * the physical polarizations of the other two vectors.
 */
inline double vvv_ward_violation(const Decay_amplitude_VVV& a)
{
   const double M = a.m_decay;
   const double m2 = a.m_vector_2;
   const double k = 0.5 * (M * M - m2 * m2) / M;
   const double E2 = std::sqrt(k * k + m2 * m2);
   const V4 p1{k, 0., 0., k};
   const V4 p2{E2, 0., 0., -k};
   const std::array<V4, 3> eps{V4{0., 1., 0., 0.}, V4{0., 0., 1., 0.},
                               V4{0., 0., 0., 1.}};
   const std::array<V4, 2> eps1{V4{0., 1., 0., 0.}, V4{0., 0., 1., 0.}};
   const std::array<V4, 3> eps2{V4{0., 1., 0., 0.}, V4{0., 0., 1., 0.},
                                V4{k / m2, 0., 0., -E2 / m2}};

   double sum_ward = 0., sum = 0.;
   for (const auto& e : eps) {
      for (const auto& e2 : eps2) {
         sum_ward += std::norm(vvv_amplitude(a, e, p1, e2, p1, p2));
         for (const auto& e1 : eps1) {
            sum += std::norm(vvv_amplitude(a, e, e1, e2, p1, p2));
         }
      }
   }
   return std::sqrt(sum_ward / (k * k * sum));
}

} // namespace test_vector_decays
} // namespace flexiblesusy

#endif
