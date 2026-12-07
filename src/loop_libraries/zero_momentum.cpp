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

#include "zero_momentum.hpp"

#include "divided_difference.hpp"
#include "loop_library_interface.hpp"

#include <array>
#include <cmath>
#include <complex>
#include <cstddef>

namespace flexiblesusy
{
namespace looplibrary
{

namespace
{

/// squared masses below this value (m < 1e-11 GeV) are treated as massless
constexpr double zero_mass2 = 1e-22;

/// x^p log(x) over the squared masses a and the extra nodes
template <std::size_t M, std::size_t N>
double dd(Log_kernel k, const std::array<double, M>& a,
          const std::array<double, N>& extra, double log_q2) noexcept
{
   std::array<double, M + N> x{};
   for (std::size_t i = 0; i < M; i++) {
      x[i] = a[i];
   }
   for (std::size_t i = 0; i < N; i++) {
      x[M + i] = extra[i];
   }
   return divided_difference_dimreg(k, x, log_q2);
}

/**
 * Squared masses as real numbers, those below zero_mass2 set to zero.
 *
 * @return whether all masses are real and non-negative
 */
template <std::size_t M>
bool real_masses(std::array<double, M>& a,
                 const std::array<std::complex<double>, M>& m2) noexcept
{
   for (std::size_t i = 0; i < M; i++) {
      if (m2[i].imag() != 0. || !(m2[i].real() >= 0.)) {
         return false;
      }
      a[i] = m2[i].real() < zero_mass2 ? 0. : m2[i].real();
   }
   return true;
}

} // anonymous namespace

/**
 * With vanishing momenta the Feynman parametrization gives
 * \f$C_{0} = -\int dx\, \Delta^{-1}\f$, \f$C_{i} = \int dx\, x_i
 * \Delta^{-1}\f$, \f$C_{ij} = -\int dx\, x_i x_j \Delta^{-1}\f$ and
 * \f$C_{00} = \frac{1}{4}(\Delta_\text{UV} + \frac{3}{2}) - \frac{1}{2}
 * \int dx\, \log(\Delta/Q^2)\f$, integrated over the simplex (of area 1/2),
 * with \f$\Delta = \sum_k x_k m_k^2\f$.  By the Hermite-Genocchi formula
 * (see zero_momentum_D()):
 * \f{align*}{
 * C_0 &= -f_1[m_0^2, m_1^2, m_2^2], &
 * C_{00} &= \tfrac{1}{4}(\Delta_\text{UV} + \tfrac{3}{2} + \log Q^2
 *   - f_2[m_0^2, m_1^2, m_2^2]), \\
 * C_i &= \tfrac{1}{2} f_2[m_0^2, m_1^2, m_2^2, m_i^2], &
 * C_{ij} &= -\tfrac{1}{6} (1 + \delta_{ij}) f_3[m_0^2, m_1^2, m_2^2,
 *   m_i^2, m_j^2]
 * \f}
 * with \f$f_p(x) = x^p \log x\f$.  The scaleless C00 with three massless
 * propagators vanishes (\f$\Delta_\text{IR} = \Delta_\text{UV}\f$).
 */
bool zero_momentum_C(Ccoeff_t& c, std::complex<double> p10,
                     std::complex<double> p21, std::complex<double> p20,
                     std::complex<double> m02, std::complex<double> m12,
                     std::complex<double> m22, double scl2,
                     double delta_uv) noexcept
{
   constexpr std::complex<double> zero{0., 0.};

   if (p10 != zero || p21 != zero || p20 != zero || !(scl2 > 0.)) {
      return false;
   }

   std::array<double, 3> a{};
   if (!real_masses(a, std::array<std::complex<double>, 3>{m02, m12, m22})) {
      return false;
   }

   const double log_q2 = std::log(scl2);
   const std::array<double, 0> none{};

   const auto ci = [&a, log_q2](std::size_t i) {
      return 0.5 *
             dd(Log_kernel::x2_log_x, a, std::array<double, 1>{a[i]}, log_q2);
   };

   const auto cij = [&a, log_q2](std::size_t i, std::size_t j) {
      const double sym = i == j ? 2. : 1.;
      return -sym / 6. *
             dd(Log_kernel::x3_log_x, a, std::array<double, 2>{a[i], a[j]},
                log_q2);
   };

   c[Ccoeffs::c0] = -dd(Log_kernel::x_log_x, a, none, log_q2);
   c[Ccoeffs::c1] = ci(1);
   c[Ccoeffs::c2] = ci(2);
   // C00(0, 0, 0) is scaleless, (Delta_UV - Delta_IR)/4 = 0, as in COLLIER
   const bool scaleless = a[0] == 0. && a[1] == 0. && a[2] == 0.;
   c[Ccoeffs::c00] = scaleless
                        ? 0.
                        : 0.25 * (delta_uv + 1.5 + log_q2 -
                                  dd(Log_kernel::x2_log_x, a, none, log_q2));
   c[Ccoeffs::c11] = cij(1, 1);
   c[Ccoeffs::c12] = cij(1, 2);
   c[Ccoeffs::c22] = cij(2, 2);

   return true;
}

/**
 * With vanishing momenta the Feynman parametrization gives
 * \f$D_{0} = \int dx\, \Delta^{-2}\f$, \f$D_{i} = -\int dx\, x_i
 * \Delta^{-2}\f$,
 * \f$D_{00} = -\frac{1}{2} \int dx\, \Delta^{-1}\f$ and
 * \f$D_{ij} = \int dx\, x_i x_j \Delta^{-2}\f$ with \f$\Delta = \sum_k x_k
 * m_k^2\f$, integrated over the simplex \f$\sum_k x_k = 1\f$.  By the
 * Hermite-Genocchi formula, \f$\int dx\, g'''(\Delta) = g[m_0^2, \ldots,
 * m_3^2]\f$, and each factor \f$x_i\f$ is a derivative with respect to
 * \f$m_i^2\f$, which repeats the node \f$m_i^2\f$:
 * \f{align*}{
 * D_0 &= -f_1[m_0^2, m_1^2, m_2^2, m_3^2], &
 * D_{00} &= -\tfrac{1}{4} f_2[m_0^2, m_1^2, m_2^2, m_3^2], \\
 * D_i &= \tfrac{1}{2} f_2[m_0^2, \ldots, m_3^2, m_i^2], &
 * D_{ij} &= -\tfrac{1}{6} (1 + \delta_{ij}) f_3[m_0^2, \ldots, m_3^2, m_i^2,
 * m_j^2]
 * \f}
 * with \f$f_p(x) = x^p \log x\f$.  With massive propagators all of them
 * are finite and don't depend on the renormalization scale.
 */
bool zero_momentum_D(Dcoeff_t& d, std::complex<double> p10,
                     std::complex<double> p21, std::complex<double> p32,
                     std::complex<double> p30, std::complex<double> p20,
                     std::complex<double> p31, std::complex<double> m02,
                     std::complex<double> m12, std::complex<double> m22,
                     std::complex<double> m32, double scl2) noexcept
{
   constexpr std::complex<double> zero{0., 0.};

   if (p10 != zero || p21 != zero || p32 != zero || p30 != zero ||
       p20 != zero || p31 != zero || !(scl2 > 0.)) {
      return false;
   }

   std::array<double, 4> a{};
   if (!real_masses(a,
                    std::array<std::complex<double>, 4>{m02, m12, m22, m32})) {
      return false;
   }

   const double log_q2 = std::log(scl2);
   const std::array<double, 0> none{};

   const auto di = [&a, log_q2](std::size_t i) {
      return 0.5 *
             dd(Log_kernel::x2_log_x, a, std::array<double, 1>{a[i]}, log_q2);
   };

   const auto dij = [&a, log_q2](std::size_t i, std::size_t j) {
      const double sym = i == j ? 2. : 1.;
      return -sym / 6. *
             dd(Log_kernel::x3_log_x, a, std::array<double, 2>{a[i], a[j]},
                log_q2);
   };

   d[Dcoeffs::d0] = -dd(Log_kernel::x_log_x, a, none, log_q2);
   d[Dcoeffs::d1] = di(1);
   d[Dcoeffs::d2] = di(2);
   d[Dcoeffs::d3] = di(3);
   d[Dcoeffs::d00] = -0.25 * dd(Log_kernel::x2_log_x, a, none, log_q2);
   d[Dcoeffs::d11] = dij(1, 1);
   d[Dcoeffs::d12] = dij(1, 2);
   d[Dcoeffs::d13] = dij(1, 3);
   d[Dcoeffs::d22] = dij(2, 2);
   d[Dcoeffs::d23] = dij(2, 3);
   d[Dcoeffs::d33] = dij(3, 3);

   return true;
}

} // namespace looplibrary
} // namespace flexiblesusy
