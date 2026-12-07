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

#ifndef LOOP_LIBRARY_ZERO_MOMENTUM_H
#define LOOP_LIBRARY_ZERO_MOMENTUM_H

#include "loop_library_interface.hpp"

#include <complex>

namespace flexiblesusy
{
namespace looplibrary
{

/**
 * Calculates all coefficients of the 3-point function (C0, C_i, C00, C_ij)
 * in closed form if all external momenta vanish and all squared masses are
 * real and non-negative.  The coefficients are divided differences of
 * x^p log(x) over the squared masses.  Massless propagators make C0, C_i
 * and C_ij IR divergent if two or more of them occur; these divergences
 * are regularized dimensionally with the IR and UV scales equal to the
 * renormalization scale Q (scaleless integrals vanish), as COLLIER does.
 *
 * @param scl2 squared renormalization scale Q^2
 * @param delta_uv UV divergence Delta of the loop library (enters C00)
 *
 * @return whether c has been filled (false: the arguments are outside of
 * the above region and c is unchanged)
 */
bool zero_momentum_C(Ccoeff_t& c, std::complex<double> p10,
                     std::complex<double> p21, std::complex<double> p20,
                     std::complex<double> m02, std::complex<double> m12,
                     std::complex<double> m22, double scl2,
                     double delta_uv) noexcept;

/**
 * Calculates all coefficients of the 4-point function (D0, D_i, D00, D_ij)
 * in closed form if all external momenta vanish and all squared masses are
 * real and non-negative.  Then the coefficients are divided differences of
 * x^p log(x) over the squared masses, which is much faster than a tensor
 * reduction (COLLIER uses an expansion in the vanishing Gram determinant,
 * LoopTools a numerical one) and exact.  IR divergences from massless
 * propagators are regularized as in zero_momentum_C().
 *
 * @param scl2 squared renormalization scale Q^2
 *
 * @return whether d has been filled (false: the arguments are outside of
 * the above region and d is unchanged)
 */
bool zero_momentum_D(Dcoeff_t& d, std::complex<double> p10,
                     std::complex<double> p21, std::complex<double> p32,
                     std::complex<double> p30, std::complex<double> p20,
                     std::complex<double> p31, std::complex<double> m02,
                     std::complex<double> m12, std::complex<double> m22,
                     std::complex<double> m32, double scl2) noexcept;

} // namespace looplibrary
} // namespace flexiblesusy

#endif
