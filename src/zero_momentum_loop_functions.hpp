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

#ifndef ZERO_MOMENTUM_LOOP_FUNCTIONS_H
#define ZERO_MOMENTUM_LOOP_FUNCTIONS_H

/**
 * @file zero_momentum_loop_functions.hpp
 * @brief 1-loop functions at zero external momentum for signed
 * squared masses
 *
 * The functions take squared masses x, y, which may be negative
 * (tachyonic tree-level masses in the gaugeless limit), and the
 * squared renormalization scale q2.  For negative arguments they
 * return the real part of the analytic continuation, i.e.
 * log(x/q2) -> log(|x|/q2), as SARAH/SPheno do in the 2-loop Higgs
 * mass routines (J0, BB in 2LPoleFunctions.f90).  At zero momentum
 * all functions are linear in the logarithms, so this is the real
 * part of the continued function.
 *
 * Conventions (MS-bar/DR-bar, divergences dropped) are those of the
 * functions A0, B0, B1, B00, B22, F0, G0, H0 of the generated model
 * classes at p^2 = 0, i.e. B1 and B00 in the LoopTools convention.
 *
 * Near-degenerate arguments are treated with series expansions, so
 * the functions are smooth (to machine precision) in the arguments,
 * which is needed for their numerical differentiation.  As in
 * SARAH/SPheno (BB with NewGBC), IR divergent functions, which occur
 * only when both arguments vanish, are set to zero.
 */

namespace flexiblesusy {
namespace zero_momentum_loop_functions {

/// A0(x) = x (1 - log(|x|/q2))
double A0(double x, double q2) noexcept;
/// B0(0, x, y)
double B0(double x, double y, double q2) noexcept;
/// dB0(p^2, x, y)/dp^2 at p^2 = 0
double DB0(double x, double y) noexcept;
/// B1(0, x, y) (LoopTools convention)
double B1(double x, double y, double q2) noexcept;
/// B00(0, x, y) (LoopTools convention)
double B00(double x, double y, double q2) noexcept;
/// B22(0, x, y) = B00(0, x, y) - A0(x)/4 - A0(y)/4
double B22(double x, double y, double q2) noexcept;
/// F0(0, x, y) = A0(x) - 2 A0(y) - (2 x - y) B0(0, x, y)
double F0(double x, double y, double q2) noexcept;
/// G0(0, x, y) = -(x + y) B0(0, x, y) - A0(x) - A0(y)
double G0(double x, double y, double q2) noexcept;
/// H0(0, x, y) = 4 B00(0, x, y) + G0(0, x, y)
double H0(double x, double y, double q2) noexcept;
/// C0(0,0,0; x, y, z) = (B0(0, x, y) - B0(0, y, z))/(x - z), symmetric
/// in its arguments, the divided difference of B0 in one mass; used
/// for the mass insertions of the symbolic 2-loop shifts
double C0(double x, double y, double z, double q2) noexcept;

} // namespace zero_momentum_loop_functions
} // namespace flexiblesusy

#endif
