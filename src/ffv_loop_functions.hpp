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

#ifndef FFV_LOOP_FUNCTIONS_H
#define FFV_LOOP_FUNCTIONS_H

namespace flexiblesusy {
namespace ffv_loop_functions {
namespace one_loop {

double FA(double);
double FB(double);
double FC(double);
double FD(double);
double FE(double);
double FF(double);
double FH(double);
double FI(double);
double FJ(double);
double FK(double);
double FL(double);
double FM(double);
double FN(double, double);

/**
 * FA(mF2/mS2)/mS2, ..., FF(mF2/mS2)/mS2: the loop functions of the
 * FFV form factors times the scalar mass factor of the diagram, also
 * for a massless scalar (mS2 -> 0), where FB, ..., FF have a finite
 * limit.  FA (photon emitted from the scalar) diverges like
 * log(mF2/mS2) for mS2 -> 0.
 *
 * @param mF2 squared mass of the fermion in the loop
 * @param mS2 squared mass of the scalar in the loop
 */
double FA_over_mS2(double mF2, double mS2);
double FB_over_mS2(double mF2, double mS2);
double FC_over_mS2(double mF2, double mS2);
double FD_over_mS2(double mF2, double mS2);
double FE_over_mS2(double mF2, double mS2);
double FF_over_mS2(double mF2, double mS2);

/**
 * mF FF(mF2/mS2)/mS2, the dipole term of the FFS diagram with the
 * chirality flip on the loop fermion.  FF diverges like
 * -3 log(mF2/mS2) for mF -> 0, but the product vanishes there.
 *
 * @param mF mass of the fermion in the loop
 * @param mS2 squared mass of the scalar in the loop
 */
double mF_FF_over_mS2(double mF, double mS2);

} // namespace one_loop
} // namespace ffv_loop_functions
} // namespace flexiblesusy

#endif
