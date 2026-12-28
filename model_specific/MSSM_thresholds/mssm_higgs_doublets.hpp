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

#ifndef MSSM_HIGGS_DOUBLETS_H
#define MSSM_HIGGS_DOUBLETS_H

#include <Eigen/Core>
#include <cmath>

namespace flexiblesusy
{
namespace mssm_higgs_doublets
{

/**
 * Masses and mixing angle of the neutral Higgs bosons of the MSSM, with
 *
 *    h = -sin(alpha) phi_d + cos(alpha) phi_u ,
 *    H =  cos(alpha) phi_d + sin(alpha) phi_u .
 *
 * alpha is between -pi/2 and pi/2 (negative in the MSSM).
 */
struct Parameters {
   double mh{};    ///< light CP-even Higgs mass
   double mH{};    ///< heavy CP-even Higgs mass
   double alpha{}; ///< CP-even Higgs mixing angle
   double mA{};    ///< CP-odd Higgs mass
};

/**
 * Calculates the MSSM Higgs parameters from the masses and mixing
 * matrices of the neutral Higgs bosons in the MSSM or in a model with
 * additional singlets, such as the NMSSM.
 *
 * The first two gauge eigenstates must be the ones of the doublets H_d
 * and H_u.  The mixing of the doublets with the singlets is neglected,
 * i.e. the 2x2 doublet block of the mass matrix is diagonalized.  The
 * result therefore doesn't depend on the positions of the singlet-like
 * states in the mass spectrum.  In the MSSM it is exact.
 *
 * @param mhh CP-even Higgs masses
 * @param zh CP-even Higgs mixing matrix (rows: mass eigenstates)
 * @param mah CP-odd Higgs masses, including the Goldstone boson
 * @param za CP-odd Higgs mixing matrix (rows: mass eigenstates)
 * @param tan_beta vu/vd
 */
template <int N>
Parameters calculate_parameters(const Eigen::Array<double, N, 1>& mhh,
                                const Eigen::Matrix<double, N, N>& zh,
                                const Eigen::Array<double, N, 1>& mah,
                                const Eigen::Matrix<double, N, N>& za,
                                double tan_beta)
{
   static_assert(N >= 2, "two Higgs doublets are needed");

   // doublet block of the CP-even mass matrix
   const auto zh_d = zh.col(0).array();
   const auto zh_u = zh.col(1).array();
   const double m2_dd = (mhh.square() * zh_d.square()).sum();
   const double m2_uu = (mhh.square() * zh_u.square()).sum();
   const double m2_du = (mhh.square() * zh_d * zh_u).sum();

   const double mean = 0.5 * (m2_dd + m2_uu);
   const double half_splitting = std::hypot(0.5 * (m2_dd - m2_uu), m2_du);

   Parameters pars;
   pars.mh = std::sqrt(std::abs(mean - half_splitting));
   pars.mH = std::sqrt(mean + half_splitting);
   pars.alpha = 0.5 * std::atan2(2 * m2_du, m2_dd - m2_uu);

   // A = sin(beta) sigma_d + cos(beta) sigma_u is orthogonal to the
   // Goldstone boson, so its mass doesn't depend on the gauge fixing
   const double cos_beta = 1 / std::hypot(1., tan_beta);
   const double sin_beta = tan_beta * cos_beta;
   pars.mA =
      std::sqrt((mah.square() *
                 (sin_beta * za.col(0) + cos_beta * za.col(1)).array().square())
                   .sum());

   return pars;
}

} // namespace mssm_higgs_doublets
} // namespace flexiblesusy

#endif
