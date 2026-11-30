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

#ifndef CKM_H
#define CKM_H

#include <complex>
#include <Eigen/Core>

namespace flexiblesusy {

struct CKM_parameters {
   void reset_to_diagonal();
   void reset_to_observation();

   void set_from_wolfenstein(double, double, double, double);
   void get_wolfenstein(double&, double&, double&, double&) const;

   Eigen::Matrix<double,3,3> get_real_ckm() const;
   Eigen::Matrix<std::complex<double>,3,3> get_complex_ckm() const;

   static void to_pdg_convention(Eigen::Matrix<double,3,3>&,
                                 Eigen::Matrix<double,3,3>&,
                                 Eigen::Matrix<double,3,3>&,
                                 Eigen::Matrix<double,3,3>&,
                                 Eigen::Matrix<double,3,3>&);
   static void to_pdg_convention(Eigen::Matrix<double,3,3>&,
                                 Eigen::Matrix<double,3,3>&,
                                 Eigen::Matrix<double,3,3>&,
                                 Eigen::Matrix<double,3,3>&);
   static void to_pdg_convention(Eigen::Matrix<std::complex<double>,3,3>&,
                                 Eigen::Matrix<std::complex<double>,3,3>&,
                                 Eigen::Matrix<std::complex<double>,3,3>&,
                                 Eigen::Matrix<std::complex<double>,3,3>&,
                                 Eigen::Matrix<std::complex<double>,3,3>&);
   static void to_pdg_convention(Eigen::Matrix<std::complex<double>,3,3>&,
                                 Eigen::Matrix<std::complex<double>,3,3>&,
                                 Eigen::Matrix<std::complex<double>,3,3>&,
                                 Eigen::Matrix<std::complex<double>,3,3>&);

   /**
    * Calculates the quark rotations of the super-CKM basis (SLHA2) from
    * the Yukawa couplings, as the SLHA output does: singular value
    * decompositions Yu = ZUR^T diag(yu) ZUL and Yd = ZDR^T diag(yd) ZDL
    * (fs_svd), with the quark phases chosen such that the CKM matrix
    * ZUL ZDL^dagger is in PDG convention.  Soft-breaking parameters
    * given in the super-CKM basis are then e.g. mq2 = ZDL^dagger
    * mq2_SCKM ZDL and TYd = ZDR^T TYd_SCKM ZDL.
    */
   static void calculate_super_ckm_rotations(
      const Eigen::Matrix<std::complex<double>, 3, 3>& Yu,
      const Eigen::Matrix<std::complex<double>, 3, 3>& Yd,
      Eigen::Matrix<std::complex<double>, 3, 3>& ZUL,
      Eigen::Matrix<std::complex<double>, 3, 3>& ZDL,
      Eigen::Matrix<std::complex<double>, 3, 3>& ZUR,
      Eigen::Matrix<std::complex<double>, 3, 3>& ZDR);

   double theta_12{0.}, theta_13{0.}, theta_23{0.}, delta{0.};
};

} // namespace flexiblesusy

#endif
