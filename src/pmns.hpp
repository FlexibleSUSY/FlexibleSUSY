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

#ifndef PMNS_H
#define PMNS_H

#include <complex>
#include <Eigen/Core>

namespace flexiblesusy {

struct PMNS_parameters {
   void reset_to_diagonal();
   void reset_to_observation();

   Eigen::Matrix<double,3,3> get_real_pmns() const;
   Eigen::Matrix<std::complex<double>,3,3> get_complex_pmns() const;

   static void to_pdg_convention(Eigen::Matrix<double,3,3>&,
                                 Eigen::Matrix<double,3,3>&,
                                 Eigen::Matrix<double,3,3>&,
                                 Eigen::Matrix<double,3,3>&);
   static void to_pdg_convention(Eigen::Matrix<double,3,3>&,
                                 Eigen::Matrix<double,3,3>&,
                                 Eigen::Matrix<double,3,3>&);
   static void to_pdg_convention(Eigen::Matrix<std::complex<double>,3,3>&,
                                 Eigen::Matrix<std::complex<double>,3,3>&,
                                 Eigen::Matrix<std::complex<double>,3,3>&,
                                 Eigen::Matrix<std::complex<double>,3,3>&);
   static void to_pdg_convention(Eigen::Matrix<std::complex<double>,3,3>&,
                                 Eigen::Matrix<std::complex<double>,3,3>&,
                                 Eigen::Matrix<std::complex<double>,3,3>&);
   /// removes the Majorana phases from a PMNS matrix in PDG convention by
   /// rephasing the neutrinos (Vv -> P Vv), allowed for Dirac neutrinos
   static void
   remove_majorana_phases(Eigen::Matrix<std::complex<double>, 3, 3>& pmns,
                          Eigen::Matrix<std::complex<double>, 3, 3>& Vv);
   /// flips the signs of Majorana neutrinos (Vv -> S Vv), so that the
   /// Majorana phases of a PMNS matrix in PDG convention are in (-pi, pi]
   static void
   restrict_majorana_phases(Eigen::Matrix<std::complex<double>, 3, 3>& pmns,
                            Eigen::Matrix<std::complex<double>, 3, 3>& Vv);

   double theta_12{0.}, theta_13{0.}, theta_23{0.},
      delta{0.}, alpha_1{0.}, alpha_2{0.};
};

} // namespace flexiblesusy

#endif
