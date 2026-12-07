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

// The PMNS matrix of the SLHA output of UMSSM (Dirac neutrinos) is
// calculated from the DR-bar neutrino and charged-lepton mixing.  For
// neutrino Yukawa couplings built from a given PMNS matrix, the
// output must give it back in the PDG convention, whatever the signs
// of the lepton fields and the basis of the right-handed neutrinos.
// (The Yukawa couplings of UMSSM are real, so the PMNS matrix is real.)

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_UMSSM_pmns

#include <boost/test/unit_test.hpp>

#include "UMSSM_mass_eigenstates.hpp"
#include "UMSSM_model_slha.hpp"
#include "pmns.hpp"

#include <Eigen/Core>
#include <Eigen/Geometry>

#include <cmath>
#include <complex>

using namespace flexiblesusy;

namespace
{

using Mat3 = Eigen::Matrix<double, 3, 3>;
using CMat3 = Eigen::Matrix<std::complex<double>, 3, 3>;

/// diagonal matrix of signs
Mat3 signs(double s1, double s2, double s3)
{
   return Eigen::Vector3d(s1, s2, s3).asDiagonal();
}

/// rotation by the angle a around the given axis
Mat3 rotation(double a, const Eigen::Vector3d& axis)
{
   return Eigen::AngleAxisd(a, axis.normalized()).toRotationMatrix();
}

/// PMNS matrix in PDG convention with delta = 0 (real)
Mat3 make_pmns()
{
   PMNS_parameters pars;
   pars.theta_12 = 0.5764;
   pars.theta_13 = 0.1472;
   pars.theta_23 = 0.7101;
   return pars.get_real_pmns();
}

/// largest absolute difference of the elements
double max_diff(const CMat3& a, const CMat3& b)
{
   return (a - b).cwiseAbs().maxCoeff();
}

/// calculates the PMNS matrix of the SLHA output for Yukawa couplings
/// built from the given PMNS matrix, rotated by the given orthogonal
/// matrices of the left-handed leptons (rl), right-handed charged
/// leptons (re) and right-handed neutrinos (rv)
CMat3 calculate_slha_pmns(const Mat3& pmns, const Mat3& rl, const Mat3& re,
                          const Mat3& rv)
{
   const double vu = 240.;
   const double vd = 24.;

   // neutrino masses (normal ordering) and charged-lepton Yukawas
   const Eigen::Vector3d mv(1.0e-11, 1.5e-11, 5.0e-11);
   const Eigen::Vector3d ye(2.9e-6, 6.0e-4, 1.0e-2);

   // Y = ZR^T diag ZL: mass matrix vu/sqrt(2) Yv = ZVL^T diag(mv) ZVR
   // with ZVL = pmns^T rl, so that ZEL ZVL^T = pmns for ZEL = rl
   const Mat3 Yv =
      std::sqrt(2.) / vu * rl.transpose() * pmns * mv.asDiagonal() * rv;
   const Mat3 Ye = re * ye.asDiagonal() * rl;

   UMSSM_mass_eigenstates model;
   model.set_scale(91.1876);
   model.set_vu(vu);
   model.set_vd(vd);
   model.set_Yv(Yv);
   model.set_Ye(Ye);
   model.calculate_DRbar_masses();

   const bool convert_masses_to_slha = false;
   const UMSSM_slha slha(model, convert_masses_to_slha);

   return slha.get_pmns_matrix();
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_pmns_lepton_basis)
{
   const Mat3 one = Mat3::Identity();
   const CMat3 expected = make_pmns().cast<std::complex<double>>();
   const CMat3 pmns = calculate_slha_pmns(make_pmns(), one, one, one);

   BOOST_CHECK_LT(max_diff(pmns, expected), 1e-12);
}

BOOST_AUTO_TEST_CASE(test_pmns_rotated_basis)
{
   const CMat3 expected = make_pmns().cast<std::complex<double>>();

   // flip signs of the PMNS columns: these are not physical for Dirac
   // neutrinos, nor are the signs of the charged leptons
   const Mat3 pmns_input = make_pmns() * signs(-1., 1., -1.);

   const CMat3 pmns =
      calculate_slha_pmns(pmns_input, signs(1., -1., -1.), signs(-1., -1., 1.),
                          rotation(0.7, Eigen::Vector3d(1., 2., -0.5)));

   BOOST_CHECK_LT(max_diff(pmns, expected), 1e-12);
   BOOST_CHECK_LT(max_diff(pmns * pmns.adjoint(), CMat3::Identity()), 1e-12);
}
