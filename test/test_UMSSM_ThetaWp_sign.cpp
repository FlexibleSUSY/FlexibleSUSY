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

// Checks that the Z-Z' mixing angle ThetaWp has the right sign: the
// vertices are written with the photon-Z-Z' mixing matrix of SARAH's
// parametrization, built from ThetaW and ThetaWp, which must
// diagonalize the neutral gauge boson mass matrix for both signs of
// the Z0-B' mixing.

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_UMSSM_ThetaWp_sign

#include <boost/test/unit_test.hpp>

#include "UMSSM_input_parameters.hpp"
#include "UMSSM_mass_eigenstates.hpp"

#include <Eigen/Core>

#include <cmath>

using namespace flexiblesusy;

namespace
{

/// photon-Z-Z' mixing matrix in SARAH's parametrization,
/// (B, W3, B') = ZZ (photon, Z, Z')
Eigen::Matrix3d mixing_from_angles(double tw, double twp)
{
   const double cw = std::cos(tw), sw = std::sin(tw);
   const double cp = std::cos(twp), sp = std::sin(twp);
   Eigen::Matrix3d zz;
   // clang-format off
   zz << cw, -sw * cp,  sw * sp,
         sw,  cw * cp, -cw * sp,
         0.,       sp,       cp;
   // clang-format on
   return zz;
}

UMSSM_mass_eigenstates make_model(double tan_beta)
{
   // U(1)' charges of model_files/UMSSM/LesHouches.in.UMSSM
   UMSSM_input_parameters input;
   input.Qq = 1. / std::sqrt(40.);
   input.Ql = 2. / std::sqrt(40.);
   input.QHd = -3. / std::sqrt(40.);
   input.QHu = -2. / std::sqrt(40.);
   input.Qd = 2. / std::sqrt(40.);
   input.Qu = 1. / std::sqrt(40.);
   input.Qe = 1. / std::sqrt(40.);
   input.Qs = 5. / std::sqrt(40.);
   input.Qv = 0.;

   UMSSM_mass_eigenstates model(input);

   const double v = 246.;
   const double beta = std::atan(tan_beta);

   model.set_g1(0.46);
   model.set_g2(0.65);
   model.set_gp(0.46);
   model.set_vd(v * std::cos(beta));
   model.set_vu(v * std::sin(beta));
   model.set_vS(3000.);

   model.calculate_MVPVZVZp();

   return model;
}

/// Z0-B' element of the mass matrix, with Z0 the Z without mixing
double z0_bp_element(const UMSSM_mass_eigenstates& model)
{
   const double tw = model.ThetaW();
   const Eigen::Vector3d z0(-std::sin(tw), std::cos(tw), 0.);
   const Eigen::Vector3d bp(0., 0., 1.);
   return z0.dot(model.get_mass_matrix_VPVZVZp() * bp);
}

void check_diagonal(const UMSSM_mass_eigenstates& model)
{
   const Eigen::Matrix3d zz =
      mixing_from_angles(model.ThetaW(), model.ThetaWp());
   const Eigen::Matrix3d mass_matrix = model.get_mass_matrix_VPVZVZp();
   const Eigen::Matrix3d diag = zz.transpose() * mass_matrix * zz;
   const double scale = mass_matrix.cwiseAbs().maxCoeff();

   for (int i = 0; i < 3; i++) {
      for (int k = 0; k < 3; k++) {
         if (i != k) {
            BOOST_CHECK_SMALL(diag(i, k) / scale, 1e-12);
         }
      }
   }

   BOOST_CHECK_CLOSE_FRACTION(std::sqrt(std::abs(diag(1, 1))), model.get_MVZ(),
                              1e-10);
   BOOST_CHECK_CLOSE_FRACTION(std::sqrt(std::abs(diag(2, 2))), model.get_MVZp(),
                              1e-10);
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_ThetaWp_sign_and_diagonalization)
{
   // for these charges the Z0-B' element changes sign between
   // tan(beta) = 1 and tan(beta) = 10
   for (const double tan_beta : {1., 10.}) {
      const auto model = make_model(tan_beta);
      const double element = z0_bp_element(model);
      BOOST_TEST_MESSAGE("tan(beta) = " << tan_beta
                                        << ", ThetaWp = " << model.ThetaWp()
                                        << ", Z0-B' element = " << element);

      BOOST_REQUIRE(std::abs(model.ThetaWp()) > 1e-6);
      // theta' has the sign of minus the Z0-B' element for M_Z' > M_Z
      BOOST_CHECK(model.ThetaWp() * element < 0.);

      check_diagonal(model);
   }

   // both signs are tested
   BOOST_CHECK(make_model(1.).ThetaWp() * make_model(10.).ThetaWp() < 0.);
}
