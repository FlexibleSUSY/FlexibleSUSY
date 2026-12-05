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

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_CMSSM_symmetric_beta

#include <boost/test/unit_test.hpp>

#include "CMSSM_soft_parameters.hpp"

#include <Eigen/Core>

#include <string>

using namespace flexiblesusy;

namespace
{

/// a real 3x3 matrix without any symmetry
Eigen::Matrix3d make_matrix(double scale, double offset)
{
   Eigen::Matrix3d m;

   for (int i = 0; i < 3; ++i) {
      for (int k = 0; k < 3; ++k) {
         m(i, k) = scale * (offset + i + 0.3 * k) / (1. + 2 * (i + k));
      }
   }

   return m;
}

Eigen::Matrix3d make_symmetric_matrix(double offset)
{
   const Eigen::Matrix3d a = make_matrix(1., offset);
   return a * a.transpose();
}

/// checks that m is exactly symmetric
void check_exactly_symmetric(const Eigen::Matrix3d& m, const std::string& name)
{
   BOOST_TEST_MESSAGE("checking " << name);

   for (int i = 0; i < 3; ++i) {
      for (int k = i + 1; k < 3; ++k) {
         BOOST_CHECK_EQUAL(m(i, k), m(k, i));
      }
   }
}

} // anonymous namespace

/// The beta functions of the real soft scalar masses must be exactly
/// symmetric, as those of complex soft scalar masses are exactly
/// hermitian (see test_CMSSMCPV_hermitian_beta).
BOOST_AUTO_TEST_CASE(test_CMSSM_soft_mass_beta_functions_symmetric)
{
   CMSSM_soft_parameters p;
   p.set_scale(1000.);
   p.set_g1(0.47);
   p.set_g2(0.63);
   p.set_g3(1.05);
   p.set_vd(24.);
   p.set_vu(243.);
   p.set_Mu(500.);
   p.set_Yu(make_matrix(0.9, 1.1));
   p.set_Yd(make_matrix(0.2, 1.4));
   p.set_Ye(make_matrix(0.1, 1.7));
   p.set_TYu(make_matrix(800., 1.2));
   p.set_TYd(make_matrix(200., 1.5));
   p.set_TYe(make_matrix(100., 1.9));
   p.set_BMu(1e5);
   p.set_mq2(1e6 * make_symmetric_matrix(1.3));
   p.set_ml2(4e5 * make_symmetric_matrix(1.6));
   p.set_mHd2(1e6);
   p.set_mHu2(-1e6);
   p.set_md2(9e5 * make_symmetric_matrix(1.8));
   p.set_mu2(8e5 * make_symmetric_matrix(2.1));
   p.set_me2(3e5 * make_symmetric_matrix(2.3));
   p.set_MassB(300.);
   p.set_MassWB(600.);
   p.set_MassG(1800.);

   for (int loops = 1; loops <= 3; ++loops) {
      p.set_loops(loops);
      const CMSSM_soft_parameters beta = p.calc_beta();

      check_exactly_symmetric(beta.get_mq2(), "beta_mq2");
      check_exactly_symmetric(beta.get_ml2(), "beta_ml2");
      check_exactly_symmetric(beta.get_md2(), "beta_md2");
      check_exactly_symmetric(beta.get_mu2(), "beta_mu2");
      check_exactly_symmetric(beta.get_me2(), "beta_me2");
   }
}
