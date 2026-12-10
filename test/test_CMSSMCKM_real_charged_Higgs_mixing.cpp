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

// SARAH's MSSM declares the charged Higgs mixing matrix ZP real and
// writes the vertices without its complex conjugate.  Checks that
// FlexibleSUSY stores ZP (and its pole-mass counterpart) as a real
// matrix in CMSSMCKM, although the model has complex parameters (the
// Yukawa couplings with the CKM phase), and that ZP diagonalizes the
// real part of the charged Higgs mass matrix.

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_CMSSMCKM_real_charged_Higgs_mixing

#include <boost/test/unit_test.hpp>

#include "CMSSMCKM_info.hpp"
#include "CMSSMCKM_input_parameters.hpp"
#include "CMSSMCKM_mass_eigenstates.hpp"
#include "CMSSMCKM_physical.hpp"
#include "CMSSMCKM_two_scale_spectrum_generator.hpp"
#include "ckm.hpp"
#include "lowe.h"
#include "spectrum_generator_settings.hpp"

#include <Eigen/Core>
#include <cmath>
#include <complex>
#include <type_traits>
#include <utility>

using namespace flexiblesusy;

namespace
{

using Mat2 = Eigen::Matrix<double, 2, 2>;
using Mat3 = Eigen::Matrix<double, 3, 3>;

auto calculate_spectrum()
{
   CMSSMCKM_input_parameters input;
   input.TanBeta = 10.;
   input.SignMu = 1;
   input.mHd2IN = 2.e6;
   input.mHu2IN = 1.e6;
   input.MassBInput = 1000.;
   input.MassWBInput = 1000.;
   input.MassGInput = 2000.;

   // flavour-violating soft parameters, so that the complex Yukawa
   // couplings enter the charged Higgs self-energy
   Mat3 m2;
   m2 << 4.0e6, 8.0e5, -3.0e5, 8.0e5, 3.0e6, 6.0e5, -3.0e5, 6.0e5, 2.0e6;
   input.mq2Input = m2;
   input.mu2Input = 0.9 * m2;
   input.md2Input = 1.1 * m2;
   input.ml2Input = 0.8 * m2;
   input.me2Input = 1.2 * m2;

   Mat3 t;
   t << 10., -200., 30., 40., 500., -60., -70., 80., 900.;
   input.TYuInput = t;
   input.TYdInput = 0.5 * t;
   input.TYeInput = 0.1 * t;

   CKM_parameters ckm;
   ckm.set_from_wolfenstein(0.2272, 0.818, 0.221, 0.34);

   softsusy::QedQcd qedqcd;
   qedqcd.setCKM(ckm);

   const Spectrum_generator_settings settings;
   CMSSMCKM_spectrum_generator<Two_scale> spectrum_generator;
   spectrum_generator.set_settings(settings);
   spectrum_generator.run(qedqcd, input);

   return spectrum_generator.get_model();
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_ZP_types)
{
   static_assert(
      std::is_same_v<
         std::remove_cvref_t<
            decltype(std::declval<CMSSMCKM_mass_eigenstates>().get_ZP())>,
         Mat2>,
      "ZP must be real");
   static_assert(std::is_same_v<decltype(CMSSMCKM_physical::ZP), Mat2>,
                 "the pole-mass ZP must be real");
   static_assert(
      std::is_same_v<
         std::remove_cvref_t<
            decltype(std::declval<CMSSMCKM_mass_eigenstates>().get_Yu())>,
         Eigen::Matrix<std::complex<double>, 3, 3>>,
      "Yu must be complex for this test to be meaningful");
}

BOOST_AUTO_TEST_CASE(test_ZP_diagonalizes_mass_matrix)
{
   auto model = calculate_spectrum();
   BOOST_REQUIRE(!model.get_problems().have_problem());

   // the CKM phase makes the Yukawa couplings complex
   BOOST_CHECK_GT(model.get_Yu().imag().cwiseAbs().maxCoeff(), 1e-6);

   // ... but not the tree-level charged Higgs mass matrix
   const auto mass_matrix = model.get_mass_matrix_Hpm();
   BOOST_CHECK_EQUAL(mass_matrix.imag().cwiseAbs().maxCoeff(), 0.);
   BOOST_CHECK(!model.get_problems().is_bad_mass(CMSSMCKM_info::Hpm));

   model.calculate_MHpm();
   const Mat2& ZP = model.get_ZP();
   const Mat2 diag = ZP * mass_matrix.real() * ZP.transpose();
   const double scale = mass_matrix.cwiseAbs().maxCoeff();

   BOOST_CHECK_SMALL(diag(0, 1) / scale, 1e-14);
   BOOST_CHECK_SMALL(diag(1, 0) / scale, 1e-14);
   for (int i = 0; i < 2; i++) {
      const double m2 = std::pow(model.get_MHpm(i), 2);
      BOOST_CHECK_SMALL((std::abs(diag(i, i)) - m2) / scale, 1e-14);
   }

   // the pole-mass mixing matrix is real and orthogonal
   const Mat2& ZP_pole = model.get_physical().ZP;
   BOOST_CHECK_SMALL(
      (ZP_pole * ZP_pole.transpose() - Mat2::Identity()).cwiseAbs().maxCoeff(),
      1e-14);
   BOOST_CHECK(!model.get_problems().is_bad_mass(CMSSMCKM_info::Hpm));
}
