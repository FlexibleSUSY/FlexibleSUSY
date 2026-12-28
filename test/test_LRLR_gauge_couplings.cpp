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

/**
 * Tests that the gauge couplings and the VEV vHL of the left-right model
 * LRLR (SU(2)_L x SU(2)_R x U(1)_L x U(1)_R, arXiv:1512.07541) reproduce
 * the SM input at low energies: alpha_em, alpha_s, M_W and M_Z, and that
 * the shipped example point has the masses of the SM fermions.
 */

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_LRLR_gauge_couplings

#include <boost/test/unit_test.hpp>

#include "LRLR_input_parameters.hpp"
#include "LRLR_slha_io.hpp"
#include "LRLR_two_scale_model.hpp"
#include "LRLR_two_scale_spectrum_generator.hpp"
#include "ew_input.hpp"
#include "lowe.h"
#include "spectrum_generator_settings.hpp"
#include "wrappers.hpp"

#include <cmath>

using namespace flexiblesusy;

namespace
{

struct Point {
   softsusy::QedQcd qedqcd;
   LRLR_input_parameters input;
   Spectrum_generator_settings settings;
};

Point read_example_point()
{
   Point point;
   LRLR_slha_io slha_io;
   slha_io.read_from_file("model_files/LRLR/LesHouches.in.LRLR");
   slha_io.fill(point.qedqcd);
   slha_io.fill(point.input);
   slha_io.fill(point.settings);
   return point;
}

LRLR<Two_scale> run(const Point& point)
{
   LRLR_spectrum_generator<Two_scale> spectrum_generator;
   spectrum_generator.set_settings(point.settings);
   spectrum_generator.run(point.qedqcd, point.input);
   BOOST_REQUIRE(!spectrum_generator.get_problems().have_problem());

   auto model = spectrum_generator.get_model();
   model.calculate_DRbar_masses();
   return model;
}

/// Q = T3L + T3R + B_L + B_R, so 1/e^2 is the sum of all 1/g^2
double calculate_alpha_em(const LRLR<Two_scale>& model)
{
   const double inv_e2 = 1 / Sqr(model.get_g2()) + 1 / Sqr(model.get_gR()) +
                         1 / Sqr(model.get_g1L()) + 1 / Sqr(model.get_g1R());
   return 1 / (4 * Pi * inv_e2);
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_sm_input_is_reproduced)
{
   auto point = read_example_point();
   point.settings.set(
      Spectrum_generator_settings::threshold_corrections_loop_order, 0);

   const auto model = run(point);

   auto qedqcd = point.qedqcd;
   qedqcd.to(qedqcd.displayPoleMZ());

   BOOST_CHECK_CLOSE_FRACTION(calculate_alpha_em(model),
                              qedqcd.displayAlpha(softsusy::ALPHA), 1e-6);
   BOOST_CHECK_CLOSE_FRACTION(Sqr(model.get_g3()) / (4 * Pi),
                              qedqcd.displayAlpha(softsusy::ALPHAS), 1e-6);
   BOOST_CHECK_SMALL(model.get_MVP(), 1e-2);
   BOOST_CHECK_CLOSE_FRACTION(model.get_MVWLm(), qedqcd.displayPoleMW(), 1e-6);
   // lowered by the mixing with the Z' bosons by O(v^2/vR^2)
   BOOST_CHECK_LT(model.get_MVZ(), qedqcd.displayPoleMZ());
   BOOST_CHECK_CLOSE_FRACTION(model.get_MVZ(), qedqcd.displayPoleMZ(), 1e-4);
}

BOOST_AUTO_TEST_CASE(test_mz_shift_decouples)
{
   auto point = read_example_point();
   point.settings.set(
      Spectrum_generator_settings::threshold_corrections_loop_order, 0);

   const auto shift = [&point](double factor) {
      auto p = point;
      for (double* vev :
           {&p.input.vHRInput, &p.input.vtRInput, &p.input.vSUInput,
            &p.input.vSDInput, &p.input.vSEInput}) {
         *vev *= factor;
      }
      return p.qedqcd.displayPoleMZ() - run(p).get_MVZ();
   };

   BOOST_CHECK_CLOSE_FRACTION(shift(1) / shift(2), 4., 1e-2);
}

BOOST_AUTO_TEST_CASE(test_changed_input)
{
   auto point = read_example_point();
   const double alpha_em = calculate_alpha_em(run(point));
   const double g3 = run(point).get_g3();

   point.qedqcd.setAlphaEmInput(1.01 * point.qedqcd.displayAlphaEmInput());
   point.qedqcd.setAlphaSInput(1.01 * point.qedqcd.displayAlphaSInput());
   point.qedqcd.setAlpha(softsusy::ALPHA, point.qedqcd.displayAlphaEmInput());
   point.qedqcd.setAlpha(softsusy::ALPHAS, point.qedqcd.displayAlphaSInput());
   const auto model = run(point);

   BOOST_CHECK_CLOSE_FRACTION(calculate_alpha_em(model), 1.01 * alpha_em, 1e-3);
   BOOST_CHECK_CLOSE_FRACTION(model.get_g3(), std::sqrt(1.01) * g3, 1e-3);
}

/// SM fermion masses at M_Z, MS-bar (from the Yukawa couplings and the VEV
/// in src/ew_input.hpp)
BOOST_AUTO_TEST_CASE(test_fermion_masses_of_example_point)
{
   const auto model = run(read_example_point());
   using namespace Electroweak_constants;

   const auto check = [](const auto& masses, double y1, double y2, double y3) {
      const double y[] = {y1, y2, y3};
      for (int i = 0; i < 3; ++i) {
         BOOST_CHECK_CLOSE_FRACTION(masses(i), y[i] * vSM / std::sqrt(2.),
                                    1e-3);
      }
   };
   check(model.get_MFu(), yuSM, ycSM, ytSM);
   check(model.get_MFd(), ydSM, ysSM, ybSM);
   check(model.get_MFe(), yeSM, ymSM, ylSM);
}
