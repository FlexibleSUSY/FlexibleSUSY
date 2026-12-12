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
#define BOOST_TEST_MODULE test_CNMSSM_sign_vS

#include <boost/test/unit_test.hpp>

#include "CNMSSM_input_parameters.hpp"
#include "CNMSSM_semi_analytic_model.hpp"
#include "CNMSSM_semi_analytic_spectrum_generator.hpp"

#include "lowe.h"
#include "spectrum_generator_settings.hpp"

using namespace flexiblesusy;

namespace
{

struct Point {
   double lambda{};
   int sign_vS{1};
};

CNMSSM<Semi_analytic> run_CNMSSM(const Point& point, bool& has_problem)
{
   CNMSSM_input_parameters input;
   input.m12 = 1000.;
   input.TanBeta = 10.;
   input.Azero = -1000.;
   input.LambdaInput = point.lambda;
   input.SignvS = point.sign_vS;

   const softsusy::QedQcd qedqcd;

   Spectrum_generator_settings settings;
   settings.set(Spectrum_generator_settings::precision, 1.0e-5);

   CNMSSM_spectrum_generator<Semi_analytic> spectrum_generator;
   spectrum_generator.set_settings(settings);
   spectrum_generator.run(qedqcd, input);

   has_problem = spectrum_generator.get_problems().have_problem();

   return std::get<0>(spectrum_generator.get_models());
}

} // anonymous namespace

// At this point the only valid solution of the EWSB equations has
// vS < 0 (kappa ~ -0.035, vS ~ -1.9e4).  The fixed initial guess
// kappa = 0.1, vS = 1000, m0^2 = MZ^2 used before missed it, and the
// input Sign[vS] was ignored.
BOOST_AUTO_TEST_CASE(test_requested_negative_vS)
{
   bool has_problem = true;
   const auto model = run_CNMSSM({.lambda = 0.1, .sign_vS = -1}, has_problem);

   BOOST_CHECK(!has_problem);
   BOOST_CHECK_LT(model.get_vS(), 0.);
   BOOST_CHECK_CLOSE_FRACTION(model.get_vS(), -1.89e4, 0.05);
   BOOST_CHECK_CLOSE_FRACTION(model.get_Kappa(), -0.0352, 0.05);
}

// With Sign[vS] = +1 there is no valid solution: a solution with
// vS < 0 must not be returned as a valid point.
BOOST_AUTO_TEST_CASE(test_requested_positive_vS)
{
   bool has_problem = false;
   const auto model = run_CNMSSM({.lambda = 0.1, .sign_vS = 1}, has_problem);

   // if no solution with vS > 0 is found, the EWSB solver keeps the
   // best one, but then the point must be flagged
   BOOST_CHECK(has_problem || model.get_vS() > 0.);
}

// (lambda, kappa, vS) -> -(lambda, kappa, vS) is the field
// redefinition S -> -S: the mirrored point has the same masses.
BOOST_AUTO_TEST_CASE(test_mirrored_point)
{
   bool has_problem_1 = true, has_problem_2 = true;
   const auto model_1 =
      run_CNMSSM({.lambda = 0.1, .sign_vS = -1}, has_problem_1);
   const auto model_2 =
      run_CNMSSM({.lambda = -0.1, .sign_vS = 1}, has_problem_2);

   BOOST_CHECK(!has_problem_1);
   BOOST_CHECK(!has_problem_2);
   BOOST_CHECK_CLOSE_FRACTION(model_1.get_vS(), -model_2.get_vS(), 1.0e-6);
   BOOST_CHECK_CLOSE_FRACTION(model_1.get_Kappa(), -model_2.get_Kappa(),
                              1.0e-6);
   BOOST_CHECK_CLOSE_FRACTION(model_1.get_m0Sq(), model_2.get_m0Sq(), 1.0e-6);

   const auto& phys_1 = model_1.get_physical();
   const auto& phys_2 = model_2.get_physical();

   for (int i = 0; i < 3; ++i) {
      BOOST_CHECK_CLOSE_FRACTION(phys_1.Mhh(i), phys_2.Mhh(i), 1.0e-6);
   }
   for (int i = 0; i < 5; ++i) {
      BOOST_CHECK_CLOSE_FRACTION(phys_1.MChi(i), phys_2.MChi(i), 1.0e-6);
   }
}
