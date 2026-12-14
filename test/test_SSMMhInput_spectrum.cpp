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

// SSMMhInput fixes Lambdax with FSFindRoot such that the Higgs pole
// mass equals MhInput.  The pole mass in the root finder must be
// calculated with the EWSB solved for each trial value of Lambdax;
// with stale EWSB output parameters (mu2, MS) the root finder ran
// away to Lambdax ~ 66 and the RG running failed.

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_SSMMhInput_spectrum

#include <boost/test/unit_test.hpp>

#include "SSMMhInput_input_parameters.hpp"
#include "SSMMhInput_two_scale_spectrum_generator.hpp"
#include "lowe.h"
#include "spectrum_generator_settings.hpp"

using namespace flexiblesusy;

namespace
{

/// input parameters of model_files/SSMMhInput/LesHouches.in.SSMMhInput
SSMMhInput_input_parameters make_input(double Mh)
{
   SSMMhInput_input_parameters input;
   input.Qin = 1000.;
   input.QEWSB = 173.34;
   input.MhInput = Mh;
   input.LambdaSinput = 0.1;
   input.Kappainput = 100.;
   input.K1input = -100.;
   input.K2input = 0.1;
   input.vSInput = 3.;
   return input;
}

SSMMhInput_spectrum_generator<Two_scale>
run(const SSMMhInput_input_parameters& input)
{
   const softsusy::QedQcd qedqcd;

   Spectrum_generator_settings settings;
   settings.set(Spectrum_generator_settings::precision, 1.0e-4);
   settings.set(Spectrum_generator_settings::pole_mass_loop_order, 1.);
   settings.set(Spectrum_generator_settings::ewsb_loop_order, 1.);
   settings.set(Spectrum_generator_settings::beta_loop_order, 2.);
   settings.set(Spectrum_generator_settings::threshold_corrections_loop_order,
                2.);

   SSMMhInput_spectrum_generator<Two_scale> spectrum_generator;
   spectrum_generator.set_settings(settings);
   spectrum_generator.run(qedqcd, input);

   return spectrum_generator;
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_Mh_input)
{
   for (const double Mh : {115., 125., 135.}) {
      BOOST_TEST_MESSAGE("MhInput = " << Mh);

      const auto spectrum_generator = run(make_input(Mh));
      const auto& model = spectrum_generator.get_model();
      const auto& problems = spectrum_generator.get_problems();

      BOOST_CHECK(!problems.have_problem());
      BOOST_CHECK_CLOSE_FRACTION(model.get_physical().Mhh(0), Mh, 1.0e-3);

      // tree-level estimate: Lambdax v^2 ~ Mh^2 + O(1000 GeV^2)
      BOOST_CHECK_GT(model.get_Lambdax(), 0.);
      BOOST_CHECK_LT(model.get_Lambdax(), 1.);
   }
}
