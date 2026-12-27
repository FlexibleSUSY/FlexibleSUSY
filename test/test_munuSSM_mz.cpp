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
#define BOOST_TEST_MODULE test_munuSSM_mz

#include <boost/test/unit_test.hpp>

#include <tuple>

#include "lowe.h"
#include "spectrum_generator_settings.hpp"

#include "munuSSMSemiAnalytic_input_parameters.hpp"
#include "munuSSMSemiAnalytic_semi_analytic_spectrum_generator.hpp"
#include "munuSSM_input_parameters.hpp"
#include "munuSSM_two_scale_spectrum_generator.hpp"

using namespace flexiblesusy;

namespace {

template <class Generator, class Input>
double calculate_mz_pole(const softsusy::QedQcd& qedqcd, double vL)
{
   Input input;
   input.m0 = 500.;
   input.m12 = 300.;
   input.TanBeta = 10.;
   input.Azero = -10.;
   input.LambdaInput = 0.2;
   input.KappaInput = 0.1;
   input.vRInput = 1000.;
   input.vL1Input = vL;
   input.vL2Input = vL;
   input.vL3Input = vL;
   input.YvInput.setConstant(0.01);

   Spectrum_generator_settings settings;
   settings.set(Spectrum_generator_settings::precision, 1e-5);
   settings.set(Spectrum_generator_settings::calculate_sm_masses, 1);

   Generator generator;
   generator.set_settings(settings);
   generator.run(qedqcd, input);

   BOOST_TEST(!generator.get_problems().have_problem());

   return std::get<0>(generator.get_models()).get_physical().MVZ;
}

} // anonymous namespace

// The left-handed sneutrino VEVs contribute to M_Z.  The Higgs VEVs are
// fixed by the input value of M_Z, so the calculated pole mass must
// agree with the input for all sneutrino VEVs.  When the sneutrino VEVs
// are neglected in this condition, M_Z is 1% too large for vL = 20 GeV.
BOOST_AUTO_TEST_CASE( test_mz_with_sneutrino_vevs )
{
   softsusy::QedQcd qedqcd;
   qedqcd.to(qedqcd.displayPoleMZ());
   const double mz = qedqcd.displayPoleMZ();

   for (const double vL: {1e-3, 10., 20.}) {
      BOOST_TEST_CONTEXT("vL = " << vL) {
         const double mz_ts =
            calculate_mz_pole<munuSSM_spectrum_generator<Two_scale>,
                              munuSSM_input_parameters>(qedqcd, vL);
         const double mz_sa =
            calculate_mz_pole<munuSSMSemiAnalytic_spectrum_generator<Semi_analytic>,
                              munuSSMSemiAnalytic_input_parameters>(qedqcd, vL);

         BOOST_TEST_MESSAGE("MZ = " << mz_ts << " (two-scale), " << mz_sa
                                    << " (semi-analytic), input: " << mz);
         BOOST_CHECK_CLOSE_FRACTION(mz_ts, mz, 1e-3);
         BOOST_CHECK_CLOSE_FRACTION(mz_sa, mz, 1e-3);
      }
   }
}
