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
 * Tests the fallback of the two-scale solver near the boundary of
 * electroweak symmetry breaking: at these CMSSM points the iteration
 * alone ends with "no ewsb" (mu of about 1 GeV) or doesn't converge,
 * although a solution exists.  The solution (mu = 100 GeV) is known
 * from the semi-analytic solver (CMSSMSemiAnalytic), which solves the
 * EWSB equations in a different way and calculates m0 from mu.  The
 * values of m0 must be updated if the gauge or Yukawa couplings change,
 * e.g. by more precise threshold corrections: at these points a change
 * of g2 by 2e-5 moves mu by about 1 GeV.  The fallback, a Newton search
 * on the EWSB output parameters around the iteration, must find it.
 */

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_CMSSM_ewsb_fallback

#include <boost/test/unit_test.hpp>

#include "CMSSM_input_parameters.hpp"
#include "CMSSM_slha_io.hpp"
#include "CMSSM_two_scale_spectrum_generator.hpp"
#include "lowe.h"
#include "spectrum_generator_problems.hpp"
#include "spectrum_generator_settings.hpp"

#include <sstream>
#include <string>

using namespace flexiblesusy;

namespace
{

const char* const slha_settings_and_sm_inputs = R"(
Block FlexibleSUSY
    0   1.0e-05      # precision goal
    1   0            # max. iterations (0 = automatic)
    2   1            # algorithm (1 = two-scale)
    3   0            # calculate SM pole masses
    4   2            # pole mass loop order
    5   2            # EWSB loop order
    6   2            # beta-functions loop order
    7   2            # threshold corrections loop order
    8   1            # Higgs 2-loop corrections O(alpha_t alpha_s)
    9   1            # Higgs 2-loop corrections O(alpha_b alpha_s)
   10   1            # Higgs 2-loop corrections O((alpha_t + alpha_b)^2)
   11   1            # Higgs 2-loop corrections O(alpha_tau^2)
   12   1            # force output
   13   1            # Top pole mass QCD corrections
   14   1.0e-11      # beta-function zero threshold
   15   0            # calculate observables
   16   0            # force positive majorana masses
   17   0            # pole mass renormalization scale
   23   1            # calculate BSM pole masses
   24   123111321    # individual threshold corrections
   31   0            # loop library
Block SMINPUTS
    1   1.279340000e+02
    2   1.166370000e-05
    3   1.176000000e-01
    4   9.118760000e+01
    5   4.200000000e+00
    6   1.733000000e+02
    7   1.777000000e+00
    8   0.000000000e+00
   11   5.109989020e-04
   12   0.000000000e+00
   13   1.056583570e-01
   14   0.000000000e+00
   21   4.750000000e-03
   22   2.400000000e-03
   23   1.040000000e-01
   24   1.270000000e+00
Block MODSEL
    6   0
)";

struct Result {
   double mu{0.};
   Spectrum_generator_problems problems;
};

/// runs the two-scale CMSSM spectrum generator at the given point
Result run_CMSSM(const std::string& minpar)
{
   std::stringstream istr(slha_settings_and_sm_inputs + minpar);

   CMSSM_slha_io slha_io;
   slha_io.read_from_stream(istr);

   softsusy::QedQcd qedqcd;
   CMSSM_input_parameters input;
   Spectrum_generator_settings settings;

   slha_io.fill(settings);
   slha_io.fill(qedqcd);
   slha_io.fill(input);

   CMSSM_spectrum_generator<Two_scale> spectrum_generator;
   spectrum_generator.set_settings(settings);
   spectrum_generator.run(qedqcd, input);

   return {.mu = spectrum_generator.get_model().get_Mu(),
           .problems = spectrum_generator.get_problems()};
}

} // anonymous namespace

// the iteration alone ends with "no ewsb" and mu = 1.1 GeV
BOOST_AUTO_TEST_CASE(test_no_ewsb_point)
{
   const std::string minpar = R"(
Block MINPAR
    1   3.7191759840e+03 # m0
    2   3.0000000000e+02 # m12
    3   1.0000000000e+01 # TanBeta
    4   1.0000000000e+00 # SignMu
    5  -6.0000000000e+02 # Azero
)";

   const auto result = run_CMSSM(minpar);

   BOOST_TEST_MESSAGE(result.problems);
   BOOST_CHECK(!result.problems.have_problem());

   // mu of the semi-analytic solver: 100 GeV
   BOOST_CHECK_SMALL(result.mu - 100., 0.5);
}

// the iteration alone doesn't converge (mu jumps around 117 GeV)
BOOST_AUTO_TEST_CASE(test_no_convergence_point)
{
   const std::string minpar = R"(
Block MINPAR
    1   3.3456333780e+03 # m0
    2   3.0000000000e+02 # m12
    3   1.0000000000e+01 # TanBeta
    4   1.0000000000e+00 # SignMu
    5   0.0000000000e+00 # Azero
)";

   const auto result = run_CMSSM(minpar);

   BOOST_TEST_MESSAGE(result.problems);
   BOOST_CHECK(!result.problems.have_problem());

   // mu of the semi-analytic solver: 100 GeV
   BOOST_CHECK_SMALL(result.mu - 100., 0.5);
}

// The point has a second solution with mu = 23 GeV.  The last solution
// of the EWSB equations found by the oscillating iteration is close to
// it, but the iteration oscillates around mu = 100 GeV.
BOOST_AUTO_TEST_CASE(test_point_with_two_solutions)
{
   const std::string minpar = R"(
Block MINPAR
    1   3.9836338185e+03 # m0
    2   5.0000000000e+02 # m12
    3   1.0000000000e+01 # TanBeta
    4   1.0000000000e+00 # SignMu
    5   5.0000000000e+02 # Azero
)";

   const auto result = run_CMSSM(minpar);

   BOOST_TEST_MESSAGE(result.problems);
   BOOST_CHECK(!result.problems.have_problem());

   // mu of the semi-analytic solver: 100 GeV
   BOOST_CHECK_SMALL(result.mu - 100., 0.5);
}
