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

// Consistent EWSB solution in the munuSSM with the EWSB output
// parameters {mlHd2(0), mlHd2(1), mlHd2(2), mHd2, mHu2, mv2}: single
// entries of a vector parameter are outputs.  The symbolic 2-loop
// shifts are compared with the numerical derivative at random points.

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_munuSSM_consistent_ewsb

#include <boost/test/unit_test.hpp>

#include "test_consistent_ewsb.hpp"
#include "wrappers.hpp"
#include "models/munuSSM/munuSSM_two_scale_spectrum_generator.hpp"
#include "models/munuSSM/munuSSM_mass_eigenstates_landau_gauge.hpp"

#include <algorithm>
#include <cmath>
#include <random>

using namespace flexiblesusy;
using namespace flexiblesusy::test_consistent_ewsb;

namespace {

using Spectrum_generator = munuSSM_spectrum_generator<Two_scale>;

constexpr unsigned seed = 957634340u;

munuSSM_input_parameters random_input(std::mt19937& rng)
{
   std::uniform_real_distribution<double> u(0., 1.);
   const auto uni = [&](double a, double b) { return a + (b - a)*u(rng); };

   // ranges around the benchmark point LesHouches.in.munuSSM
   munuSSM_input_parameters input;
   input.m0 = uni(250., 750.);
   input.m12 = uni(150., 450.);
   input.TanBeta = uni(5., 15.);
   input.Azero = uni(-15., -5.);
   input.LambdaInput = uni(0.15, 0.45);
   input.KappaInput = uni(0.05, 0.15);
   input.vRInput = uni(5., 15.);
   input.vL1Input = uni(5., 15.);
   input.vL2Input = uni(5., 15.);
   input.vL3Input = uni(5., 15.);
   for (int i = 0; i < 3; i++) {
      input.YvInput(i) = uni(0.005, 0.015);
   }

   return input;
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE( test_consistent_ewsb_munuSSM )
{
   std::mt19937 rng(seed);
   BOOST_TEST_MESSAGE("random seed: " << seed);

   for (int point = 0; point < 2; point++) {
      munuSSM_input_parameters input;
      Spectrum_generator sg;
      int tries = 0;
      do {
         input = random_input(rng);
         sg = run<Spectrum_generator>(input, 1);
         tries++;
      } while (sg.get_problems().have_problem() && tries < 50);

      BOOST_REQUIRE(!sg.get_problems().have_problem());

      const auto tree = make_tree_level_model(sg.get_model());

      // symbolic shifts (exact derivatives) agree with the numerical derivative
      const auto cmp = compare_symbolic_numerical_shifts(tree);
      BOOST_CHECK(cmp.symbolic);
      BOOST_CHECK_GT(cmp.norm, 0.);
      BOOST_CHECK_LE(cmp.deviation, std::max(1e-7, 10*cmp.error_estimate));

      const auto shifts = tree.calculate_consistent_ewsb_shifts();
      BOOST_CHECK(shifts.symbolic);

      std::cout << "munuSSM point " << point << " (tries " << tries << "): m0 = " << input.m0
                << ", m12 = " << input.m12 << ", tb = " << input.TanBeta << '\n'
                << "   shifts: delta t = " << shifts.tadpoles.transpose()
                << ", |delta Sigma_hh| = " << shifts.self_energy_hh.cwiseAbs().maxCoeff() << '\n';
   }
}
