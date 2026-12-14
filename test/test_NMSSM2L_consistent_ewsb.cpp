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

// Consistent EWSB solution in the NMSSM with the EWSB output parameters
// {mHd2, mHu2, ms2}: the Higgs self-couplings proportional to lambda
// and kappa survive the gaugeless limit, so the 2-loop shifts from the
// soft Higgs masses do not vanish.  In the gaugeless limit the
// Goldstone bosons are tachyonic (D-terms), which tests the treatment
// of negative squared masses.

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_NMSSM2L_consistent_ewsb

#include <boost/test/unit_test.hpp>

#include "test_consistent_ewsb.hpp"
#include "models/NMSSM2L/NMSSM2L_two_scale_spectrum_generator.hpp"
#include "models/NMSSM2L/NMSSM2L_mass_eigenstates_landau_gauge.hpp"

#include <algorithm>
#include <random>

using namespace flexiblesusy;
using namespace flexiblesusy::test_consistent_ewsb;

namespace {

using Spectrum_generator = NMSSM2L_spectrum_generator<Two_scale>;

constexpr unsigned seed = 2026111204u;

/// random input point, with A_lambda and A_kappa fixed by a random
/// CP-odd mass scale mA as in [1706.05372] (eq. 4.2) and the thesis
NMSSM2L_input_parameters random_input(std::mt19937& rng)
{
   std::uniform_real_distribution<double> u(0., 1.);
   const auto uni = [&](double a, double b) { return a + (b - a)*u(rng); };

   const double MS = uni(1000., 2500.);
   const double tb = uni(3., 15.);
   const double lambda = uni(0.05, 0.4);
   const double kappa = uni(0.05, 0.4);
   const double mueff = uni(0.7, 1.3)*MS;
   const double mA = uni(0.4, 0.6)*MS;
   const double Xt = uni(-2., 2.)*MS;

   NMSSM2L_input_parameters input;
   input.Qin = MS;
   input.TanBeta = tb;
   input.M1Input = uni(0.5, 2.)*MS;
   input.M2Input = uni(0.5, 2.)*MS;
   input.M3Input = uni(0.5, 2.)*MS;
   input.AtInput = mueff/tb + Xt;
   input.AbInput = uni(-1., 1.)*MS;
   input.ATauInput = uni(-1., 1.)*MS;
   input.LambdaInput = lambda;
   input.KappaInput = kappa;
   input.MuEffInput = mueff;
   input.ALambdaInput = tb*mA*mA/(mueff*(tb*tb + 1)) - kappa/lambda*mueff;
   input.AKappaInput = -lambda*mA*mA/mueff;
   input.ml1Input = uni(0.8, 1.5)*MS; input.ml2Input = uni(0.8, 1.5)*MS; input.ml3Input = uni(0.8, 1.5)*MS;
   input.me1Input = uni(0.8, 1.5)*MS; input.me2Input = uni(0.8, 1.5)*MS; input.me3Input = uni(0.8, 1.5)*MS;
   input.mq1Input = uni(0.8, 1.5)*MS; input.mq2Input = uni(0.8, 1.5)*MS; input.mq3Input = uni(0.8, 1.5)*MS;
   input.md1Input = uni(0.8, 1.5)*MS; input.md2Input = uni(0.8, 1.5)*MS; input.md3Input = uni(0.8, 1.5)*MS;
   input.mu1Input = uni(0.8, 1.5)*MS; input.mu2Input = uni(0.8, 1.5)*MS; input.mu3Input = uni(0.8, 1.5)*MS;

   return input;
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE( test_consistent_ewsb_NMSSM2L )
{
   std::mt19937 rng(seed);
   BOOST_TEST_MESSAGE("random seed: " << seed);

   for (int point = 0; point < 2; point++) {
      NMSSM2L_input_parameters input;
      Spectrum_generator sg_iter, sg_cons;
      int tries = 0;
      do {
         input = random_input(rng);
         sg_iter = run<Spectrum_generator>(input, 0);
         sg_cons = run<Spectrum_generator>(input, 1);
         tries++;
      } while ((sg_iter.get_problems().have_problem() || sg_cons.get_problems().have_problem()) && tries < 100);

      BOOST_REQUIRE(!sg_iter.get_problems().have_problem());
      BOOST_REQUIRE(!sg_cons.get_problems().have_problem());

      const auto model = sg_cons.get_model();
      const auto tree = make_tree_level_model(model);

      const auto id1 = one_loop_goldstone_identity<NMSSM2L_mass_eigenstates_landau_gauge>(tree);
      const auto shifts = tree.calculate_consistent_ewsb_shifts();

      // symbolic shifts (exact derivatives) agree with the numerical derivative
      const auto cmp = compare_symbolic_numerical_shifts(tree);
      BOOST_CHECK(cmp.symbolic);
      BOOST_CHECK_LE(cmp.deviation, std::max(1e-7, 10*cmp.error_estimate));
      const auto id2 = shift_goldstone_identity(tree, shifts);

      const double Mh_iter = sg_iter.get_model().get_physical().Mhh(0);
      const double Mh_cons = model.get_physical().Mhh(0);

      std::cout << "NMSSM2L point " << point << " (tries " << tries << "): MS = " << input.Qin
                << ", tb = " << input.TanBeta << ", lambda = " << input.LambdaInput
                << ", kappa = " << input.KappaInput << '\n'
                << "   1-loop identity: " << id1.first << " vs " << id1.second
                << " (rel. diff. " << rel_diff(id1) << ")\n"
                << "   shift identity:  " << id2.first << " vs " << id2.second
                << " (rel. diff. " << rel_diff(id2) << ")\n"
                << "   shifts: delta t = " << shifts.tadpoles.transpose()
                << ", numerical step = " << cmp.step << ", error estimate = " << cmp.error_estimate << '\n'
                << "   Mh iterative = " << Mh_iter << ", Mh consistent = " << Mh_cons
                << ", difference = " << Mh_cons - Mh_iter << '\n';

      BOOST_CHECK_LT(rel_diff(id1), 1e-8);
      BOOST_CHECK_LT(rel_diff(id2), 1e-6);
      BOOST_CHECK_GT(shifts.tadpoles.abs().maxCoeff(), 0.);
      // error estimate of the numerical derivative (the symbolic shifts
      // of calculate_consistent_ewsb_shifts() have none)
      BOOST_CHECK_GT(cmp.step, 0.);
      BOOST_CHECK_LT(cmp.error_estimate, 1e-6);
   }
}
