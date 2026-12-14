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

// Consistent EWSB solution in the SM with the auto-generated 2-loop
// Higgs corrections and the EWSB output parameter mu2.  The Higgs
// field is real and one-dimensional, so SARAH writes the squares of
// its couplings as powers (Cp[...]^2), and the Goldstone bosons Ah and
// Hp are one-dimensional and massless in the gaugeless limit (frozen).
// The symbolic 2-loop shifts are compared with the numerical
// derivative.

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_SM2L_consistent_ewsb

#include <boost/test/unit_test.hpp>

#include "test_consistent_ewsb.hpp"
#include "wrappers.hpp"
#include "models/SM2L/SM2L_two_scale_spectrum_generator.hpp"
#include "models/SM2L/SM2L_mass_eigenstates_landau_gauge.hpp"

#include <algorithm>
#include <cmath>
#include <random>

using namespace flexiblesusy;
using namespace flexiblesusy::test_consistent_ewsb;

namespace {

using Spectrum_generator = SM2L_spectrum_generator<Two_scale>;

constexpr unsigned seed = 1963924920u;

SM2L_input_parameters random_input(std::mt19937& rng)
{
   std::uniform_real_distribution<double> u(0., 1.);
   const auto uni = [&](double a, double b) { return a + (b - a)*u(rng); };

   SM2L_input_parameters input;
   input.LambdaIN = uni(0.1, 0.35);
   input.Qin = uni(100., 2000.);
   input.QEWSB = uni(100., 500.);

   return input;
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE( test_consistent_ewsb_SM2L )
{
   std::mt19937 rng(seed);
   BOOST_TEST_MESSAGE("random seed: " << seed);

   for (int point = 0; point < 2; point++) {
      SM2L_input_parameters input;
      Spectrum_generator sg_iter, sg_cons;
      int tries = 0;
      do {
         input = random_input(rng);
         sg_iter = run<Spectrum_generator>(input, 0);
         sg_cons = run<Spectrum_generator>(input, 1);
         tries++;
      } while ((sg_iter.get_problems().have_problem() || sg_cons.get_problems().have_problem()) && tries < 50);

      BOOST_REQUIRE(!sg_iter.get_problems().have_problem());
      BOOST_REQUIRE(!sg_cons.get_problems().have_problem());

      const auto model = sg_cons.get_model();
      const auto tree = make_tree_level_model(model);

      // the Goldstone bosons are massless up to rounding in the
      // gaugeless limit, and frozen to exactly zero
      const SM2L_mass_eigenstates_landau_gauge landau(tree, false);
      SM2L_mass_eigenstates_landau_gauge frozen(landau);
      frozen.freeze_goldstone_masses(frozen);
      const double threshold = 1e-12*Sqr(tree.get_scale());
      BOOST_REQUIRE_LT(std::abs(SignedSqr(landau.get_MAh())), threshold);
      BOOST_REQUIRE_LT(std::abs(SignedSqr(landau.get_MHp())), threshold);
      BOOST_CHECK_EQUAL(frozen.get_MAh(), 0.);
      BOOST_CHECK_EQUAL(frozen.get_MHp(), 0.);

      // symbolic shifts (exact derivatives) agree with the numerical derivative
      const auto cmp = compare_symbolic_numerical_shifts(tree);
      BOOST_CHECK(cmp.symbolic);
      BOOST_CHECK_GT(cmp.norm, 0.);
      BOOST_CHECK_LE(cmp.deviation, std::max(1e-7, 10*cmp.error_estimate));

      const auto shifts = tree.calculate_consistent_ewsb_shifts();
      const double Mh_iter = sg_iter.get_model().get_physical().Mhh;
      const double Mh_cons = model.get_physical().Mhh;

      std::cout << "SM2L point " << point << " (tries " << tries << "): lambda(Qin) = " << input.LambdaIN
                << ", Qin = " << input.Qin << ", QEWSB = " << input.QEWSB << '\n'
                << "   shifts: delta t = " << shifts.tadpoles.transpose()
                << ", |delta Sigma_hh| = " << shifts.self_energy_hh.cwiseAbs().maxCoeff()
                << ", |delta Sigma_Ah| = " << shifts.self_energy_Ah.cwiseAbs().maxCoeff() << '\n'
                << "   Mh iterative = " << Mh_iter << ", Mh consistent = " << Mh_cons
                << ", difference = " << Mh_cons - Mh_iter << '\n';

      BOOST_CHECK(shifts.symbolic);
   }
}
