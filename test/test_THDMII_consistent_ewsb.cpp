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

// Consistent EWSB solution in the THDM-II with the EWSB output
// parameters {M112, M222}.  Without D-terms the Goldstone bosons are
// massless in the gaugeless limit, so their masses are frozen (set to
// exactly zero), unlike in the SUSY models.  The symbolic 2-loop
// shifts then contain loops with two massless Goldstone bosons and a
// mass insertion which mixes one of them with a massive state (C0 with
// two vanishing arguments), and are compared with the numerical
// derivative.

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_THDMII_consistent_ewsb

#include <boost/test/unit_test.hpp>

#include "test_consistent_ewsb.hpp"
#include "wrappers.hpp"
#include "models/THDMII/THDMII_two_scale_spectrum_generator.hpp"
#include "models/THDMII/THDMII_mass_eigenstates_landau_gauge.hpp"

#include <algorithm>
#include <cmath>
#include <random>

using namespace flexiblesusy;
using namespace flexiblesusy::test_consistent_ewsb;

namespace {

using Spectrum_generator = THDMII_spectrum_generator<Two_scale>;

constexpr unsigned seed = 841452699u;

THDMII_input_parameters random_input(std::mt19937& rng)
{
   std::uniform_real_distribution<double> u(0., 1.);
   const auto uni = [&](double a, double b) { return a + (b - a)*u(rng); };

   THDMII_input_parameters input;
   input.Lambda1IN = uni(0.5, 3.);
   input.Lambda2IN = uni(0.05, 0.3);
   input.Lambda3IN = uni(0.2, 1.);
   input.Lambda4IN = uni(0.2, 1.);
   input.Lambda5IN = uni(-3., -1.);
   input.Lambda6IN = uni(-0.1, 0.1);
   input.Lambda7IN = uni(-0.1, 0.1);
   input.M122IN = uni(500., 5000.);
   input.TanBeta = uni(3., 20.);
   input.Qin = uni(100., 500.);

   return input;
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE( test_consistent_ewsb_THDMII )
{
   std::mt19937 rng(seed);
   BOOST_TEST_MESSAGE("random seed: " << seed);

   for (int point = 0; point < 2; point++) {
      THDMII_input_parameters input;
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
      const THDMII_mass_eigenstates_landau_gauge landau(tree, false);
      THDMII_mass_eigenstates_landau_gauge frozen(landau);
      frozen.freeze_goldstone_masses(frozen);
      const double threshold = 1e-12*Sqr(tree.get_scale());
      BOOST_REQUIRE_LT(std::abs(SignedSqr(landau.get_MAh(0))), threshold);
      BOOST_REQUIRE_LT(std::abs(SignedSqr(landau.get_MHm(0))), threshold);
      BOOST_CHECK_EQUAL(frozen.get_MAh(0), 0.);
      BOOST_CHECK_EQUAL(frozen.get_MHm(0), 0.);

      // symbolic shifts (exact derivatives) agree with the numerical derivative
      const auto cmp = compare_symbolic_numerical_shifts(tree);
      BOOST_CHECK(cmp.symbolic);
      BOOST_CHECK_GT(cmp.norm, 0.);
      BOOST_CHECK_LE(cmp.deviation, std::max(1e-7, 10*cmp.error_estimate));

      const auto shifts = tree.calculate_consistent_ewsb_shifts();
      const double Mh_iter = sg_iter.get_model().get_physical().Mhh(0);
      const double Mh_cons = model.get_physical().Mhh(0);
      const double MH_iter = sg_iter.get_model().get_physical().Mhh(1);
      const double MH_cons = model.get_physical().Mhh(1);

      std::cout << "THDMII point " << point << " (tries " << tries << "): tb = " << input.TanBeta
                << ", M122 = " << input.M122IN << ", Qin = " << input.Qin << '\n'
                << "   shifts: delta t = " << shifts.tadpoles.transpose()
                << ", |delta Sigma_hh| = " << shifts.self_energy_hh.cwiseAbs().maxCoeff()
                << ", |delta Sigma_Ah| = " << shifts.self_energy_Ah.cwiseAbs().maxCoeff() << '\n'
                << "   Mh iterative = " << Mh_iter << ", Mh consistent = " << Mh_cons
                << ", difference = " << Mh_cons - Mh_iter << '\n'
                << "   MH iterative = " << MH_iter << ", MH consistent = " << MH_cons
                << ", difference = " << MH_cons - MH_iter << '\n';

      BOOST_CHECK(shifts.symbolic);
   }
}
