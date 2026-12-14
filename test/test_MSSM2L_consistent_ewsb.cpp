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

// Consistent EWSB solution in the MSSM with the EWSB output parameters
// {mHd2, mHu2}: in the gaugeless limit the soft Higgs masses only enter
// the Higgs masses, whose couplings to the Higgs bosons vanish, so the
// 2-loop shifts vanish.  The iterative solution of FlexibleSUSY, which
// evaluates the loop corrections with the tree-level solution for the
// soft Higgs masses, then agrees with the consistent one.

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_MSSM2L_consistent_ewsb

#include <boost/test/unit_test.hpp>

#include "test_consistent_ewsb.hpp"
#include "models/MSSM2L/MSSM2L_two_scale_spectrum_generator.hpp"
#include "models/MSSM2L/MSSM2L_mass_eigenstates_landau_gauge.hpp"

#include <algorithm>
#include <random>

using namespace flexiblesusy;
using namespace flexiblesusy::test_consistent_ewsb;

namespace {

using Spectrum_generator = MSSM2L_spectrum_generator<Two_scale>;

constexpr unsigned seed = 2026111203u;

MSSM2L_input_parameters random_input(std::mt19937& rng)
{
   std::uniform_real_distribution<double> u(0., 1.);
   const auto uni = [&](double a, double b) { return a + (b - a)*u(rng); };

   const double MS = uni(1000., 3000.);
   const double tb = uni(5., 30.);
   const double mu = uni(0.5, 1.5)*MS;
   const double Xt = uni(-2., 2.)*MS;

   MSSM2L_input_parameters input;
   input.MSUSY = MS;
   input.TanBeta = tb;
   input.M1Input = uni(0.5, 2.)*MS;
   input.M2Input = uni(0.5, 2.)*MS;
   input.M3Input = uni(0.5, 2.)*MS;
   input.MuInput = mu;
   input.mAInput = uni(0.6, 1.5)*MS;
   for (int i = 0; i < 3; i++) {
      input.mq2Input(i,i) = std::pow(uni(0.8, 1.5)*MS, 2);
      input.mu2Input(i,i) = std::pow(uni(0.8, 1.5)*MS, 2);
      input.md2Input(i,i) = std::pow(uni(0.8, 1.5)*MS, 2);
      input.ml2Input(i,i) = std::pow(uni(0.8, 1.5)*MS, 2);
      input.me2Input(i,i) = std::pow(uni(0.8, 1.5)*MS, 2);
      input.AuInput(i,i) = uni(-1., 1.)*MS;
      input.AdInput(i,i) = uni(-1., 1.)*MS;
      input.AeInput(i,i) = uni(-1., 1.)*MS;
   }
   input.AuInput(2,2) = Xt + mu/tb;

   return input;
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE( test_consistent_ewsb_MSSM2L )
{
   std::mt19937 rng(seed);
   BOOST_TEST_MESSAGE("random seed: " << seed);

   for (int point = 0; point < 2; point++) {
      MSSM2L_input_parameters input;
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

      const auto id1 = one_loop_goldstone_identity<MSSM2L_mass_eigenstates_landau_gauge>(tree);
      const auto shifts = tree.calculate_consistent_ewsb_shifts();

      // symbolic shifts (exact derivatives) agree with the numerical derivative
      const auto cmp = compare_symbolic_numerical_shifts(tree);
      BOOST_CHECK(cmp.symbolic);
      BOOST_CHECK_LE(cmp.deviation, std::max(1e-7, 10*cmp.error_estimate));

      const double Mh_iter = sg_iter.get_model().get_physical().Mhh(0);
      const double Mh_cons = model.get_physical().Mhh(0);
      const double MH_iter = sg_iter.get_model().get_physical().Mhh(1);
      const double MH_cons = model.get_physical().Mhh(1);

      std::cout << "MSSM2L point " << point << " (tries " << tries << "): MS = " << input.MSUSY
                << ", tb = " << input.TanBeta << '\n'
                << "   1-loop identity: " << id1.first << " vs " << id1.second
                << " (rel. diff. " << rel_diff(id1) << ")\n"
                << "   shifts: delta t = " << shifts.tadpoles.transpose()
                << ", |delta Sigma_hh| = " << shifts.self_energy_hh.cwiseAbs().maxCoeff()
                << ", |delta Sigma_Ah| = " << shifts.self_energy_Ah.cwiseAbs().maxCoeff() << '\n'
                << "   Mh iterative = " << Mh_iter << ", Mh consistent = " << Mh_cons
                << ", difference = " << Mh_cons - Mh_iter << '\n'
                << "   MH iterative = " << MH_iter << ", MH consistent = " << MH_cons
                << ", difference = " << MH_cons - MH_iter << '\n';

      BOOST_CHECK_LT(rel_diff(id1), 1e-8);
      // the shifts vanish identically in the gaugeless limit
      BOOST_CHECK_EQUAL(shifts.tadpoles.abs().maxCoeff(), 0.);
      BOOST_CHECK_EQUAL(shifts.self_energy_hh.cwiseAbs().maxCoeff(), 0.);
      BOOST_CHECK_EQUAL(shifts.self_energy_Ah.cwiseAbs().maxCoeff(), 0.);
      // iterative and consistent solution agree up to the precision of
      // the iteration
      BOOST_CHECK_LT(std::abs(Mh_cons - Mh_iter), 1e-3);
      BOOST_CHECK_LT(std::abs(MH_cons - MH_iter), 1e-2);
   }
}
