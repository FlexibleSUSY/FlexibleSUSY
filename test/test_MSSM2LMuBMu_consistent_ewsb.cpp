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
// {mu, BMu}: the 2-loop shifts come from the mu dependence of the
// sfermion masses and of the Higgs-sfermion couplings.

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_MSSM2LMuBMu_consistent_ewsb

#include <boost/test/unit_test.hpp>

#include "test_consistent_ewsb.hpp"
#include "models/MSSM2LMuBMu/MSSM2LMuBMu_two_scale_spectrum_generator.hpp"
#include "models/MSSM2LMuBMu/MSSM2LMuBMu_mass_eigenstates_landau_gauge.hpp"

#include <algorithm>
#include <random>

using namespace flexiblesusy;
using namespace flexiblesusy::test_consistent_ewsb;

namespace {

using Spectrum_generator = MSSM2LMuBMu_spectrum_generator<Two_scale>;

constexpr unsigned seed = 2026111202u;

/// random input point: the soft Higgs masses are calculated from
/// randomly drawn mu and mA via the tree-level EWSB eqs. (so that a
/// solution exists), all other parameters are drawn independently
MSSM2LMuBMu_input_parameters random_input(std::mt19937& rng)
{
   std::uniform_real_distribution<double> u(0., 1.);
   const auto uni = [&](double a, double b) { return a + (b - a)*u(rng); };

   const double MS = uni(1000., 3000.);
   const double tb = uni(5., 30.);
   const double mu = uni(0.5, 1.5)*MS;
   const double mA = uni(0.6, 1.5)*MS;
   const double Xt = uni(-2., 2.)*MS;
   const double MZ2 = 91.1876*91.1876;
   const double tb2 = tb*tb;

   MSSM2LMuBMu_input_parameters input;
   input.MSUSY = MS;
   input.TanBeta = tb;
   input.SignMu = 1;
   input.M1Input = uni(0.5, 2.)*MS;
   input.M2Input = uni(0.5, 2.)*MS;
   input.M3Input = uni(0.5, 2.)*MS;
   // tree-level EWSB: mA^2 = mHu2 + mHd2 + 2 mu^2,
   // mu^2 = (mHd2 - mHu2 tb^2)/(tb^2 - 1) - MZ^2/2
   input.mHu2Input = (mA*mA - 2*mu*mu - (mu*mu + MZ2/2)*(tb2 - 1)) / (1 + tb2);
   input.mHd2Input = mA*mA - 2*mu*mu - input.mHu2Input;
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

BOOST_AUTO_TEST_CASE( test_consistent_ewsb_MSSM2LMuBMu )
{
   std::mt19937 rng(seed);
   BOOST_TEST_MESSAGE("random seed: " << seed);

   for (int point = 0; point < 2; point++) {
      MSSM2LMuBMu_input_parameters input;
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

      // 1-loop Goldstone identity of the effective potential functions
      const auto id1 = one_loop_goldstone_identity<MSSM2LMuBMu_mass_eigenstates_landau_gauge>(tree);
      // Goldstone identity for the 2-loop shifts
      const auto shifts = tree.calculate_consistent_ewsb_shifts();

      // symbolic shifts (exact derivatives) agree with the numerical derivative
      const auto cmp = compare_symbolic_numerical_shifts(tree);
      BOOST_CHECK(cmp.symbolic);
      BOOST_CHECK_LE(cmp.deviation, std::max(1e-7, 10*cmp.error_estimate));
      const auto id2 = shift_goldstone_identity(tree, shifts);

      const double Mh_iter = sg_iter.get_model().get_physical().Mhh(0);
      const double Mh_cons = model.get_physical().Mhh(0);

      std::cout << "MSSM2LMuBMu point " << point << " (tries " << tries << "): MS = " << input.MSUSY
                << ", tb = " << input.TanBeta << ", Xt/MS = "
                << (input.AuInput(2,2) - model.get_Mu()/input.TanBeta)/input.MSUSY << '\n'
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
      // the consistent and the iterative solution agree up to higher
      // orders and O(g^2) 2-loop effects
      BOOST_CHECK_LT(std::abs(Mh_cons - Mh_iter), 0.5);
   }
}
