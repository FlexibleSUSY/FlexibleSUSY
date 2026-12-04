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
#define BOOST_TEST_MODULE test_standard_model_lambda_matching

#include <boost/test/unit_test.hpp>

#include "decays/experimental_constraints.hpp"
#include "lowe.h"
#include "physical_input.hpp"
#include "standard_model.hpp"

#include <stdexcept>

using namespace flexiblesusy;

namespace
{

standard_model::Standard_model make_sm(int loops)
{
   standard_model::Standard_model sm{};
   sm.set_pole_mass_loop_order(loops);
   sm.set_ewsb_loop_order(loops);
   sm.set_precision(1e-4);
   sm.set_loops(3);
   sm.set_physical_input(Physical_input{});
   sm.initialise_from_input(softsusy::QedQcd{});
   return sm;
}

} // anonymous namespace

// The SM equivalent of a BSM Higgs is constructed for masses between
// 1 GeV and 650 GeV (get_normalized_effective_couplings).  For light
// masses the SM Higgs is close to tachyonic (the loop corrections
// exceed the tree-level mass), and above 600 GeV the matching used to
// need random restarts.
BOOST_AUTO_TEST_CASE(test_mass_matched)
{
   for (const int loops : {1, 2}) {
      for (const double mass : {1., 5., 30., 95., 125., 300., 600., 649.}) {
         BOOST_TEST_MESSAGE("loops = " << loops << ", mass = " << mass);
         auto sm = make_sm(loops);
         BOOST_REQUIRE_NO_THROW(set_sm_lambda_to_match_bsm_mh(sm, mass, "hh"));

         const double lambda = sm.get_Lambdax();
         BOOST_CHECK_GT(lambda, 0.);
         BOOST_CHECK_LT(lambda, 5.);
         BOOST_CHECK_CLOSE_FRACTION(sm.get_physical().Mhh, mass, 1e-4);

         // sm is left at the λ found: recalculating gives the same mass
         const double mh = sm.get_physical().Mhh;
         sm.calculate_DRbar_masses();
         sm.solve_ewsb();
         sm.calculate_Mhh_pole();
         BOOST_CHECK_CLOSE_FRACTION(sm.get_physical().Mhh, mh, 1e-12);
      }
   }
}

BOOST_AUTO_TEST_CASE(test_deterministic)
{
   for (const double mass : {5., 125., 600.}) {
      auto sm1 = make_sm(2);
      auto sm2 = make_sm(2);
      set_sm_lambda_to_match_bsm_mh(sm1, mass, "hh");
      set_sm_lambda_to_match_bsm_mh(sm2, mass, "hh");
      BOOST_CHECK_EQUAL(sm1.get_Lambdax(), sm2.get_Lambdax());
   }
}

BOOST_AUTO_TEST_CASE(test_mass_out_of_range)
{
   // λ <= 5 gives a SM Higgs mass below about 800 GeV
   auto sm = make_sm(1);
   BOOST_CHECK_THROW(set_sm_lambda_to_match_bsm_mh(sm, 2000., "hh"),
                     std::runtime_error);
}
