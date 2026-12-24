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
#define BOOST_TEST_MODULE test_CMSSMCPV_mw_calculation

#include <boost/test/unit_test.hpp>

#include <tuple>

#include "CMSSMCPV_input_parameters.hpp"
#include "CMSSMCPV_two_scale_model.hpp"
#include "CMSSMCPV_two_scale_spectrum_generator.hpp"
#include "CMSSM_input_parameters.hpp"
#include "CMSSM_two_scale_model.hpp"
#include "CMSSM_two_scale_spectrum_generator.hpp"
#include "lowe.h"
#include "spectrum_generator_settings.hpp"

using namespace flexiblesusy;

/**
 * In the CMSSMCPV the neutral Goldstone boson is a member of the Higgs
 * multiplet.  The Higgs getters used in the W mass prediction must
 * leave it out, wherever it is in the multiplet.
 */
BOOST_AUTO_TEST_CASE(test_Higgs_masses_without_Goldstone)
{
   CMSSMCPV<Two_scale> model;
   model.get_physical().Mhh << 88., 125., 860., 870.;

   // tree-level masses in the multiplet: mh < MZ (= Goldstone)
   model.set_g1(0.46);
   model.set_g2(0.64);
   model.set_vd(25.);
   model.set_vu(242.);
   model.set_Mu(500.);
   model.set_BMu(5e4);
   model.solve_ewsb_tree_level();
   model.calculate_DRbar_masses();

   const auto mh_sorted = model.get_Mhh();
   BOOST_REQUIRE_LT(mh_sorted(0), 0.999 * model.get_MVZ());
   BOOST_CHECK_CLOSE_FRACTION(mh_sorted(1), model.get_MVZ(), 1e-8);

   BOOST_CHECK_EQUAL(model.get_MHiggs()(0), mh_sorted(0));
   BOOST_CHECK_EQUAL(model.get_MHiggs()(1), mh_sorted(2));
   BOOST_CHECK_EQUAL(model.get_MHiggs_pole()(0), 125.);
   BOOST_CHECK_EQUAL(model.get_MHiggs_pole()(1), 860.);

   model.reorder_DRbar_masses();
   BOOST_CHECK_CLOSE_FRACTION(model.get_Mhh(0), model.get_MVZ(), 1e-8);
   BOOST_CHECK_EQUAL(model.get_MHiggs()(0), mh_sorted(0));
}

/**
 * Without CP-violating phases the CMSSMCPV is the CMSSM.  The Higgs
 * masses are calculated at 1-loop level and the running at 2-loop level,
 * because the CMSSMCPV has no higher-order corrections to them.
 */
BOOST_AUTO_TEST_CASE(test_CP_conserving_limit)
{
   const double precision = 1e-7;

   Spectrum_generator_settings settings;
   settings.set(Spectrum_generator_settings::precision, precision);
   settings.set(Spectrum_generator_settings::pole_mass_loop_order, 1);
   settings.set(Spectrum_generator_settings::ewsb_loop_order, 1);
   settings.set(Spectrum_generator_settings::beta_loop_order, 2);

   const softsusy::QedQcd qedqcd;

   CMSSM_input_parameters input;
   input.m0 = 500.;
   input.m12 = 500.;
   input.TanBeta = 10.;
   input.SignMu = 1;
   input.Azero = 0.;

   CMSSMCPV_input_parameters input_cpv;
   input_cpv.m0 = input.m0;
   input_cpv.m12 = input.m12;
   input_cpv.TanBeta = input.TanBeta;
   input_cpv.CosPhiMu = 1;
   input_cpv.Azero = input.Azero;

   CMSSM_spectrum_generator<Two_scale> generator;
   generator.set_settings(settings);
   generator.run(qedqcd, input);

   CMSSMCPV_spectrum_generator<Two_scale> generator_cpv;
   generator_cpv.set_settings(settings);
   generator_cpv.run(qedqcd, input_cpv);

   BOOST_REQUIRE(!generator.get_problems().have_problem());
   BOOST_REQUIRE(!generator_cpv.get_problems().have_problem());

   const auto model = std::get<0>(generator.get_models());
   const auto model_cpv = std::get<0>(generator_cpv.get_models());

   BOOST_CHECK_CLOSE_FRACTION(model_cpv.get_g1(), model.get_g1(), 1e-6);
   BOOST_CHECK_CLOSE_FRACTION(model_cpv.get_g2(), model.get_g2(), 1e-6);
   BOOST_CHECK_CLOSE_FRACTION(model_cpv.get_physical().MVWm,
                              model.get_physical().MVWm, 1e-6);
   BOOST_CHECK_CLOSE_FRACTION(model_cpv.get_physical().Mhh(1),
                              model.get_physical().Mhh(0), 1e-6);
}
