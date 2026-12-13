#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_SM_observable_problems

#include <boost/test/unit_test.hpp>

#include "SM_input_parameters.hpp"
#include "SM_mass_eigenstates.hpp"
#include "SM_observables.hpp"
#include "config.h"
#include "lowe.h"
#include "observable_problems_format.hpp"
#include "observable_problems_format_slha.hpp"
#include "observables/l_to_l_conversion/settings.hpp"
#include "physical_input.hpp"
#include "spectrum_generator_settings.hpp"
#include "test_SM.hpp"

#include <iterator>
#include <string>
#include <vector>

BOOST_AUTO_TEST_CASE( test_non_perturbative_running )
{
   softsusy::QedQcd qedqcd;
   flexiblesusy::Physical_input physical_input;
   flexiblesusy::SM_input_parameters input;
   flexiblesusy::SM_mass_eigenstates sm;
   flexiblesusy::Spectrum_generator_settings settings;
   const double scale = 0.0;

   setup_SM_const(sm, input);

#if defined(ENABLE_FEYNARTS) && defined(ENABLE_FORMCALC)
   flexiblesusy::LToLConversion_settings ltolconversion_settings;
   const auto obs = flexiblesusy::calculate_observables(sm, qedqcd, ltolconversion_settings, physical_input, settings, scale);
#else
   const auto obs = flexiblesusy::calculate_observables(sm, qedqcd, physical_input, settings, scale);
#endif

   const auto op = obs.problems;

   // BOOST_CHECK(op.have_problem());
   // BOOST_TEST_MESSAGE(op);
}

BOOST_AUTO_TEST_CASE(test_failed_running_to_scale)
{
   const softsusy::QedQcd qedqcd;
   const flexiblesusy::Physical_input physical_input;
   flexiblesusy::SM_input_parameters input;
   flexiblesusy::SM_mass_eigenstates sm;
   const flexiblesusy::Spectrum_generator_settings settings;
   // the large quartic coupling has a Landau pole far below this scale
   input.LambdaIN = 3.0;
   const double scale = 1e16;

   setup_SM_const(sm, input);

#if defined(ENABLE_FEYNARTS) && defined(ENABLE_FORMCALC)
   const flexiblesusy::LToLConversion_settings ltolconversion_settings;
   const auto obs = flexiblesusy::calculate_observables(
      sm, qedqcd, ltolconversion_settings, physical_input, settings, scale);
#else
   const auto obs = flexiblesusy::calculate_observables(
      sm, qedqcd, physical_input, settings, scale);
#endif

   const auto& op = obs.problems;

   BOOST_CHECK(op.have_problem());
   BOOST_CHECK(op.general.have_failed_rg_integration());
   BOOST_CHECK(!op.general.have_thrown());

   std::vector<std::string> lines;
   flexiblesusy::observable_problems::copy_problem_strings(
      op.general, std::back_inserter(lines));
   BOOST_REQUIRE_EQUAL(lines.size(), 1);
   BOOST_TEST_MESSAGE(lines.front());
   BOOST_CHECK(
      lines.front().starts_with("all observables: RG integration failed ("));
}
