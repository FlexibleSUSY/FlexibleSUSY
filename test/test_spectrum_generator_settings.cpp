#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_spectrum_generator_settings

#include <boost/test/unit_test.hpp>
#include "spectrum_generator_settings.hpp"
#include "error.hpp"

#include <limits>

#include <string>

using namespace flexiblesusy;

BOOST_AUTO_TEST_CASE( test_get )
{
   Spectrum_generator_settings s;
   const auto es = s.get();

   BOOST_REQUIRE_EQUAL(Spectrum_generator_settings::NUMBER_OF_OPTIONS, es.size());

   for (int i = 0; i < Spectrum_generator_settings::NUMBER_OF_OPTIONS; i++) {
      BOOST_CHECK_EQUAL(s.get(static_cast<Spectrum_generator_settings::Settings>(i)), es(i));
   }
}

BOOST_AUTO_TEST_CASE( test_set )
{
   const int N = Spectrum_generator_settings::NUMBER_OF_OPTIONS;
   Spectrum_generator_settings::Settings_t es = Spectrum_generator_settings::Settings_t::Random(N);

   BOOST_REQUIRE_EQUAL(Spectrum_generator_settings::NUMBER_OF_OPTIONS, es.size());

   Spectrum_generator_settings s;
   s.set(es);

   for (int i = 0; i < Spectrum_generator_settings::NUMBER_OF_OPTIONS; i++) {
      BOOST_CHECK_EQUAL(s.get(static_cast<Spectrum_generator_settings::Settings>(i)), es(i));
   }
}

BOOST_AUTO_TEST_CASE( test_set_invalid )
{
   Spectrum_generator_settings s;

   // 0 [double > 0]
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::precision, 1e-4));
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::precision,  0.0), flexiblesusy::Error);
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::precision, -1.0), flexiblesusy::Error);

   // 1 [int]
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::max_iterations, 0));
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::max_iterations, 100));
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::max_iterations,  100.1), flexiblesusy::Error);
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::max_iterations, -100.0), flexiblesusy::Error);

   // 2 [int]
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::solver, 0));
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::solver, 1));
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::solver, 2));
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::solver, -1), flexiblesusy::Error);
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::solver, 0.1), flexiblesusy::Error);

   // 3 [bool]
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::calculate_sm_masses, 0));
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::calculate_sm_masses, 1));
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::calculate_sm_masses, 2), flexiblesusy::Error);
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::calculate_sm_masses, -1), flexiblesusy::Error);
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::calculate_sm_masses, 0.1), flexiblesusy::Error);

   // 4 [int]
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::pole_mass_loop_order, 0));
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::pole_mass_loop_order, 1));
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::pole_mass_loop_order, 2));
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::pole_mass_loop_order, -1), flexiblesusy::Error);
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::pole_mass_loop_order, 0.1), flexiblesusy::Error);

   // 5 [int]
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::ewsb_loop_order, 0));
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::ewsb_loop_order, 1));
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::ewsb_loop_order, 2));
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::ewsb_loop_order, -1), flexiblesusy::Error);
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::ewsb_loop_order, 0.1), flexiblesusy::Error);

   // 6 [int]
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::beta_loop_order, 0));
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::beta_loop_order, 1));
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::beta_loop_order, 2));
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::beta_loop_order, -1), flexiblesusy::Error);
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::beta_loop_order, 0.1), flexiblesusy::Error);

   // 7 [int]
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::threshold_corrections_loop_order, 0));
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::threshold_corrections_loop_order, 1));
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::threshold_corrections_loop_order, 2));
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::threshold_corrections_loop_order, -1), flexiblesusy::Error);
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::threshold_corrections_loop_order, 0.1), flexiblesusy::Error);

   // 8 [bool]
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::higgs_2loop_correction_at_as, 0));
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::higgs_2loop_correction_at_as, 1));
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::higgs_2loop_correction_at_as, 2), flexiblesusy::Error);
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::higgs_2loop_correction_at_as, -1), flexiblesusy::Error);
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::higgs_2loop_correction_at_as, 0.1), flexiblesusy::Error);

   // 9 [bool]
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::higgs_2loop_correction_ab_as, 0));
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::higgs_2loop_correction_ab_as, 1));
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::higgs_2loop_correction_ab_as, 2), flexiblesusy::Error);
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::higgs_2loop_correction_ab_as, -1), flexiblesusy::Error);
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::higgs_2loop_correction_ab_as, 0.1), flexiblesusy::Error);

   // 10 [bool]
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::higgs_2loop_correction_at_at, 0));
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::higgs_2loop_correction_at_at, 1));
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::higgs_2loop_correction_at_at, 2), flexiblesusy::Error);
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::higgs_2loop_correction_at_at, -1), flexiblesusy::Error);
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::higgs_2loop_correction_at_at, 0.1), flexiblesusy::Error);

   // 11 [bool]
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::higgs_2loop_correction_atau_atau, 0));
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::higgs_2loop_correction_atau_atau, 1));
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::higgs_2loop_correction_atau_atau, 2), flexiblesusy::Error);
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::higgs_2loop_correction_atau_atau, -1), flexiblesusy::Error);
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::higgs_2loop_correction_atau_atau, 0.1), flexiblesusy::Error);

   // 12 [bool]
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::force_output, 0));
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::force_output, 1));
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::force_output, 2), flexiblesusy::Error);
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::force_output, -1), flexiblesusy::Error);
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::force_output, 0.1), flexiblesusy::Error);

   // 13 [int]
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::top_pole_qcd_corrections, 0));
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::top_pole_qcd_corrections, 1));
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::top_pole_qcd_corrections, 2));
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::top_pole_qcd_corrections, -1), flexiblesusy::Error);
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::top_pole_qcd_corrections, 0.1), flexiblesusy::Error);

   // 14 [double > 0]
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::beta_zero_threshold, 1e-4));
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::beta_zero_threshold, 0.0));
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::beta_zero_threshold, -1.0), flexiblesusy::Error);

   // 15 [bool]
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::calculate_observables, 0));
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::calculate_observables, 1));
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::calculate_observables, 2), flexiblesusy::Error);
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::calculate_observables, -1), flexiblesusy::Error);
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::calculate_observables, 0.1), flexiblesusy::Error);

   // 16 [bool]
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::force_positive_masses, 0));
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::force_positive_masses, 1));
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::force_positive_masses, 2), flexiblesusy::Error);
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::force_positive_masses, -1), flexiblesusy::Error);
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::force_positive_masses, 0.1), flexiblesusy::Error);

   // 17 [double > 0]
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::pole_mass_scale, 1000));
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::pole_mass_scale, 0.0));
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::pole_mass_scale, -1.0), flexiblesusy::Error);

   // 18 [double > 0]
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::eft_pole_mass_scale, 1000));
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::eft_pole_mass_scale, 0.0));
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::eft_pole_mass_scale, -1.0), flexiblesusy::Error);

   // 19 [double > 0]
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::eft_matching_scale, 1000));
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::eft_matching_scale, 0.0));
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::eft_matching_scale, -1.0), flexiblesusy::Error);

   // 20 [int]
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::eft_matching_loop_order_up, 0));
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::eft_matching_loop_order_up, 1));
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::eft_matching_loop_order_up, 2));
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::eft_matching_loop_order_up, -1), flexiblesusy::Error);
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::eft_matching_loop_order_up, 0.1), flexiblesusy::Error);

   // 21 [int]
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::eft_matching_loop_order_down, 0));
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::eft_matching_loop_order_down, 1));
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::eft_matching_loop_order_down, 2));
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::eft_matching_loop_order_down, -1), flexiblesusy::Error);
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::eft_matching_loop_order_down, 0.1), flexiblesusy::Error);

   // 22 [int]
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::eft_higgs_index, 0));
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::eft_higgs_index, 1));
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::eft_higgs_index, 2));
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::eft_higgs_index, -1), flexiblesusy::Error);
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::eft_higgs_index, 0.1), flexiblesusy::Error);

   // 23 [bool]
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::calculate_bsm_masses, 0));
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::calculate_bsm_masses, 1));
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::calculate_bsm_masses, 2), flexiblesusy::Error);
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::calculate_bsm_masses, -1), flexiblesusy::Error);
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::calculate_bsm_masses, 0.1), flexiblesusy::Error);

   // 24 [int]
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::threshold_corrections, 0));
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::threshold_corrections, 1));
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::threshold_corrections, 2));
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::threshold_corrections, -1), flexiblesusy::Error);
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::threshold_corrections, 0.1), flexiblesusy::Error);

   // 25 [int]
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::higgs_3loop_ren_scheme_atb_as2, 0));
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::higgs_3loop_ren_scheme_atb_as2, 1));
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::higgs_3loop_ren_scheme_atb_as2, 2));
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::higgs_3loop_ren_scheme_atb_as2, 3), flexiblesusy::Error);
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::higgs_3loop_ren_scheme_atb_as2, -1), flexiblesusy::Error);
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::higgs_3loop_ren_scheme_atb_as2, 0.1), flexiblesusy::Error);

   // 26 [bool]
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::higgs_3loop_correction_at_as2, 0));
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::higgs_3loop_correction_at_as2, 1));
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::higgs_3loop_correction_at_as2, 2), flexiblesusy::Error);
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::higgs_3loop_correction_at_as2, -1), flexiblesusy::Error);
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::higgs_3loop_correction_at_as2, 0.1), flexiblesusy::Error);

   // 27 [bool]
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::higgs_3loop_correction_ab_as2, 0));
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::higgs_3loop_correction_ab_as2, 1));
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::higgs_3loop_correction_ab_as2, 2), flexiblesusy::Error);
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::higgs_3loop_correction_ab_as2, -1), flexiblesusy::Error);
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::higgs_3loop_correction_ab_as2, 0.1), flexiblesusy::Error);

   // 28 [bool]
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::higgs_3loop_correction_at2_as, 0));
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::higgs_3loop_correction_at2_as, 1));
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::higgs_3loop_correction_at2_as, 2), flexiblesusy::Error);
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::higgs_3loop_correction_at2_as, -1), flexiblesusy::Error);
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::higgs_3loop_correction_at2_as, 0.1), flexiblesusy::Error);

   // 29 [bool]
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::higgs_3loop_correction_at3, 0));
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::higgs_3loop_correction_at3, 1));
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::higgs_3loop_correction_at3, 2), flexiblesusy::Error);
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::higgs_3loop_correction_at3, -1), flexiblesusy::Error);
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::higgs_3loop_correction_at3, 0.1), flexiblesusy::Error);

   // 30 [bool]
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::higgs_4loop_correction_at_as3, 0));
   BOOST_CHECK_NO_THROW(s.set(Spectrum_generator_settings::higgs_4loop_correction_at_as3, 1));
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::higgs_4loop_correction_at_as3, 2), flexiblesusy::Error);
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::higgs_4loop_correction_at_as3, -1), flexiblesusy::Error);
   BOOST_CHECK_THROW(s.set(Spectrum_generator_settings::higgs_4loop_correction_at_as3, 0.1), flexiblesusy::Error);

}

BOOST_AUTO_TEST_CASE(test_inconsistency_warnings)
{
   Spectrum_generator_settings s;

   // default settings are consistent
   BOOST_CHECK(get_inconsistency_warnings(s).empty());

   s.set(Spectrum_generator_settings::pole_mass_loop_order, 2);
   s.set(Spectrum_generator_settings::ewsb_loop_order, 2);
   BOOST_CHECK(get_inconsistency_warnings(s).empty());

   s.set(Spectrum_generator_settings::ewsb_loop_order, 1);
   const auto warnings = get_inconsistency_warnings(s);
   BOOST_REQUIRE_EQUAL(warnings.size(), 1);
   BOOST_CHECK(warnings[0].find("FlexibleSUSY[4] = 2") != std::string::npos);
   BOOST_CHECK(warnings[0].find("FlexibleSUSY[5] = 1") != std::string::npos);
}

namespace
{

/// returns whether the settings with the given pole mass and EWSB loop
/// orders give a warning for a model with the given loop orders
bool warns(int pole_order, int ewsb_order, const Higgs_loop_orders& orders)
{
   Spectrum_generator_settings s;
   s.set(Spectrum_generator_settings::pole_mass_loop_order, pole_order);
   s.set(Spectrum_generator_settings::ewsb_loop_order, ewsb_order);
   return !get_inconsistency_warnings(s, orders).empty();
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_inconsistency_warnings_available_orders)
{
   // SM with 2-, 3- and 4-loop corrections, which contain their tadpoles,
   // and 1-loop tadpoles in the EWSB conditions
   const Higgs_loop_orders sm{
      .max_tadpole_order = 1,
      .self_energy = {{true, true, true, true, true}},
      .contains_tadpoles = {{false, false, true, true, true}}};
   BOOST_CHECK(!warns(4, 4, sm));
   BOOST_CHECK(!warns(3, 2, sm));
   BOOST_CHECK(!warns(4, 1, sm));
   BOOST_CHECK(!warns(1, 3, sm));
   BOOST_CHECK(warns(2, 0, sm)); // 1-loop tadpoles missing
   BOOST_CHECK(warns(0, 1, sm)); // 1-loop self-energy missing

   // MSSM with 2-loop self-energies and tadpoles, 3-loop from Himalaya
   const Higgs_loop_orders mssm{
      .max_tadpole_order = 2,
      .self_energy = {{true, true, true, true, false}},
      .contains_tadpoles = {{false, false, false, true, false}}};
   BOOST_CHECK(!warns(3, 3, mssm));
   BOOST_CHECK(!warns(3, 2, mssm));
   BOOST_CHECK(!warns(4, 2, mssm));
   BOOST_CHECK(warns(2, 1, mssm));
   BOOST_CHECK(warns(1, 2, mssm));
   BOOST_CHECK(warns(3, 1, mssm));

   // MSSM with 2-loop corrections only: 3 and 4 are clamped to 2
   const Higgs_loop_orders mssm2l{
      .max_tadpole_order = 2,
      .self_energy = {{true, true, true, false, false}},
      .contains_tadpoles = {}};
   BOOST_CHECK(!warns(3, 4, mssm2l));
   BOOST_CHECK(warns(2, 1, mssm2l));

   // a model with 1-loop corrections only
   const Higgs_loop_orders one_loop{
      .max_tadpole_order = 1,
      .self_energy = {{true, true, false, false, false}},
      .contains_tadpoles = {}};
   BOOST_CHECK(!warns(2, 1, one_loop));
   BOOST_CHECK(!warns(1, 4, one_loop));
   BOOST_CHECK(warns(1, 0, one_loop));

   // the warning names the effective orders and the settings
   Spectrum_generator_settings s;
   s.set(Spectrum_generator_settings::pole_mass_loop_order, 3);
   s.set(Spectrum_generator_settings::ewsb_loop_order, 1);
   const auto warnings = get_inconsistency_warnings(s, mssm);
   BOOST_REQUIRE_EQUAL(warnings.size(), 1);
   BOOST_TEST_MESSAGE(warnings[0]);
   BOOST_CHECK(
      warnings[0].find(
         "with the 2-loop Higgs self-energies, but without the tadpoles") !=
      std::string::npos);
   BOOST_CHECK(warnings[0].find("(FlexibleSUSY[4] = 3, FlexibleSUSY[5] = 1)") !=
               std::string::npos);

   // tadpoles without self-energies, with the default (all orders available)
   s.set(Spectrum_generator_settings::pole_mass_loop_order, 1);
   s.set(Spectrum_generator_settings::ewsb_loop_order, 3);
   const auto warnings2 = get_inconsistency_warnings(s);
   BOOST_REQUIRE_EQUAL(warnings2.size(), 1);
   BOOST_TEST_MESSAGE(warnings2[0]);
   BOOST_CHECK(
      warnings2[0].find(
         "with the 2, 3-loop tadpoles, but without the Higgs self-energies") !=
      std::string::npos);
}

BOOST_AUTO_TEST_CASE(test_set_non_finite)
{
   Spectrum_generator_settings s;

   for (const double x : {std::numeric_limits<double>::quiet_NaN(),
                          std::numeric_limits<double>::infinity()}) {
      for (int i = 0; i < Spectrum_generator_settings::NUMBER_OF_OPTIONS; i++) {
         BOOST_CHECK_THROW(
            s.set(static_cast<Spectrum_generator_settings::Settings>(i), x),
            SetupError);
      }
   }
}
