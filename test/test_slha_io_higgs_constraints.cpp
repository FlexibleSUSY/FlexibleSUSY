#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_slha_io_higgs_constraints

#include <boost/test/unit_test.hpp>

#include "config.h"
#include "decays/decay.hpp"
#include "decays/flexibledecay_settings.hpp"
#include "decays/higgs_constraint_results.hpp"
#include "loop_libraries/loop_library.hpp"
#include "slha_io.hpp"

#include <array>
#include <optional>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

using namespace flexiblesusy;

namespace
{

using Effc_block = std::vector<std::tuple<int, int, int, double, std::string>>;

constexpr std::array<const char*, 6> all_blocks{"EFFHIGGSCOUPLINGS",
                                                "NORMALIZEDEFFHIGGSCOUPLINGS",
                                                "IMNORMALIZEDEFFHIGGSCOUPLINGS",
                                                "HIGGSSIGNALS",
                                                "HIGGSBOUNDS",
                                                "LILITH"};

FlexibleDecay_settings make_settings(bool print_effc, bool normalized_effc)
{
   FlexibleDecay_settings settings;
   settings.set(FlexibleDecay_settings::print_effc_block, print_effc ? 1. : 0.);
   settings.set(FlexibleDecay_settings::calculate_normalized_effc,
                normalized_effc ? 1. : 0.);
   return settings;
}

NeutralHiggsEffectiveCouplings make_higgs(std::string const& name, int pdgid,
                                          CP_property cp)
{
   NeutralHiggsEffectiveCouplings effc;
   effc.particle = name;
   effc.pdgid = pdgid;
   effc.CP = cp;
   effc.width_sm = 4e-3;
   effc.bb = {"hbb", {1.1, 0.2}};
   return effc;
}

std::string to_string(SLHA_io const& slha_io)
{
   std::ostringstream ostr;
   slha_io.write_to_stream(ostr);
   return ostr.str();
}

/// selects a loop library for the loop-induced decays, if there is one;
/// Loop_library::set() takes effect only once per process
struct Select_loop_library {
   Select_loop_library()
   {
#if defined(ENABLE_COLLIER)
      Loop_library::set(1);
#elif defined(ENABLE_LOOPTOOLS)
      Loop_library::set(2);
#else
      Loop_library::set(0);
#endif
   }
};

} // anonymous namespace

BOOST_GLOBAL_FIXTURE(Select_loop_library);

BOOST_AUTO_TEST_CASE(test_nothing_given_nothing_written)
{
   SLHA_io slha_io;
   slha_io.set_higgs_couplings_and_constraints(
      Effc_block{}, EffectiveCoupling_list{}, std::nullopt, {}, std::nullopt,
      make_settings(false, false));

   for (auto const& block : all_blocks) {
      BOOST_CHECK_MESSAGE(!slha_io.block_exists(block), block);
   }
}

/// The results of HiggsTools and Lilith are written whenever they are
/// given, independent of the settings and of the loop library.
BOOST_AUTO_TEST_CASE(test_constraint_results_written)
{
   const SignalResult hs{159, 125.09, 151.5, 152.5, 0.9, 0.8};
   const SignalResult lilith{66, 125.09, 40.5, 41.5, 0.7, 0.6};
   const std::vector<HiggsBoundsLimit> hb{{25, 0.62, 1.07, "LHC8 [HW,HZ]>[bb]"},
                                          {35, 0.1, 0.2, "LHC13 [H]>[tautau]"}};

   SLHA_io slha_io;
   slha_io.set_higgs_couplings_and_constraints(
      Effc_block{}, EffectiveCoupling_list{}, hs, hb, lilith,
      make_settings(false, false));

   BOOST_REQUIRE(slha_io.block_exists("HIGGSSIGNALS"));
   BOOST_REQUIRE(slha_io.block_exists("HIGGSBOUNDS"));
   BOOST_REQUIRE(slha_io.block_exists("LILITH"));
   BOOST_CHECK_EQUAL(slha_io.read_entry("HIGGSSIGNALS", 1), 159.);
   BOOST_CHECK_CLOSE_FRACTION(slha_io.read_entry("HIGGSSIGNALS", 2), 151.5,
                              1e-8);
   BOOST_CHECK_CLOSE_FRACTION(slha_io.read_entry("HIGGSSIGNALS", 3), 152.5,
                              1e-8);
   BOOST_CHECK_CLOSE_FRACTION(slha_io.read_entry("LILITH", 2), 40.5, 1e-8);
   BOOST_CHECK_CLOSE_FRACTION(slha_io.read_entry("LILITH", 5), 0.6, 1e-8);

   const std::string out = to_string(slha_io);
   BOOST_CHECK(out.find("LHC8 [HW,HZ]>[bb]") != std::string::npos);
   BOOST_CHECK(out.find("LHC13 [H]>[tautau]") != std::string::npos);
   BOOST_CHECK(out.find("SM 𝜒² for mh = 125.090000 GeV") != std::string::npos);

   for (auto const& block : {"EFFHIGGSCOUPLINGS", "NORMALIZEDEFFHIGGSCOUPLINGS",
                             "IMNORMALIZEDEFFHIGGSCOUPLINGS"}) {
      BOOST_CHECK_MESSAGE(!slha_io.block_exists(block), block);
   }
}

/// The blocks of the effective couplings follow the settings and need a
/// loop library for the loop-induced decays; the imaginary parts are
/// written only if there is a state that is not CP-even.
BOOST_AUTO_TEST_CASE(test_effective_coupling_blocks)
{
   const Effc_block effc_block{{25, 5, -5, 1.2e-2, "hh-bbar-b"}};

   EffectiveCoupling_list cp_even;
   cp_even.push_back(make_higgs("hh", 25, CP_property::even));

   EffectiveCoupling_list with_cp_odd = cp_even;
   with_cp_odd.push_back(make_higgs("Ah", 36, CP_property::odd));

   const bool loop_decays = loop_library_for_loop_decays();
   BOOST_TEST_MESSAGE(
      "loop library for the loop-induced decays: " << loop_decays);

   {
      SLHA_io slha_io;
      slha_io.set_higgs_couplings_and_constraints(
         effc_block, cp_even, std::nullopt, {}, std::nullopt,
         make_settings(true, true));
      BOOST_CHECK_EQUAL(slha_io.block_exists("EFFHIGGSCOUPLINGS"), loop_decays);
      BOOST_CHECK_EQUAL(slha_io.block_exists("NORMALIZEDEFFHIGGSCOUPLINGS"),
                        loop_decays);
      // only CP-even states: no imaginary parts to write
      BOOST_CHECK(!slha_io.block_exists("IMNORMALIZEDEFFHIGGSCOUPLINGS"));
   }

   {
      SLHA_io slha_io;
      slha_io.set_higgs_couplings_and_constraints(
         effc_block, with_cp_odd, std::nullopt, {}, std::nullopt,
         make_settings(true, true));
      BOOST_CHECK_EQUAL(slha_io.block_exists("IMNORMALIZEDEFFHIGGSCOUPLINGS"),
                        loop_decays);
   }

   {
      // switched off in the settings
      SLHA_io slha_io;
      slha_io.set_higgs_couplings_and_constraints(
         effc_block, with_cp_odd, std::nullopt, {}, std::nullopt,
         make_settings(false, false));
      for (auto const& block :
           {"EFFHIGGSCOUPLINGS", "NORMALIZEDEFFHIGGSCOUPLINGS",
            "IMNORMALIZEDEFFHIGGSCOUPLINGS"}) {
         BOOST_CHECK_MESSAGE(!slha_io.block_exists(block), block);
      }
   }
}
