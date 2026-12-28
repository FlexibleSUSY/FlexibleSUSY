#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_HiggsTools_datasets

#include <boost/test/unit_test.hpp>

#include "decays/decay.hpp"
#include "decays/experimental_constraints.hpp"
#include "decays/higgs_constraint_results.hpp"
#include "error.hpp"
#include "physical_input.hpp"

#include <chrono>
#include <cstdlib>
#include <optional>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

using namespace flexiblesusy;

namespace
{

/// SM-like Higgs boson, with the bottom coupling scaled by kb
EffectiveCoupling_list make_higgs(double kb)
{
   NeutralHiggsEffectiveCouplings h;
   h.particle = "hh(1)";
   h.pdgid = 25;
   h.mass = 125.09;
   h.width = 4.1e-3;
   h.CP = CP_property::even;
   h.gamgam.second = 1.;
   h.Zgam.second = 1.;
   h.gg.second = 1.;
   h.ZZ.second = 1.;
   h.WW.second = 1.;
   h.tt.second = 1.;
   h.cc.second = 1.;
   h.bb.second = kb;
   h.tautau.second = 1.;
   h.mumu.second = 1.;
   h.lam = 1.;

   EffectiveCoupling_list list;
   list.push_back(std::move(h));
   return list;
}

std::string get_env(const char* name)
{
   const char* value = std::getenv(name);
   return value != nullptr ? value : "";
}

using HB_result = std::vector<HiggsBoundsLimit>;

struct Result {
   std::optional<SignalResult> hs;
   HB_result hb;
   double seconds{};
};

Result run_higgstools(double kb, std::string const& hb_dataset,
                      std::string const& hs_dataset)
{
   const auto start = std::chrono::steady_clock::now();
   auto [hs, hb] =
      call_higgstools(make_higgs(kb), Physical_input(), hb_dataset, hs_dataset);
   const auto stop = std::chrono::steady_clock::now();
   return {hs, hb, std::chrono::duration<double>(stop - start).count()};
}

void check_equal(Result const& a, Result const& b)
{
   BOOST_REQUIRE(a.hs.has_value());
   BOOST_REQUIRE(b.hs.has_value());
   BOOST_CHECK_EQUAL(a.hs->ndof, b.hs->ndof);
   BOOST_CHECK_EQUAL(a.hs->chi2BSM, b.hs->chi2BSM);
   BOOST_CHECK_EQUAL(a.hs->chi2SM, b.hs->chi2SM);
   BOOST_CHECK_EQUAL(a.hs->pval1d, b.hs->pval1d);
   BOOST_CHECK_EQUAL(a.hs->pval2d, b.hs->pval2d);
   BOOST_REQUIRE_EQUAL(a.hb.size(), b.hb.size());
   for (std::size_t i = 0; i < a.hb.size(); ++i) {
      BOOST_CHECK(a.hb[i] == b.hb[i]);
   }
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_no_higgsbounds_dataset)
{
   BOOST_CHECK_THROW(run_higgstools(1., "", ""), SetupError);
}

// The datasets aren't part of FlexibleSUSY. Run with
// HIGGSBOUNDS_DATASET=/path/to/HBDataSet
// HIGGSSIGNALS_DATASET=/path/to/HSDataSet
BOOST_AUTO_TEST_CASE(test_repeated_calls)
{
   const std::string hb_dataset = get_env("HIGGSBOUNDS_DATASET");
   const std::string hs_dataset = get_env("HIGGSSIGNALS_DATASET");

   if (hb_dataset.empty() || hs_dataset.empty()) {
      BOOST_TEST_MESSAGE("HIGGSBOUNDS_DATASET or HIGGSSIGNALS_DATASET not set, "
                         "skipping the test with datasets");
      return;
   }

   const auto first = run_higgstools(1., hb_dataset, hs_dataset);
   const auto other = run_higgstools(1.5, hb_dataset, hs_dataset);
   const auto again = run_higgstools(1., hb_dataset, hs_dataset);

   BOOST_TEST_MESSAGE("call_higgstools: first call "
                      << first.seconds << " s, second call " << other.seconds
                      << " s, third call " << again.seconds << " s");

   // the loaded datasets don't keep anything of the previous predictions
   check_equal(first, again);

   BOOST_REQUIRE(other.hs.has_value());
   BOOST_CHECK_GT(other.hs->chi2BSM, first.hs->chi2BSM);
   BOOST_CHECK_EQUAL(other.hs->chi2SM, first.hs->chi2SM);
}

BOOST_AUTO_TEST_CASE(test_no_dataset_for_separate_calls)
{
   BOOST_CHECK_THROW(call_higgsbounds(make_higgs(1.), ""), SetupError);
   BOOST_CHECK_THROW(call_higgsbounds(make_higgs(1.), "/nonexistent"),
                     SetupError);
   BOOST_CHECK_THROW(call_higgssignals(make_higgs(1.), Physical_input(), ""),
                     SetupError);
   BOOST_CHECK_THROW(
      call_higgssignals(make_higgs(1.), Physical_input(), "/nonexistent"),
      SetupError);
}

BOOST_AUTO_TEST_CASE(test_separate_calls_as_combined)
{
   const std::string hb_dataset = get_env("HIGGSBOUNDS_DATASET");
   const std::string hs_dataset = get_env("HIGGSSIGNALS_DATASET");

   if (hb_dataset.empty() || hs_dataset.empty()) {
      BOOST_TEST_MESSAGE("HIGGSBOUNDS_DATASET or HIGGSSIGNALS_DATASET not set, "
                         "skipping the test with datasets");
      return;
   }

   for (const double kb : {1., 1.5}) {
      const auto combined = run_higgstools(kb, hb_dataset, hs_dataset);
      Result separate;
      separate.hb = call_higgsbounds(make_higgs(kb), hb_dataset);
      separate.hs =
         call_higgssignals(make_higgs(kb), Physical_input(), hs_dataset);
      check_equal(combined, separate);
   }
}
