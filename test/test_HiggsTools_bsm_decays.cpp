#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_HiggsTools_bsm_decays

#include <boost/test/unit_test.hpp>

#include "decays/decay.hpp"
#include "decays/experimental_constraints.hpp"

#include "Higgs/Predictions.hpp"

#include <string>
#include <utility>

using namespace flexiblesusy;
namespace HP = Higgs::predictions;

namespace
{

NeutralHiggsEffectiveCouplings make_higgs(std::string const& name, int pdgid,
                                          double mass, CP_property cp)
{
   NeutralHiggsEffectiveCouplings h;
   h.particle = name;
   h.pdgid = pdgid;
   h.mass = mass;
   h.CP = cp;
   return h;
}

} // anonymous namespace

// Decays of a neutral Higgs boson into other Higgs bosons, φ -> φ1 φ2 and
// φ -> Z φ1, are passed to HiggsTools as partial widths and removed from
// the undetected width; decays into other BSM states stay undetected.
BOOST_AUTO_TEST_CASE(test_decays_into_higgs_bosons)
{
   auto h = make_higgs("hh(1)", 25, 125., CP_property::even);
   h.bb.second = 1.;
   auto H = make_higgs("hh(2)", 35, 600., CP_property::even);
   auto A = make_higgs("Ah(2)", 36, 400., CP_property::odd);

   // H -> h h, H -> A Z (both charge combinations of a final state are
   // summed), H -> neutralinos (stays undetected)
   const double width_hh = 0.3;
   const double width_AZ = 0.1;
   const double width_chi = 0.05;
   H.two_body_widths = {
      {{25, 25}, width_hh},
      {{23, 36}, 0.5 * width_AZ},
      {{36, 23}, 0.5 * width_AZ},
      {{1000022, 1000022}, width_chi},
   };
   // the undetected width contains all channels without an effective
   // coupling, see NeutralHiggsEffectiveCouplings::calculate_undetected_br
   H.undetectedWidth = width_hh + width_AZ + width_chi;

   // A -> Z h
   const double width_Zh = 0.2;
   A.two_body_widths = {{{25, 23}, width_Zh}};
   A.undetectedWidth = width_Zh;

   EffectiveCoupling_list list;
   list.push_back(std::move(h));
   list.push_back(std::move(H));
   list.push_back(std::move(A));

   HP::Predictions pred;
   fill_higgstools_predictions(pred, list, {});

   auto const& pH = pred.particle("hh(2)");
   const double width_H = pH.totalWidth();
   BOOST_CHECK_CLOSE_FRACTION(pH.br("hh(1)", "hh(1)"), width_hh / width_H,
                              1e-12);
   BOOST_CHECK_CLOSE_FRACTION(pH.br(HP::ChainDecay::Z, "Ah(2)"),
                              width_AZ / width_H, 1e-12);
   BOOST_CHECK_CLOSE_FRACTION(pH.br("Undetected", "Undetected"),
                              width_chi / width_H, 1e-12);
   // nothing is counted twice: the total width is the sum of these
   BOOST_CHECK_CLOSE_FRACTION(width_H, width_hh + width_AZ + width_chi, 1e-12);

   auto const& pA = pred.particle("Ah(2)");
   BOOST_CHECK_CLOSE_FRACTION(pA.br(HP::ChainDecay::Z, "hh(1)"), 1., 1e-12);
   BOOST_CHECK_SMALL(pA.br("Undetected", "Undetected"), 1e-15);
}
