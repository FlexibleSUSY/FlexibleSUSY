#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_HiggsTools_charged

#include <boost/test/unit_test.hpp>

#include "decays/decay.hpp"
#include "decays/experimental_constraints.hpp"
#include "error.hpp"

#include "Higgs/Predictions.hpp"

#include <vector>

using namespace flexiblesusy;
namespace HP = Higgs::predictions;

namespace
{

NeutralHiggsEffectiveCouplings make_neutral_higgs()
{
   NeutralHiggsEffectiveCouplings h;
   h.particle = "hh(1)";
   h.pdgid = 25;
   h.mass = 125.;
   h.CP = CP_property::even;
   h.bb.second = 1.;
   h.tt.second = 1.;
   h.tautau.second = 1.;
   h.WW.second = 1.;
   h.ZZ.second = 1.;
   h.gamgam.second = 1.;
   h.gg.second = 1.;
   return h;
}

ChargedHiggsInput make_singly_charged_higgs()
{
   ChargedHiggsInput Hp;
   Hp.particle = "Hpm(2)";
   Hp.pdgid = 37;
   Hp.charge = 1;
   Hp.mass = 300.;
   Hp.decays = Decays_list(37);
   Hp.decays.set_decay(4e-3, {6, -5}, "Hpm(2) -> Fu(3) bar[Fd](3)");
   Hp.decays.set_decay(1e-3, {-15, 16}, "Hpm(2) -> bar[Fe](3) Fv(3)");
   Hp.decays.set_decay(2e-4, {4, -3}, "Hpm(2) -> Fu(2) bar[Fd](2)");
   Hp.decays.set_decay(5e-4, {24, 25}, "Hpm(2) -> VWp hh(1)");
   // no HiggsTools channel: undetected
   Hp.decays.set_decay(3e-4, {1000024, 1000022}, "Hpm(2) -> Cha(1) Chi(1)");
   // negative widths are set to 0
   Hp.decays.set_decay(-1e-9, {-11, 12}, "Hpm(2) -> bar[Fe](1) Fv(1)");

   Hp.br_t_to_Hb = 0.;
   Hp.kappa_t = 1.;
   Hp.kappa_b = 0.5;
   Hp.g_cs = {0.1, 0.2};
   Hp.g_ud = {0.05, 0.};
   Hp.cxn_vbf.lhc13 = 0.3;
   Hp.cxn_W.lhc13 = 0.02;
   Hp.cxn_Z.lhc8 = 0.01;
   Hp.lep_pair_ratio = 0.9;
   Hp.cxn_pair.lhc13 = 0.004;
   Hp.neutral_partners = {{"hh(1)", 0.8}};
   return Hp;
}

ChargedHiggsInput make_doubly_charged_higgs()
{
   ChargedHiggsInput Hpp;
   Hpp.particle = "Hppmm";
   Hpp.pdgid = 61;
   Hpp.charge = 2;
   Hpp.mass = 400.;
   Hpp.decays = Decays_list(61);
   Hpp.decays.set_decay(1e-2, {-11, -11}, "Hppmm -> bar[Fe](1) bar[Fe](1)");
   Hpp.decays.set_decay(2e-2, {-13, -11}, "Hppmm -> bar[Fe](1) bar[Fe](2)");
   Hpp.decays.set_decay(3e-2, {24, 24}, "Hppmm -> VWp VWp");
   Hpp.decays.set_decay(4e-2, {24, 37}, "Hppmm -> VWp Hpm(2)");
   Hpp.cxn_pair.lhc13 = 0.05;
   Hpp.charged_partners = {{"Hpm(2)", {0.01, 0.07, 0.08, 0.09}}};
   return Hpp;
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_singly_charged_higgs)
{
   EffectiveCoupling_list neutral;
   neutral.push_back(make_neutral_higgs());
   const std::vector<ChargedHiggsInput> charged{make_singly_charged_higgs()};

   HP::Predictions pred;
   const auto name_to_pdg = fill_higgstools_predictions(pred, neutral, charged);

   BOOST_CHECK_EQUAL(name_to_pdg.at("hh(1)"), 25);
   BOOST_CHECK_EQUAL(name_to_pdg.at("Hpm(2)"), 37);

   const auto& Hp = pred.particle("Hpm(2)");
   BOOST_CHECK(Hp.charge() == HP::ECharge::single);
   BOOST_CHECK_EQUAL(Hp.mass(), 300.);

   // decays
   const double width = 4e-3 + 1e-3 + 2e-4 + 5e-4 + 3e-4;
   BOOST_CHECK_CLOSE_FRACTION(Hp.totalWidth(), width, 1e-12);
   BOOST_CHECK_CLOSE_FRACTION(Hp.br(HP::Decay::tb), 4e-3 / width, 1e-12);
   BOOST_CHECK_CLOSE_FRACTION(Hp.br(HP::Decay::taunu), 1e-3 / width, 1e-12);
   BOOST_CHECK_CLOSE_FRACTION(Hp.br(HP::Decay::cs), 2e-4 / width, 1e-12);
   BOOST_CHECK_CLOSE_FRACTION(Hp.br(HP::ChainDecay::W, "hh(1)"), 5e-4 / width,
                              1e-12);
   BOOST_CHECK_CLOSE_FRACTION(Hp.br("Undetected", "Undetected"), 3e-4 / width,
                              1e-12);
   BOOST_CHECK_EQUAL(Hp.br(HP::Decay::enu), 0.);

   // production
   namespace C = HP::EffectiveCouplingCxns;
   const auto LHC13 = HP::Collider::LHC13;
   const double Hpmtb = C::ppHpmtb(LHC13, 300., 1., 0.5, 0.);
   BOOST_CHECK_GT(Hpmtb, 0.);
   BOOST_CHECK_CLOSE_FRACTION(Hp.cxn(LHC13, HP::Production::Hpmtb), Hpmtb,
                              1e-12);
   BOOST_CHECK_EQUAL(Hp.cxn(LHC13, HP::Production::brtHpb), 0.);

   const double qqHpm =
      C::csHp(LHC13, 300., 0.1, 0.2) + C::csHm(LHC13, 300., 0.1, 0.2) +
      C::udHp(LHC13, 300., 0.05, 0.) + C::udHm(LHC13, 300., 0.05, 0.);
   BOOST_CHECK_GT(qqHpm, 0.);
   BOOST_CHECK_CLOSE_FRACTION(Hp.cxn(LHC13, HP::Production::qqHpm), qqHpm,
                              1e-12);
   BOOST_CHECK_CLOSE_FRACTION(Hp.cxn(LHC13, HP::Production::csHpgam),
                              C::csHpgam(LHC13, 300., 0.1, 0.2), 1e-12);
   BOOST_CHECK_EQUAL(Hp.cxn(LHC13, HP::Production::cbHmgam), 0.);

   BOOST_CHECK_EQUAL(Hp.cxn(LHC13, HP::Production::vbfHpm), 0.3);
   BOOST_CHECK_EQUAL(Hp.cxn(LHC13, HP::Production::HpmW), 0.02);
   BOOST_CHECK_EQUAL(Hp.cxn(HP::Collider::LHC8, HP::Production::HpmZ), 0.01);
   BOOST_CHECK_EQUAL(Hp.cxn(LHC13, HP::Production::HpmZ), 0.);
   BOOST_CHECK_EQUAL(Hp.cxn(LHC13, HP::Production::pair), 0.004);
   BOOST_CHECK_EQUAL(Hp.cxn(HP::Collider::LEP, HP::Production::pair), 0.9);

   // pp -> H± φ
   BOOST_CHECK_CLOSE_FRACTION(pred.bsmPairCxn(LHC13, "Hpm(2)", "hh(1)"),
                              C::ppHpmPhi(LHC13, 300., 125., 0.8), 1e-12);
}

BOOST_AUTO_TEST_CASE(test_top_decay_to_charged_higgs)
{
   auto Hp = make_singly_charged_higgs();
   Hp.mass = 120.;
   Hp.br_t_to_Hb = 0.01;

   HP::Predictions pred;
   fill_higgstools_predictions(pred, {}, {Hp});

   for (const auto coll : {HP::Collider::LHC8, HP::Collider::LHC13}) {
      BOOST_CHECK_EQUAL(
         pred.particle("Hpm(2)").cxn(coll, HP::Production::brtHpb), 0.01);
   }
   BOOST_CHECK_CLOSE_FRACTION(pred.brTopWb(), 0.99, 1e-12);
}

BOOST_AUTO_TEST_CASE(test_doubly_charged_higgs)
{
   const std::vector<ChargedHiggsInput> charged{make_doubly_charged_higgs(),
                                                make_singly_charged_higgs()};

   HP::Predictions pred;
   const auto name_to_pdg = fill_higgstools_predictions(pred, {}, charged);
   BOOST_CHECK_EQUAL(name_to_pdg.at("Hppmm"), 61);

   const auto& Hpp = pred.particle("Hppmm");
   BOOST_CHECK(Hpp.charge() == HP::ECharge::doubly);

   const double width = 1e-2 + 2e-2 + 3e-2 + 4e-2;
   BOOST_CHECK_CLOSE_FRACTION(Hpp.totalWidth(), width, 1e-12);
   BOOST_CHECK_CLOSE_FRACTION(Hpp.br(HP::Decay::eesamesign), 1e-2 / width,
                              1e-12);
   BOOST_CHECK_CLOSE_FRACTION(Hpp.br(HP::Decay::emusamesign), 2e-2 / width,
                              1e-12);
   BOOST_CHECK_CLOSE_FRACTION(Hpp.br(HP::Decay::WWsamesign), 3e-2 / width,
                              1e-12);
   BOOST_CHECK_CLOSE_FRACTION(Hpp.br(HP::ChainDecay::W, "Hpm(2)"), 4e-2 / width,
                              1e-12);

   BOOST_CHECK_EQUAL(Hpp.cxn(HP::Collider::LHC13, HP::Production::pair), 0.05);
   BOOST_CHECK_EQUAL(pred.bsmPairCxn(HP::Collider::LHC13, "Hppmm", "Hpm(2)"),
                     0.07);
   BOOST_CHECK_EQUAL(pred.bsmPairCxn(HP::Collider::LHC14, "Hpm(2)", "Hppmm"),
                     0.09);

   // the neutral partner of Hpm(2) isn't passed, so pp -> Hpm(2) hh(1) is
   // skipped
   BOOST_CHECK_EQUAL(pred.bsmPairCxn(HP::Collider::LHC13, "Hpm(2)", "hh(1)"),
                     0.);
}

BOOST_AUTO_TEST_CASE(test_invalid_input)
{
   auto H = make_singly_charged_higgs();
   H.charge = 3;
   HP::Predictions pred1;
   BOOST_CHECK_THROW(fill_higgstools_predictions(pred1, {}, {H}), SetupError);

   HP::Predictions pred2;
   const auto Hp = make_singly_charged_higgs();
   BOOST_CHECK_THROW(fill_higgstools_predictions(pred2, {}, {Hp, Hp}),
                     SetupError);
}
