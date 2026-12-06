#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_THDMII_charged_higgs_input

#include <boost/test/unit_test.hpp>

#include "THDMII_input_parameters.hpp"
#include "THDMII_two_scale_spectrum_generator.hpp"
#include "decays/THDMII_decays.hpp"
#include "decays/experimental_constraints.hpp"
#include "decays/flexibledecay_settings.hpp"
#include "loop_libraries/loop_library.hpp"
#include "lowe.h"
#include "physical_input.hpp"
#include "spectrum_generator_settings.hpp"

#include <sstream>
#include <string>
#include <vector>

using namespace flexiblesusy;

namespace
{

constexpr double tan_beta = 2.;

/**
 * Type-II 2HDM with lambda_1 = lambda_2 = lambda_3/2 and lambda_4 =
 * lambda_5 = 0 (SARAH's potential has lambda_1 |H_1|^4, without 1/2),
 * where h is SM-like at tree level (alignment), with a mass of about
 * 125 GeV, and
 * A and H^± have the same tree-level mass, sqrt(M122/(s_β c_β)).
 */
THDMII_decays calculate_decays(double m_heavy)
{
   constexpr double lambda = 0.26;

   THDMII_input_parameters input;
   input.Lambda1IN = lambda / 2.;
   input.Lambda2IN = lambda / 2.;
   input.Lambda3IN = lambda;
   input.Lambda4IN = 0.;
   input.Lambda5IN = 0.;
   input.Lambda6IN = 0.;
   input.Lambda7IN = 0.;
   input.TanBeta = tan_beta;
   input.M122IN = m_heavy * m_heavy * tan_beta / (1. + tan_beta * tan_beta);
   input.Qin = 173.;

   Spectrum_generator_settings settings;
   // the decays need the masses of the SM fermions
   settings.set(Spectrum_generator_settings::calculate_sm_masses, 1.);
   softsusy::QedQcd qedqcd;

   THDMII_spectrum_generator<Two_scale> spectrum_generator;
   spectrum_generator.set_settings(settings);
   spectrum_generator.run(qedqcd, input);
   auto m = std::get<0>(spectrum_generator.get_models_slha());

   if (spectrum_generator.get_problems().have_problem()) {
      std::ostringstream ostr;
      spectrum_generator.get_problems().print_problems(ostr);
      BOOST_FAIL(ostr.str());
   }

   Physical_input physical_input;
   FlexibleDecay_settings flexibledecay_settings;
   // the tree-level mixing of H^± is that of the Goldstone, β
   flexibledecay_settings.set(FlexibleDecay_settings::use_pole_higgs_mixings,
                              0.);

   THDMII_decays decays(m, qedqcd, physical_input, flexibledecay_settings);
   decays.calculate_decays();

   if (decays.get_problems().have_problem()) {
      std::string problems;
      for (auto const& p : decays.get_problems().get_problem_strings()) {
         problems += p + "\n";
      }
      BOOST_FAIL(problems);
   }

   return decays;
}

void check_couplings(ChargedHiggsInput const& Hp, double tb)
{
   // H^+ t̄ b: m_t cot β P_L + m_b tan β P_R, where the decoupling
   // scheme uses the tan β of the input
   BOOST_CHECK_CLOSE_FRACTION(Hp.kappa_t, 1. / tb, 1e-10);
   BOOST_CHECK_CLOSE_FRACTION(Hp.kappa_b, tb, 1e-10);

   // H^+ c̄ s: g_L ∝ m_c cot β, g_R ∝ m_s tan β
   const double mc_over_ms = Hp.g_cs.left / Hp.g_cs.right * tb * tb;
   BOOST_CHECK_GT(mc_over_ms, 5.);
   BOOST_CHECK_LT(mc_over_ms, 25.);

   // H^+ H^- couples to the Z as in every 2HDM
   BOOST_CHECK_CLOSE_FRACTION(Hp.lep_pair_ratio, 1., 1e-10);

   // g(H^± W^∓ φ)/(g/2): cos(β - α) and sin(β - α) for h and H, 1 for A
   BOOST_REQUIRE_EQUAL(Hp.neutral_partners.size(), 3);
   double sum_cp_even = 0.;
   for (auto const& partner : Hp.neutral_partners) {
      if (partner.particle.rfind("hh", 0) == 0) {
         sum_cp_even += partner.coupling * partner.coupling;
         // h is SM-like (alignment): no H^± W^∓ h coupling
         if (partner.particle == "hh(1)") {
            BOOST_CHECK_LT(partner.coupling, 0.05);
         }
      } else {
         BOOST_CHECK_EQUAL(partner.particle, "Ah(2)");
         BOOST_CHECK_CLOSE_FRACTION(partner.coupling, 1., 1e-10);
      }
   }
   BOOST_CHECK_CLOSE_FRACTION(sum_cp_even, 1., 1e-10);
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_light_charged_higgs)
{
   Loop_library::set(-1);

   const auto decays = calculate_decays(150.);
   const auto& input = decays.get_charged_higgs_input();

   BOOST_REQUIRE_EQUAL(input.size(), 1);
   const auto& Hp = input[0];

   BOOST_CHECK_EQUAL(Hp.particle, "Hm(2)");
   BOOST_CHECK_EQUAL(Hp.pdgid, 37);
   BOOST_CHECK_EQUAL(Hp.charge, 1);
   BOOST_CHECK_CLOSE_FRACTION(Hp.mass, 150., 0.05);
   BOOST_CHECK_GT(Hp.decays.size(), 0);

   check_couplings(Hp, tan_beta);

   // BR(t -> H^+ b) ≈ cot^2 β (1 - m_H^2/m_t^2)^2 / [(1 - x)^2 (1 + 2x)]
   // with x = M_W^2/m_t^2, about 1.7% (less with running masses)
   BOOST_CHECK_GT(Hp.br_t_to_Hb, 0.01);
   BOOST_CHECK_LT(Hp.br_t_to_Hb, 0.025);
}

BOOST_AUTO_TEST_CASE(test_heavy_charged_higgs)
{
   Loop_library::set(-1);

   const auto decays = calculate_decays(500.);
   const auto& input = decays.get_charged_higgs_input();

   BOOST_REQUIRE_EQUAL(input.size(), 1);
   const auto& Hp = input[0];

   check_couplings(Hp, tan_beta);
   BOOST_CHECK_EQUAL(Hp.br_t_to_Hb, 0.);
}
