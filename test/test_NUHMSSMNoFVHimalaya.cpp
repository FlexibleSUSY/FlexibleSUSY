#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_NUHMSSMNoFVHimalaya

#include <boost/test/unit_test.hpp>

#include "models/NUHMSSMNoFVHimalaya/NUHMSSMNoFVHimalaya_two_scale_spectrum_generator.hpp"
#include "src/threshold_corrections.hpp"

#include <cmath>

using namespace flexiblesusy;

NUHMSSMNoFVHimalaya<Two_scale> run(int loops, const NUHMSSMNoFVHimalaya_input_parameters& input)
{
   // Parameter point from arxiv:1708.05720, section 4.3
   softsusy::QedQcd qedqcd;
   qedqcd.setPoleMZ(91.1876);
   qedqcd.setPoleMW(80.384);
   qedqcd.setPoleMt(173.34);
   qedqcd.setPoleMtau(1.777);
   qedqcd.setMbMb(4.18);
   qedqcd.setAlphaEmInput(1/127.944);
   qedqcd.setAlphaSInput(0.1184);
   qedqcd.setFermiConstant(1.1663787e-5);
   qedqcd.to(qedqcd.displayPoleMZ());

   // flag setting used in arxiv:1708.05720 Fig.6
   Threshold_corrections tc(122111121);
   if (loops == 2) {
      tc.set(121111121); // only 1-loop yt threshold correction
   }

   Spectrum_generator_settings settings;
   settings.set(Spectrum_generator_settings::precision, 1.0e-5);
   settings.set(Spectrum_generator_settings::max_iterations, 10000);
   settings.set(Spectrum_generator_settings::pole_mass_loop_order, loops);
   settings.set(Spectrum_generator_settings::ewsb_loop_order, loops);
   settings.set(Spectrum_generator_settings::beta_loop_order, 3);
   settings.set(Spectrum_generator_settings::threshold_corrections_loop_order, loops);
   settings.set(Spectrum_generator_settings::force_output, true); // must force the output, because xt = sqrt(6) leads to tachyons
   settings.set_threshold_corrections(tc);

   NUHMSSMNoFVHimalaya_spectrum_generator<Two_scale> spectrum_generator;
   spectrum_generator.set_settings(settings);
   spectrum_generator.run(qedqcd, input);

   return spectrum_generator.get_model();
}

/// calculates CP-even Higgs pole mass at given loop order for degenerate SUSY parameters
double calc_Mh(int loops, double tb, double MS, double xt)
{
   NUHMSSMNoFVHimalaya_input_parameters input;
   const double mu = MS;
   const double Xt = xt*MS;

   input.TanBeta = tb;
   input.Qin = MS;
   input.M1 = MS;
   input.M2 = MS;
   input.M3 = MS;
   input.AtIN = Xt + mu/tb;
   input.AbIN = mu*tb;
   input.AtauIN = mu*tb;
   input.AcIN = mu/tb;
   input.AsIN = mu*tb;
   input.AmuonIN = mu*tb;
   input.AuIN = mu/tb;
   input.AdIN = mu*tb;
   input.AeIN = mu*tb;
   input.MuIN = mu;
   input.mA2IN = MS*MS;
   input.ml11IN = MS;
   input.ml22IN = MS;
   input.ml33IN = MS;
   input.me11IN = MS;
   input.me22IN = MS;
   input.me33IN = MS;
   input.mq11IN = MS;
   input.mq22IN = MS;
   input.mq33IN = MS;
   input.mu11IN = MS;
   input.mu22IN = MS;
   input.mu33IN = MS;
   input.md11IN = MS;
   input.md22IN = MS;
   input.md33IN = MS;
   input.Mlow = 0;

   return run(loops, input).get_physical().Mhh(0);
}

/// test 3-loop calculation for some points from arxiv:1708.05720 Fig.6
BOOST_AUTO_TEST_CASE( test_Mh )
{
   BOOST_CHECK_CLOSE_FRACTION(calc_Mh(2, 5, 1e4, -std::sqrt(6.0)), 127.25093812326084, 1e-4);
   // BOOST_CHECK_CLOSE_FRACTION(calc_Mh(2, 5, 1e4, 0), 120.58946229887117, 1e-4);
   // BOOST_CHECK_CLOSE_FRACTION(calc_Mh(2, 5, 1e4, std::sqrt(6.0)), 130.0526030176658, 1e-4);

   BOOST_CHECK_CLOSE_FRACTION(calc_Mh(3, 5, 1e4, -std::sqrt(6.0)), 124.66777554988728, 2e-4);
   BOOST_CHECK_CLOSE_FRACTION(calc_Mh(3, 5, 1e4, 0), 118.99014138640648, 2e-4);
   BOOST_CHECK_CLOSE_FRACTION(calc_Mh(3, 5, 1e4, std::sqrt(6.0)), 126.94917275718093, 2e-4);
}

// (M1, M2, M3, A_f, mu) -> -(M1, M2, M3, A_f, mu) is an R rotation, i.e. the
// same physical point, so the spectrum must not change
BOOST_AUTO_TEST_CASE(test_sign_of_gluino_mass)
{
   NUHMSSMNoFVHimalaya_input_parameters input;
   input.TanBeta = 10;
   input.Qin = 2000;
   input.M1 = 500;
   input.M2 = 700;
   input.M3 = 2500;
   input.AtIN = -3000;
   input.AbIN = 1000;
   input.AtauIN = 500;
   input.MuIN = 800;
   input.mA2IN = 1500 * 1500;
   input.ml11IN = input.ml22IN = input.ml33IN = 1500;
   input.me11IN = input.me22IN = input.me33IN = 1600;
   input.mq11IN = input.mq22IN = input.mq33IN = 2000;
   input.mu11IN = input.mu22IN = input.mu33IN = 1900;
   input.md11IN = input.md22IN = input.md33IN = 2100;

   auto mirror = input;
   mirror.M1 = -input.M1;
   mirror.M2 = -input.M2;
   mirror.M3 = -input.M3;
   mirror.AtIN = -input.AtIN;
   mirror.AbIN = -input.AbIN;
   mirror.AtauIN = -input.AtauIN;
   mirror.MuIN = -input.MuIN;

   auto wrong_sign = input;
   wrong_sign.M3 = -input.M3;

   for (const int loops : {1, 2, 3}) {
      const auto m1 = run(loops, input);
      const auto m2 = run(loops, mirror);
      const auto m3 = run(loops, wrong_sign);

      BOOST_TEST_CONTEXT("loops = " << loops)
      {
         BOOST_CHECK(!m1.get_problems().have_problem());
         BOOST_CHECK(!m2.get_problems().have_problem());
         BOOST_CHECK_CLOSE_FRACTION(m1.get_physical().Mhh(0),
                                    m2.get_physical().Mhh(0), 1e-6);
         BOOST_CHECK_CLOSE_FRACTION(m1.get_physical().MGlu,
                                    m2.get_physical().MGlu, 1e-6);
         BOOST_CHECK_CLOSE_FRACTION(m1.get_Yu(2, 2), m2.get_Yu(2, 2), 1e-6);
         BOOST_CHECK_CLOSE_FRACTION(m1.get_Yd(2, 2), m2.get_Yd(2, 2), 1e-6);
         BOOST_CHECK_CLOSE_FRACTION(m1.get_g3(), m2.get_g3(), 1e-6);
         // the relative sign of M3 and A_t, mu matters
         BOOST_CHECK_GT(
            std::abs(m1.get_physical().Mhh(0) - m3.get_physical().Mhh(0)), 0.1);
      }
   }
}
