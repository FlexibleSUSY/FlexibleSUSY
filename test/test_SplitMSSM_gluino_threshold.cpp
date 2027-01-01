#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_SplitMSSM_gluino_threshold

#include <boost/test/unit_test.hpp>

#include "models/SplitMSSM/SplitMSSM_input_parameters.hpp"
#include "models/SplitMSSM/SplitMSSM_two_scale_spectrum_generator.hpp"
#include "spectrum_generator_settings.hpp"

using namespace flexiblesusy;

namespace
{

double calc_Mh(double M3)
{
   softsusy::QedQcd qedqcd;
   qedqcd.to(qedqcd.displayPoleMZ());

   const double MS = 1e4;
   SplitMSSM_input_parameters input;
   input.MSUSY = MS;
   input.M1Input = 1000;
   input.M2Input = 1000;
   input.M3Input = M3;
   input.MuInput = 1000;
   input.mAInput = MS;
   input.MEWSB = 173.34;
   input.AtInput = 0;
   input.TanBeta = 10;
   input.LambdaLoopOrder = 2;
   const Eigen::Matrix<double, 3, 3> m2 =
      MS * MS * Eigen::Matrix<double, 3, 3>::Identity();
   input.msq2 = input.msu2 = input.msd2 = input.msl2 = input.mse2 = m2;

   Spectrum_generator_settings settings;
   settings.set(Spectrum_generator_settings::precision, 1.0e-5);
   settings.set(Spectrum_generator_settings::pole_mass_loop_order, 2);
   settings.set(Spectrum_generator_settings::ewsb_loop_order, 2);
   settings.set(Spectrum_generator_settings::beta_loop_order, 3);
   settings.set(Spectrum_generator_settings::threshold_corrections_loop_order,
                2);

   SplitMSSM_spectrum_generator<Two_scale> spectrum_generator;
   spectrum_generator.set_settings(settings);
   spectrum_generator.run(qedqcd, input);
   BOOST_REQUIRE(!spectrum_generator.get_problems().have_problem());

   return spectrum_generator.get_model().get_physical().Mhh;
}

} // anonymous namespace

// The gluino interacts with the Higgs boson only through the running of
// g3 and yt.  Its 2-loop contribution to the relation between the pole
// and the MS-bar top mass (arxiv:1312.5220, Eq. (4.7)) cancels the
// large logarithms of this running, so Mh must depend weakly on M3.
BOOST_AUTO_TEST_CASE(test_gluino_mass_dependence)
{
   const double Mh_1 = calc_Mh(1000);
   const double Mh_2 = calc_Mh(3000);

   BOOST_TEST_MESSAGE("Mh = " << Mh_1 << " (M3 = 1 TeV), " << Mh_2
                              << " (M3 = 3 TeV)");

   BOOST_CHECK_SMALL(Mh_2 - Mh_1, 0.5);
}
