#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_SM_weinberg_angle

#include <boost/test/unit_test.hpp>

#include "SM_two_scale_model.hpp"
#include "conversion.hpp"
#include "logger.hpp"
#include "standard_model.hpp"
#include "test_SM.hpp"
#include "wrappers.hpp"

#include <cmath>

#define private public

#include "weinberg_angle.hpp"

using namespace flexiblesusy;
using namespace weinberg_angle;

BOOST_AUTO_TEST_CASE( test_delta_vb )
{
   static constexpr double outsin = 0.48;

   standard_model::Standard_model sm;
   SM_input_parameters input;
   input.LambdaIN = 0.1;

   setup_SM_const(sm, input);

   Weinberg_angle::Parameters parameters;
   parameters.mz_pole = Electroweak_constants::MZ;
   parameters.mw_pole = Electroweak_constants::MW;
   Weinberg_angle wein(&sm, parameters);

   const double fs_delta_vb =
      wein.calculate_delta_vb_sm(outsin);

   BOOST_CHECK_CLOSE_FRACTION(fs_delta_vb, 0.0096639639254316526, 1.0e-16);
}

// rho^(2)(m_h/m_t) is given by two expansions in (m_h/m_t)^2 and
// (m_t/m_h)^2, which must agree where they are joined
BOOST_AUTO_TEST_CASE(test_rho_2_continuity)
{
   static constexpr double eps = 1e-10;
   const double below = Weinberg_angle::rho_2(1.9 - eps);
   const double above = Weinberg_angle::rho_2(1.9 + eps);

   BOOST_CHECK_CLOSE_FRACTION(below, above, 0.02);
}

BOOST_AUTO_TEST_CASE(test_rho_2_limits)
{
   const double Pi2 = Pi * Pi;

   // light Higgs boson: 19 - 2 Pi^2 - 4 Pi m_h/m_t [hep-ph/9205238, Eq. (9)
   // for m_h = 0]
   const double x = 1e-4;
   BOOST_CHECK_CLOSE_FRACTION(Weinberg_angle::rho_2(x),
                              19 - 2 * Pi2 - 4 * Pi * x, 1e-5);

   // heavy Higgs boson [hep-ph/9205238, Eq. (10)], r = (m_t/m_h)^2
   const double r = 1. / Sqr(20.);
   const double lr = std::log(r);
   const double rho_2_heavy =
      49. / 4 + Pi2 + 27. / 2 * lr + 3. / 2 * Sqr(lr) +
      r / 3 * (2 - 12 * Pi2 + 12 * lr - 27 * Sqr(lr)) +
      Sqr(r) / 48 * (1613 - 240 * Pi2 - 1500 * lr - 720 * Sqr(lr));

   BOOST_CHECK_CLOSE_FRACTION(Weinberg_angle::rho_2(20.), rho_2_heavy, 1e-4);
}

BOOST_AUTO_TEST_CASE( test_delta_r_hat )
{
   standard_model::Standard_model sm;
   SM_input_parameters input;
   input.LambdaIN = 0.1;

   setup_SM_const(sm, input);

   Weinberg_angle::Parameters parameters;
   parameters.fermi_constant = Electroweak_constants::gfermi;
   parameters.mz_pole = Electroweak_constants::MZ;
   parameters.mw_pole = Electroweak_constants::MW;
   parameters.mt_pole = 165.0;
   parameters.alpha_s = 0.1176;
   Weinberg_angle wein(&sm, parameters);

   static constexpr double rho = 1.0;
   static constexpr double sinw = 0.48;

   wein.set_number_of_loops(0);
   const double fs_delta_r_0l =
      wein.calculate_delta_r_hat(rho, sinw);

   wein.set_number_of_loops(1);
   const double fs_delta_r_1l =
      wein.calculate_delta_r_hat(rho, sinw);

   wein.set_number_of_loops(2);
   const double fs_delta_r_2l =
      wein.calculate_delta_r_hat(rho, sinw);

   BOOST_CHECK_SMALL(fs_delta_r_0l, 1.0e-10);
   BOOST_CHECK_CLOSE_FRACTION(fs_delta_r_1l, 0.0096639639254316526, 1.0e-16);
   BOOST_CHECK_CLOSE_FRACTION(fs_delta_r_2l, 0.010595894357437782, 1.0e-16);
}

BOOST_AUTO_TEST_CASE( test_delta_rho_hat )
{
   standard_model::Standard_model sm;
   SM_input_parameters input;
   input.LambdaIN = 0.1;

   setup_SM_const(sm, input);

   Weinberg_angle::Parameters parameters;
   parameters.fermi_constant = Electroweak_constants::gfermi;
   parameters.mz_pole = Electroweak_constants::MZ;
   parameters.mw_pole = Electroweak_constants::MW;
   parameters.mt_pole = 165.0;
   parameters.alpha_s = 0.1176;
   Weinberg_angle wein(&sm, parameters);

   static constexpr double sinw = 0.48;

   wein.pizzt_MZ = wein.calculate_self_energy_VZ(Electroweak_constants::MZ);
   wein.piwwt_MW = wein.calculate_self_energy_VWp(Electroweak_constants::MW);
   wein.piwwt_0  = wein.calculate_self_energy_VWp(0.);

   wein.set_number_of_loops(0);
   const double fs_delta_r_0l =
      wein.calculate_delta_rho_hat(sinw);

   wein.set_number_of_loops(1);
   const double fs_delta_r_1l =
      wein.calculate_delta_rho_hat(sinw);

   wein.set_number_of_loops(2);
   const double fs_delta_r_2l =
      wein.calculate_delta_rho_hat(sinw);

   BOOST_CHECK_SMALL(fs_delta_r_0l, 1.0e-10);
   BOOST_CHECK_CLOSE_FRACTION(fs_delta_r_1l, 0.035080116163659691, 1.0e-16);
   BOOST_CHECK_CLOSE_FRACTION(fs_delta_r_2l, 0.034020320922642386, 1.0e-16);
}

