#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_sm_sin_theta_w

#include <boost/test/unit_test.hpp>

#include "ew_input.hpp"
#include "lowe.h"
#include "sm_sin_theta_w.hpp"
#include "standard_model.hpp"
#include "threshold_corrections.hpp"

#include <cmath>
#include <initializer_list>
#include <numbers>

using namespace flexiblesusy;

namespace
{

constexpr double pi = std::numbers::pi;
constexpr double pi_sqr = pi * pi;

constexpr double sqr(double x) { return x * x; }

/// expansion for a light Higgs boson, Eq. (C.7) of hep-ph/9606211
double rho_2_light(double x)
{
   const double r = x * x;
   return 19 - 16.5 * r + 43. / 12 * r * r + 7. / 120 * r * r * r -
          pi * x * (4 - 1.5 * r + 3. / 32 * r * r + r * r * r / 256) -
          pi_sqr * (2 - 2 * r + 0.5 * r * r) -
          std::log(r) * (3 * r - 0.5 * r * r);
}

/// expansion for a heavy Higgs boson, Eq. (10) of hep-ph/9205238
double rho_2_heavy(double x)
{
   const double r = 1 / (x * x);
   const double lr = std::log(r);
   return 49. / 4 + pi_sqr + 27. / 2 * lr + 3. / 2 * sqr(lr) +
          r / 3 * (2 - 12 * pi_sqr + 12 * lr - 27 * sqr(lr)) +
          sqr(r) / 48 * (1613 - 240 * pi_sqr - 1500 * lr - 720 * sqr(lr));
}

struct SM_point {
   double sin2{0.}, alpha{0.}, mh{0.};
};

/// MS-bar sin^2(theta_W) and alpha_em at MZ
SM_point calculate_sm(double mt, double alpha_s, int loops)
{
   softsusy::QedQcd qedqcd;
   qedqcd.setPoleMt(mt);
   qedqcd.setPoleMZ(91.1876);
   qedqcd.setFermiConstant(1.1663781e-5);
   qedqcd.setAlphaSInput(alpha_s);
   qedqcd.to(91.1876);

   Threshold_corrections tc;
   tc.sin_theta_w = loops;

   standard_model::Standard_model sm;
   sm.set_precision(1e-7);
   sm.set_threshold_corrections(tc);
   sm.initialise_from_input(qedqcd);
   sm.calculate_DRbar_masses();
   sm.solve_ewsb();
   sm.calculate_pole_masses();

   const double gY2 = 0.6 * sqr(sm.get_g1());
   const double g22 = sqr(sm.get_g2());

   return {gY2 / (gY2 + g22), gY2 * g22 / (gY2 + g22) / (4 * pi),
           sm.get_physical().Mhh};
}

} // anonymous namespace

// the closed form agrees with the expansions in (m_h/m_t)^2 and (m_t/m_h)^2
BOOST_AUTO_TEST_CASE(test_rho_2_expansions)
{
   using sm_sin_theta_w::rho_2;

   // m_h = 0
   BOOST_CHECK_CLOSE_FRACTION(rho_2(1e-4), 19 - 2 * pi_sqr - 4 * pi * 1e-4,
                              1e-5);

   for (const double x : {0.01, 0.06, 0.1, 0.3}) {
      BOOST_TEST_CONTEXT("m_h/m_t = " << x)
      {
         BOOST_CHECK_CLOSE_FRACTION(rho_2(x), rho_2_light(x), 1e-6);
      }
   }

   for (const double x : {10., 19., 21., 50.}) {
      BOOST_TEST_CONTEXT("m_h/m_t = " << x)
      {
         BOOST_CHECK_SMALL(rho_2(x) - rho_2_heavy(x), 2e-3);
      }
   }
}

// rho_2 switches between expansions and closed form at m_h/m_t = 0.05, 20;
// the closed form has two cases, which meet at m_h/m_t = 2
BOOST_AUTO_TEST_CASE(test_rho_2_continuity)
{
   using sm_sin_theta_w::rho_2;

   for (const double x : {0.05, 1., 2., 20.}) {
      BOOST_TEST_CONTEXT("m_h/m_t = " << x)
      {
         BOOST_CHECK_CLOSE_FRACTION(rho_2(x * (1 - 1e-9)),
                                    rho_2(x * (1 + 1e-9)), 1e-7);
      }
   }
}

// reference values calculated independently (Python) from the formulas of
// arXiv:1411.7040 and hep-ph/9606211
BOOST_AUTO_TEST_CASE(test_higher_orders)
{
   const auto ho =
      sm_sin_theta_w::calculate_higher_orders({.mt_pole = 173.34,
                                               .mh_pole = 125.15,
                                               .alpha_s_mt = 0.108,
                                               .alpha_s_mz = 0.1184});

   BOOST_CHECK_CLOSE_FRACTION(ho.delta_rho_hat, -6.118e-4, 2e-4);
   BOOST_CHECK_CLOSE_FRACTION(ho.delta_r_hat, 4.3919e-4, 2e-4);
}

// outside of the range of validity the values at its boundary are used
BOOST_AUTO_TEST_CASE(test_higher_orders_range)
{
   using sm_sin_theta_w::calculate_higher_orders;

   const auto at_limit = calculate_higher_orders({173.34, 150., 0.108, 0.1184});
   const auto outside = calculate_higher_orders({173.34, 1e4, 0.108, 0.1184});
   BOOST_CHECK_EQUAL(at_limit.delta_rho_hat, outside.delta_rho_hat);
   BOOST_CHECK_EQUAL(at_limit.delta_r_hat, outside.delta_r_hat);

   const auto unset = calculate_higher_orders({});
   BOOST_CHECK(std::isfinite(unset.delta_rho_hat));
   BOOST_CHECK(std::isfinite(unset.delta_r_hat));
}

// sin^2(theta_W) of the SM agrees with the full calculation, Eq. (41) and
// Table 2 of arXiv:1411.7040 (accuracy of the parametrization: 5.1e-6)
BOOST_AUTO_TEST_CASE(test_sin2_theta_w_sm)
{
   for (const double mt : {171.06, 173.34, 175.62}) {
      for (const double as : {0.1163, 0.1184, 0.1205}) {
         const auto p = calculate_sm(mt, as, 2);

         const double dH = std::log(p.mh / 125.15);
         const double dt = sqr(mt / 173.34) - 1;
         const double das = as / 0.1184 - 1;
         const double alpha_ref =
            1 / 128.13385 +
            1e-3 * (-0.00005246 * dH - 0.01688835 * std::log(mt / 173.34) +
                    0.00014109 * das);
         // s^2 c^2 ~ alpha_em(MZ), which differs by the input value
         const double sin2_ref = 0.2314483 + 0.0005001 * dH - 0.0026004 * dt +
                                 0.0000279 * dH * dt + 0.0005015 * das +
                                 0.2314483 * (1 - 0.2314483) /
                                    (1 - 2 * 0.2314483) *
                                    (p.alpha / alpha_ref - 1);

         BOOST_TEST_CONTEXT("mt = " << mt << ", alpha_s = " << as << ", mh = "
                                    << p.mh << ", 1/alpha = " << 1 / p.alpha)
         {
            BOOST_TEST_MESSAGE(
               "sin^2 = " << p.sin2 << ", difference = " << p.sin2 - sin2_ref);
            BOOST_CHECK_SMALL(p.sin2 - sin2_ref, 2e-5);
         }
      }
   }
}
