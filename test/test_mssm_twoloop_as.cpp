#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_mssm_twoloop_as

#include "mssm_twoloop_as.hpp"
#include <boost/test/unit_test.hpp>
#include <cmath>
#include <vector>

using namespace flexiblesusy;
using namespace flexiblesusy::mssm_twoloop_as;

struct Results {
   Parameters pars;
   Real das_as_as{};
   Real das_at_as{};
   Real das_ab_as{};
};

Parameters make_point(Real MS, Real tb, Real xt)
{
   Parameters pars;

   pars.g3   = 1.2l;
   pars.yt   = 0.9l;
   pars.yb   = 0.1l;
   pars.mt   = 173.34l;
   pars.mb   = 2.4l;
   pars.mg   = MS * 0.9;
   pars.mst1 = MS;
   pars.mst2 = MS * 1.1;
   pars.msb1 = MS * 1.2;
   pars.msb2 = MS * 1.3;
   pars.msd1 = MS * 1.4;
   pars.msd2 = MS * 1.5;
   pars.xt   = xt;
   pars.xb   = xt * 1.1;
   pars.mw   = 83.0l;
   pars.mz   = 91.0l;
   pars.mh   = 125.0l;
   pars.mH   = MS * 1.6;
   pars.mC   = MS * 1.7;
   pars.mA   = MS * 1.8;
   pars.mu   = MS * 1.9;
   pars.tb   = tb;
   pars.Q    = MS * 2.0;

   return pars;
}

BOOST_AUTO_TEST_CASE(test_points)
{
   std::vector<Results> res = {
      { make_point(1000.0l, 10.0l, 2.0l), 0.000715816532730145103587l, 0.000108116526832918386358l, -2.30035477609371506891e-05l }
   };

   for (const auto& r: res) {
      const Real das_as_as = delta_alpha_s_2loop_as_as(r.pars);
      const Real das_at_as = delta_alpha_s_2loop_at_as(r.pars);
      const Real das_ab_as = delta_alpha_s_2loop_ab_as(r.pars);

      // mg is close to the pole of the formula at mst2 - mt, where it is
      // interpolated
      BOOST_CHECK_CLOSE_FRACTION(das_as_as, r.das_as_as, 1.0e-5l);
      BOOST_CHECK_CLOSE_FRACTION(das_at_as, r.das_at_as, 1.0e-10l);
      BOOST_CHECK_CLOSE_FRACTION(das_ab_as, r.das_ab_as, 1.0e-10l);
   }
}

// (M3, X_t, X_b, mu) -> -(M3, X_t, X_b, mu) is an R rotation, i.e. the
// same physical point
BOOST_AUTO_TEST_CASE(test_sign_of_gluino_mass)
{
   // the last gluino masses are nearly degenerate with a stop
   for (const Real mg : {900.0l, 1700.0l, 1000.001l, 1100.001l}) {
      Parameters pars = make_point(1000.0l, 10.0l, 300.0l);
      pars.mg = mg;
      Parameters wrong_sign = pars;
      wrong_sign.mg = -pars.mg;
      Parameters mirror = pars;
      mirror.mg = -pars.mg;
      mirror.xt = -pars.xt;
      mirror.xb = -pars.xb;
      mirror.mu = -pars.mu;

      BOOST_TEST_CONTEXT("mg = " << mg)
      {
         BOOST_CHECK_CLOSE_FRACTION(delta_alpha_s_2loop_as_as(mirror),
                                    delta_alpha_s_2loop_as_as(pars), 1e-10l);
         BOOST_CHECK_CLOSE_FRACTION(delta_alpha_s_2loop_at_as(mirror),
                                    delta_alpha_s_2loop_at_as(pars), 1e-10l);
         BOOST_CHECK_CLOSE_FRACTION(delta_alpha_s_2loop_ab_as(mirror),
                                    delta_alpha_s_2loop_ab_as(pars), 1e-10l);
         // the relative sign of M3 and X_t, X_b matters
         BOOST_CHECK_GT(std::abs(delta_alpha_s_2loop_as_as(wrong_sign) /
                                    delta_alpha_s_2loop_as_as(pars) -
                                 1),
                        1e-3l);
      }
   }
}

// Points with equal masses, where the formulas are 0/0.  The reference
// values were calculated with the same formulas with 100 digits, at a
// relative distance of 1e-13 from these points.
BOOST_AUTO_TEST_CASE(test_equal_masses)
{
   struct Data {
      Real mg, mst1, mst2, msb1, msb2, msd1, msd2, xt, xb, mu;
      Real das_as_as, das_at_as, das_ab_as;
   };

   const std::vector<Data> data = {
      {2500, 2000, 2000, 1900, 2200, 2300, 2350, 0, 5000, 800,
       -0.0002391042703201l, 5.153677243853e-05l, 3.744585566588e-06l},
      {2500, 2000, 2100, 1900, 1900, 2300, 2350, 400, 0, 800,
       -0.000253734014199l, 5.131437899776e-05l, 9.904462155407e-07l},
      {2000, 2000, 2100, 1900, 2200, 2300, 2350, 400, 5000, 800,
       -0.000121798798172l, 5.131442191452e-05l, 3.747012472995e-06l},
      // mg = mst1 + mt
      {2160, 2000, 2100, 1900, 2200, 2300, 2350, 400, 5000, 800,
       -0.0001569048570283l, 5.131442191452e-05l, 3.747012472995e-06l},
      {1900, 2000, 2100, 1900, 2200, 2300, 2350, 400, 5000, 800,
       -0.0001010699093124l, 5.131442191452e-05l, 3.747012472995e-06l},
      {2300, 2000, 2100, 1900, 2200, 2300, 2350, 400, 5000, 800,
       -0.0001902966807695l, 5.131442191452e-05l, 3.747012472995e-06l},
      {2500, 2000, 2100, 1900, 2200, 2300, 2350, 400, 5000, 2000,
       -0.0002435495332665l, 5.339452880701e-05l, 1.389425749692e-05l},
      {2500, 2000, 2100, 1900, 2200, 2300, 2350, 400, 5000, 1900,
       -0.0002435495332665l, 5.40064711752e-05l, 1.282622114689e-05l},
      // mu = msb1 + mt
      {2500, 2000, 2100, 1900, 2200, 2300, 2350, 400, 5000, 2060,
       -0.0002435495332665l, 5.293210693892e-05l, 1.455375312989e-05l},
      {2000, 2000, 2000, 2000, 2000, 2000, 2000, 0, 0, 2000,
       -0.0001673001763104l, 5.355052258157e-05l, 7.585231048811e-06l}};

   for (const auto& d : data) {
      for (const Real eps : {0.l, 1e-15l, 1e-12l, 1e-9l}) {
         Parameters pars;
         pars.g3 = 1.05l;
         pars.yt = 0.85l;
         pars.yb = 0.15l;
         pars.mt = 160;
         pars.mb = 2.6l;
         pars.mg = d.mg * (1 + 3 * eps);
         pars.mst1 = d.mst1 * (1 + 11 * eps);
         pars.mst2 = d.mst2 * (1 + 17 * eps);
         pars.msb1 = d.msb1 * (1 - eps);
         pars.msb2 = d.msb2 * (1 + eps);
         pars.msd1 = d.msd1 * (1 + 23 * eps);
         pars.msd2 = d.msd2 * (1 + 31 * eps);
         pars.xt = d.xt;
         pars.xb = d.xb;
         pars.mw = 80;
         pars.mz = 91;
         pars.mh = 120;
         pars.mH = 1500;
         pars.mC = 1502;
         pars.mA = 1501;
         pars.mu = d.mu * (1 + 43 * eps);
         pars.tb = 10;
         pars.Q = 1800;

         BOOST_TEST_CONTEXT("mg = " << d.mg << ", mst1 = " << d.mst1
                                    << ", mst2 = " << d.mst2 << ", msb1 = "
                                    << d.msb1 << ", msb2 = " << d.msb2
                                    << ", msd1 = " << d.msd1
                                    << ", mu = " << d.mu << ", eps = " << eps)
         {
            BOOST_CHECK_CLOSE_FRACTION(delta_alpha_s_2loop_as_as(pars),
                                       d.das_as_as, 2e-3l);
            BOOST_CHECK_CLOSE_FRACTION(delta_alpha_s_2loop_at_as(pars),
                                       d.das_at_as, 1e-4l);
            BOOST_CHECK_CLOSE_FRACTION(delta_alpha_s_2loop_ab_as(pars),
                                       d.das_ab_as, 1e-4l);
         }
      }
   }
}
