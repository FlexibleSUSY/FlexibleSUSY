#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_mssm_twoloop_mt

#include <boost/test/unit_test.hpp>
#include "benchmark.hpp"
#include "mssm_twoloop_mt.hpp"
#include "wrappers.hpp"
#include <cmath>

using namespace flexiblesusy;
using namespace flexiblesusy::mssm_twoloop_mt;

const double g3 = std::sqrt(4*Pi* 0.1184);
const double mt = 173.34;

BOOST_AUTO_TEST_CASE(test_universal)
{
   std::vector<Parameters> pars = {
      // g3 mt mg mst1 mst2 msusy Xt Q
      { g3, mt, 1000., 1000., 1000., 1000.,                  0., 1000. },
      { g3, mt, 1000., 1000., 1000., 1000.,                  0., 1100. },
      { g3, mt, 1000.,  900., 1100., 1000.,  std::sqrt(6.)*1000, 1000. },
      { g3, mt, 1000.,  900., 1100., 1000.,  std::sqrt(6.)*1000, 1100. },
      { g3, mt, 1000.,  900., 1100., 1000., -std::sqrt(6.)*1000, 1000. },
      { g3, mt, 1000.,  900., 1100., 1000., -std::sqrt(6.)*1000, 1100. }
   };

   std::cout << "# universal SUSY masses" << std::endl;
   for (const auto p: pars) {
      const auto dmt = dMt_over_mt_2loop(p);
      BOOST_CHECK(std::isfinite(dmt));
      std::cout << dmt << std::endl;
   }
}

BOOST_AUTO_TEST_CASE(test_non_universal)
{
   std::vector<Parameters> pars = {
      // g3 mt mg mst1 mst2 msusy Xt Q
      { g3, mt, 1000., 1200., 1300., 1400.,                  0., 1000. },
      { g3, mt, 1000., 1200., 1300., 1400.,                  0., 1100. },
      { g3, mt, 1000., 1200., 1300., 1400.,  std::sqrt(6.)*1300, 1000. },
      { g3, mt, 1000., 1200., 1300., 1400.,  std::sqrt(6.)*1300, 1100. },
      { g3, mt, 1000., 1200., 1300., 1400., -std::sqrt(6.)*1300, 1000. },
      { g3, mt, 1000., 1200., 1300., 1400., -std::sqrt(6.)*1300, 1100. },
      // point with spurious divergence where mst1 ~ mst2 ~ mgl
      { 8.94089558333791001e-01, 1.24508809875228764e+02, 5.03178313333475744e+04, 5.03256625668697379e+04, 5.02223490880230747e+04, 5.03094126766551562e+04, -7.01584437036636359e+02, 4e+04 }
   };

   std::cout << "# non-universal SUSY masses" << std::endl;
   for (const auto p: pars) {
      const auto dmt_1L_qcd  = dMt_over_mt_1loop_qcd(p);
      const auto dmt_1L_sqcd = dMt_over_mt_1loop_susy(p);
      const auto dmt_2L_qcd  = dMt_over_mt_2loop_qcd(p);
      const auto dmt_2L_sqcd = dMt_over_mt_2loop_susy(p);

      BOOST_CHECK(std::isfinite(dmt_1L_qcd));
      BOOST_CHECK(std::isfinite(dmt_1L_sqcd));
      BOOST_CHECK(std::isfinite(dmt_2L_qcd));
      BOOST_CHECK(std::isfinite(dmt_2L_sqcd));

      BOOST_CHECK_LT(std::abs(dmt_1L_qcd) , 1.0);
      BOOST_CHECK_LT(std::abs(dmt_1L_sqcd), 1.0);
      BOOST_CHECK_LT(std::abs(dmt_2L_qcd) , 1.0);
      BOOST_CHECK_LT(std::abs(dmt_2L_sqcd), 1.0);

      std::cout << dmt_1L_qcd << ' '
                << dmt_1L_sqcd << ' '
                << dmt_2L_qcd << ' '
                << dmt_2L_sqcd << std::endl;
   }
}

struct Results {
   Parameters pars;
   double qcd_1l{};
   double sqcd_1l{};
   double qcd_2l{};
   double sqcd_2l{};
};

Parameters make_point()
{
   const double mt = 173.0;
   const double mst1 = 200.0;
   const double mst2 = 300.0;
   const double SX = 0.5;
   const double xt = SX / (2.0 * mt);

   const Parameters pars{
      .g3    = 2.0,
      .mt    = mt,
      .mg    = 400.0,
      .mst1  = mst1,
      .mst2  = mst2,
      .msusy = 500.0,
      .xt    = xt,
      .Q     = 100.0
   };

   return pars;
}

BOOST_AUTO_TEST_CASE(test_points)
{
   std::vector<Results> res = {
      { make_point(), 0.057796019624082492786, 0.074892665606551035487, 0.042346025594701857529, 0.089577801683073006380 }
   };

   for (const auto& r: res) {
      const double qcd_1l  = dMt_over_mt_1loop_qcd(r.pars);
      const double sqcd_1l = dMt_over_mt_1loop_susy(r.pars);
      const double qcd_2l  = dMt_over_mt_2loop_qcd(r.pars);
      const double sqcd_2l = dMt_over_mt_2loop_susy(r.pars);

      BOOST_CHECK_CLOSE_FRACTION(qcd_1l , r.qcd_1l , 1.0e-10);
      BOOST_CHECK_CLOSE_FRACTION(sqcd_1l, r.sqcd_1l, 1.0e-10);
      BOOST_CHECK_CLOSE_FRACTION(qcd_2l , r.qcd_2l , 1.0e-10);
      BOOST_CHECK_CLOSE_FRACTION(sqcd_2l, r.sqcd_2l, 1.0e-10);
   }
}

BOOST_AUTO_TEST_CASE(test_bench)
{
   const int N = 100'000;
   const Parameters point = make_point();

   Stopwatch sw;
   sw.start();

   for (int i = 0; i < N; ++i) {
      do_not_optimize(dMt_over_mt_1loop_qcd(point));
      do_not_optimize(dMt_over_mt_1loop_susy(point));
      do_not_optimize(dMt_over_mt_2loop_qcd(point));
      do_not_optimize(dMt_over_mt_2loop_susy(point));
   }

   sw.stop();

   const double t = sw.get_time_in_seconds();

   BOOST_TEST_MESSAGE("Evaluation of loop corrections " << N << " times took " << t << " s");
}

// (M3, X_t) -> -(M3, X_t) is an R rotation, i.e. the same physical point
BOOST_AUTO_TEST_CASE(test_sign_of_gluino_mass)
{
   // the last gluino masses are (nearly) degenerate with a stop
   for (const double mg : {1000., 1700., 1200.0001, 1300.0001, 1200., 1300.}) {
      const Parameters pars{.g3 = g3,
                            .mt = mt,
                            .mg = mg,
                            .mst1 = 1200.,
                            .mst2 = 1300.,
                            .msusy = 1400.,
                            .xt = 500.,
                            .Q = 1000.};
      Parameters mirror = pars;
      mirror.mg = -pars.mg;
      mirror.xt = -pars.xt;
      Parameters wrong_sign = pars;
      wrong_sign.mg = -pars.mg;

      BOOST_TEST_CONTEXT("mg = " << mg)
      {
         BOOST_CHECK_CLOSE_FRACTION(dMt_over_mt_1loop(mirror),
                                    dMt_over_mt_1loop(pars), 1e-12);
         BOOST_CHECK_CLOSE_FRACTION(dMt_over_mt_2loop(mirror),
                                    dMt_over_mt_2loop(pars), 1e-12);
         // the relative sign of M3 and X_t matters
         BOOST_CHECK_GT(
            std::abs(dMt_over_mt_1loop(wrong_sign) / dMt_over_mt_1loop(pars) -
                     1),
            1e-3);
      }
   }
}

// Points with equal masses, where the formulas are 0/0.  The reference
// values were calculated with the same formulas with 100 digits, at a
// relative distance of 1e-13 from these points.
BOOST_AUTO_TEST_CASE(test_equal_masses)
{
   struct Data {
      double mg, mst1, mst2, msusy, xt, dmt_1l, dmt_2l;
   };

   const std::vector<Data> data = {
      {2500., 2000., 2000., 2300., 0., 0.003504949037539, 0.005401333319328},
      {2000., 2000., 2100., 2300., 1000., -0.00223506169449, 0.003020864514346},
      {2100., 2000., 2100., 2300., 1000., -0.002006070547983, 0.00335049672524},
      {2500., 2000., 2100., 2000., 1000., -0.00103220213039, 0.003824900594108},
      {2500., 2000., 2100., 2100., 1000., -0.00103220213039, 0.004059941755128},
      {2000., 2000., 2000., 2000., 0., 0.001961577583597, 0.003165845810032},
      {-2000., 2000., 2100., 2000., 1000., 0.006771130146576,
       0.004142484362687}};

   for (const auto& d : data) {
      for (const double eps : {0., 1e-14, 1e-11, 1e-9}) {
         const Parameters pars{1.05,
                               160.,
                               d.mg * (1 + 3 * eps),
                               d.mst1 * (1 - eps),
                               d.mst2 * (1 + eps),
                               d.msusy * (1 + 7 * eps),
                               d.xt,
                               1800.};
         BOOST_TEST_CONTEXT("mg = " << d.mg << ", mst1 = " << d.mst1
                                    << ", mst2 = " << d.mst2 << ", msusy = "
                                    << d.msusy << ", eps = " << eps)
         {
            BOOST_CHECK_CLOSE_FRACTION(dMt_over_mt_1loop_susy(pars), d.dmt_1l,
                                       1e-6);
            BOOST_CHECK_CLOSE_FRACTION(dMt_over_mt_2loop_susy(pars), d.dmt_2l,
                                       1e-6);
         }
      }
   }
}
