#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_mssm_twoloop_as

#include "mssm_higgs_doublets.hpp"
#include "mssm_twoloop_as.hpp"
#include "sfermions.hpp"
#include <Eigen/Core>
#include <Eigen/Eigenvalues>
#include <boost/test/unit_test.hpp>
#include <cmath>
#include <numbers>
#include <utility>
#include <vector>

using namespace flexiblesusy;
using namespace flexiblesusy::mssm_twoloop_as;

struct Results {
   Parameters pars;
   Real das_as_as{};
   Real das_at_as{};
   Real das_ab_as{};
};

/// mixing angle of the sfermions, where sfermion 1 is the more left-handed one
Real mixing_angle(Real mf, Real xf, Real msf1, Real msf2)
{
   if (xf == 0) {
      return 0;
   }

   return 0.5l * std::asin(2 * mf * xf / (msf1 * msf1 - msf2 * msf2));
}

/// tree-level mixing angle of the CP-even Higgs bosons of the MSSM for mA > mZ
Real higgs_mixing_angle(Real mh, Real mH, Real tb)
{
   const Real mh2 = mh * mh;
   const Real mH2 = mH * mH;

   return -0.5l *
          std::asin((mH2 + mh2) / (mH2 - mh2) * std::sin(2 * std::atan(tb)));
}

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
   pars.theta_t = mixing_angle(pars.mt, xt, pars.mst1, pars.mst2);
   pars.theta_b = mixing_angle(pars.mb, xt * 1.1l, pars.msb1, pars.msb2);
   pars.mw   = 83.0l;
   pars.mz   = 91.0l;
   pars.mh   = 125.0l;
   pars.mH   = MS * 1.6;
   pars.mC   = MS * 1.7;
   pars.mA   = MS * 1.8;
   pars.alpha = higgs_mixing_angle(pars.mh, pars.mH, tb);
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
      mirror.theta_t = -pars.theta_t;
      mirror.theta_b = -pars.theta_b;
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
         pars.theta_t = mixing_angle(pars.mt, d.xt, pars.mst1, pars.mst2);
         pars.theta_b = mixing_angle(pars.mb, d.xb, pars.msb1, pars.msb2);
         pars.mw = 80;
         pars.mz = 91;
         pars.mh = 120;
         pars.mH = 1500;
         pars.mC = 1502;
         pars.mA = 1501;
         pars.mu = d.mu * (1 + 43 * eps);
         pars.tb = 10;
         pars.alpha = higgs_mixing_angle(pars.mh, pars.mH, pars.tb);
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

// The numbering of the two mass eigenstates is a convention.
BOOST_AUTO_TEST_CASE(test_order_of_squarks)
{
   const Real half_pi = std::numbers::pi_v<Real> / 2;

   // X_t = X_b / 1.1
   for (const Real xt : {0.l, 10.l, 300.l, -500.l}) {
      const Parameters pars = make_point(1000.0l, 10.0l, xt);

      Parameters stops = pars;
      std::swap(stops.mst1, stops.mst2);
      stops.theta_t += half_pi;

      Parameters sbottoms = pars;
      std::swap(sbottoms.msb1, sbottoms.msb2);
      sbottoms.theta_b += half_pi;

      for (const auto& swapped : {stops, sbottoms}) {
         BOOST_TEST_CONTEXT("xt = " << xt << ", swapped: " << swapped)
         {
            BOOST_CHECK_CLOSE_FRACTION(delta_alpha_s_2loop_as_as(swapped),
                                       delta_alpha_s_2loop_as_as(pars), 1e-10l);
            BOOST_CHECK_CLOSE_FRACTION(delta_alpha_s_2loop_at_as(swapped),
                                       delta_alpha_s_2loop_at_as(pars), 1e-10l);
            BOOST_CHECK_CLOSE_FRACTION(delta_alpha_s_2loop_ab_as(swapped),
                                       delta_alpha_s_2loop_ab_as(pars), 1e-10l);
         }
      }
   }
}

// For X_q = 0 sfermions::diagonalize_sfermions_2x2() returns the lighter
// squark first, i.e. theta = pi/2 if it is the right-handed one, and
// otherwise the more left-handed one.
BOOST_AUTO_TEST_CASE(test_vanishing_mixing)
{
   const auto make_pars = [](double ml, double mr, double xt, double xb) {
      Parameters pars = make_point(1500.0l, 10.0l, 0.0l);
      const double vu = 240;
      const double vd = 24;

      sfermions::Mass_data data;
      data.ml2 = ml * ml;
      data.mr2 = mr * mr;
      data.vd = vd;
      data.vu = vu;

      const auto set = [&data](Real& msq1, Real& msq2, Real& theta) {
         double m12 = 0;
         double m22 = 0;
         theta = sfermions::diagonalize_sfermions_2x2(data, m12, m22);
         msq1 = std::sqrt(m12);
         msq2 = std::sqrt(m22);
      };

      data.T3 = sfermions::Isospin[sfermions::up];
      data.yf = static_cast<double>(pars.mt) * std::numbers::sqrt2 / vu;
      data.Tyf = data.yf * xt;
      set(pars.mst1, pars.mst2, pars.theta_t);

      data.T3 = sfermions::Isospin[sfermions::down];
      data.yf = static_cast<double>(pars.mb) * std::numbers::sqrt2 / vd;
      data.Tyf = data.yf * xb;
      set(pars.msb1, pars.msb2, pars.theta_b);

      return pars;
   };

   for (const auto& [ml, mr] : {std::pair{1300., 1900.}, {1900., 1300.}}) {
      const Parameters limit = make_pars(ml, mr, 1e-2, 1e-2);

      for (const auto& [xt, xb] : {std::pair{0., 0.}, {0., 1e-2}, {1e-2, 0.}}) {
         const Parameters pars = make_pars(ml, mr, xt, xb);

         BOOST_TEST_CONTEXT("ml = " << ml << ", mr = " << mr << ", xt = " << xt
                                    << ", xb = " << xb)
         {
            BOOST_CHECK_CLOSE_FRACTION(delta_alpha_s_2loop_as_as(pars),
                                       delta_alpha_s_2loop_as_as(limit), 1e-4l);
            BOOST_CHECK_CLOSE_FRACTION(delta_alpha_s_2loop_at_as(pars),
                                       delta_alpha_s_2loop_at_as(limit), 1e-4l);
            BOOST_CHECK_CLOSE_FRACTION(delta_alpha_s_2loop_ab_as(pars),
                                       delta_alpha_s_2loop_ab_as(limit), 1e-4l);
         }
      }
   }
}

// The numbering of the two CP-even Higgs bosons is a convention, too.
BOOST_AUTO_TEST_CASE(test_order_of_higgs_bosons)
{
   for (const Real alpha : {-0.1l, -0.7l, -1.4l, 0.3l}) {
      Parameters pars = make_point(1000.0l, 10.0l, 300.0l);
      pars.alpha = alpha;

      Parameters swapped = pars;
      std::swap(swapped.mh, swapped.mH);
      swapped.alpha += std::numbers::pi_v<Real> / 2;

      BOOST_TEST_CONTEXT("alpha = " << alpha)
      {
         BOOST_CHECK_CLOSE_FRACTION(delta_alpha_s_2loop_at_as(swapped),
                                    delta_alpha_s_2loop_at_as(pars), 1e-10l);
         BOOST_CHECK_CLOSE_FRACTION(delta_alpha_s_2loop_ab_as(swapped),
                                    delta_alpha_s_2loop_ab_as(pars), 1e-10l);
      }
   }
}

namespace
{

/// calculates the MSSM Higgs parameters from CP-even and CP-odd mass matrices
template <int N>
mssm_higgs_doublets::Parameters
diagonalize(const Eigen::Matrix<double, N, N>& mm_hh,
            const Eigen::Matrix<double, N, N>& mm_ah, double tb)
{
   using Matrix = Eigen::Matrix<double, N, N>;
   const Eigen::SelfAdjointEigenSolver<Matrix> hh(mm_hh);
   const Eigen::SelfAdjointEigenSolver<Matrix> ah(mm_ah);
   const Eigen::Array<double, N, 1> mhh = hh.eigenvalues().cwiseSqrt();
   const Eigen::Array<double, N, 1> mah = ah.eigenvalues().cwiseSqrt();
   const Matrix zh = hh.eigenvectors().transpose();
   const Matrix za = ah.eigenvectors().transpose();

   return mssm_higgs_doublets::calculate_parameters(mhh, zh, mah, za, tb);
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_higgs_doublets)
{
   const double mz = 91;

   for (const double tb : {1.5, 10., 50.}) {
      for (const double ma : {40., 80., 100., 500., 3000.}) {
         const double beta = std::atan(tb);
         const double sb = std::sin(beta);
         const double cb = std::cos(beta);
         const double ma2 = ma * ma;
         const double mz2 = mz * mz;

         Eigen::Matrix2d mm_hh;
         mm_hh << ma2 * sb * sb + mz2 * cb * cb, -(ma2 + mz2) * sb * cb,
            -(ma2 + mz2) * sb * cb, ma2 * cb * cb + mz2 * sb * sb;
         // with the gauge-fixing term in Feynman gauge
         Eigen::Matrix2d mm_ah;
         mm_ah << ma2 * sb * sb + mz2 * cb * cb, (ma2 - mz2) * sb * cb,
            (ma2 - mz2) * sb * cb, ma2 * cb * cb + mz2 * sb * sb;

         const double root =
            std::sqrt(std::pow(ma2 + mz2, 2) -
                      4 * ma2 * mz2 * std::pow(std::cos(2 * beta), 2));
         const double mh = std::sqrt((ma2 + mz2 - root) / 2);
         const double mH = std::sqrt((ma2 + mz2 + root) / 2);
         // cos(2 alpha) and sin(2 alpha) fix the quadrant
         const double alpha =
            0.5 * std::atan2(-(ma2 + mz2) * std::sin(2 * beta),
                             -(ma2 - mz2) * std::cos(2 * beta));

         const auto check = [&](const mssm_higgs_doublets::Parameters& pars) {
            BOOST_CHECK_CLOSE_FRACTION(pars.mh, mh, 1e-9);
            BOOST_CHECK_CLOSE_FRACTION(pars.mH, mH, 1e-12);
            BOOST_CHECK_CLOSE_FRACTION(pars.alpha, alpha, 1e-10);
            BOOST_CHECK_CLOSE_FRACTION(pars.mA, ma, 1e-10);
         };

         BOOST_TEST_CONTEXT("tan(beta) = " << tb << ", mA = " << ma)
         {
            check(diagonalize<2>(mm_hh, mm_ah, tb));

            // singlets below, between and above the doublets, with and
            // without mixing
            for (const double ms : {30., 200., 5000.}) {
               for (const double mixing : {0., 0.1}) {
                  Eigen::Matrix3d mm_hh_3 = Eigen::Matrix3d::Zero();
                  mm_hh_3.topLeftCorner<2, 2>() = mm_hh;
                  mm_hh_3(2, 2) = ms * ms;
                  mm_hh_3(0, 2) = mm_hh_3(2, 0) = mixing * mh * ms;
                  Eigen::Matrix3d mm_ah_3 = Eigen::Matrix3d::Zero();
                  mm_ah_3.topLeftCorner<2, 2>() = mm_ah;
                  mm_ah_3(2, 2) = 1.21 * ms * ms;
                  // the Goldstone boson doesn't mix
                  mm_ah_3(0, 2) = mm_ah_3(2, 0) = mixing * ma * ms * sb;
                  mm_ah_3(1, 2) = mm_ah_3(2, 1) = mixing * ma * ms * cb;

                  BOOST_TEST_CONTEXT("ms = " << ms << ", mixing = " << mixing)
                  {
                     check(diagonalize<3>(mm_hh_3, mm_ah_3, tb));
                  }
               }
            }
         }
      }
   }
}
