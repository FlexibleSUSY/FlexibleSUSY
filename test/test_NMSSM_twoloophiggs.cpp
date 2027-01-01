#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_NMSSM_twoloophiggs

#include <boost/test/unit_test.hpp>

#include "mssm_twoloophiggs.hpp"
#include "nmssm_twoloophiggs.hpp"

#include <Eigen/Core>

#include <cmath>
#include <numbers>
#include <utility>

using namespace flexiblesusy;

namespace
{

struct Point {
   double tanb = 39.;
   double vev2 = 246. * 246.;
   double scale2 = 1000. * 1000.;
   double as = 0.09;
   double mg = 2200.;
   double mt = 150., mst12 = 1100. * 1100., mst22 = 1600. * 1600., sxt = 0.3;
   double mb = 2.4, msb12 = 1400. * 1400., msb22 = 1700. * 1700., sxb = 0.2;
   double lam = 0.3;
   double mu =
      -150.; ///< mu in the convention of the routines (= -mu_eff of SARAH)
   [[nodiscard]] double svev() const
   {
      return -mu / lam;
   } ///< v_S/sqrt(2), with its sign
};

Eigen::Matrix3d pseudoscalar_at_as(const Point& p)
{
   return nmssm_twoloophiggs::
      self_energy_pseudoscalar_2loop_at_as_nmssm_with_tadpoles(
         p.mt, p.mg, p.mst12, p.mst22, p.sxt, std::sqrt(1. - p.sxt * p.sxt),
         p.scale2, p.tanb, p.vev2, p.lam, p.svev(), p.as);
}

Eigen::Matrix3d pseudoscalar_ab_as(const Point& p)
{
   return nmssm_twoloophiggs::
      self_energy_pseudoscalar_2loop_ab_as_nmssm_with_tadpoles(
         p.mb, p.mg, p.msb12, p.msb22, p.sxb, std::sqrt(1. - p.sxb * p.sxb),
         p.scale2, 1. / p.tanb, p.vev2, p.lam, p.svev(), p.as);
}

Eigen::Matrix3d higgs_at_as(const Point& p)
{
   return nmssm_twoloophiggs::self_energy_higgs_2loop_at_as_nmssm(
      p.mt, p.mg, p.mst12, p.mst22, p.sxt, std::sqrt(1. - p.sxt * p.sxt),
      p.scale2, p.tanb, p.vev2, p.lam, p.svev(), p.as, p.mu);
}

Eigen::Matrix3d higgs_ab_as_with_tadpoles_added(const Point& p)
{
   return nmssm_twoloophiggs::self_energy_higgs_2loop_ab_as_nmssm(
      p.mb, p.mg, p.msb12, p.msb22, p.sxb, std::sqrt(1. - p.sxb * p.sxb),
      p.scale2, 1. / p.tanb, p.vev2, p.lam, p.svev(), p.as, p.mu);
}

Eigen::Matrix3d higgs_ab_as(const Point& p)
{
   return nmssm_twoloophiggs::self_energy_higgs_2loop_ab_as_nmssm_with_tadpoles(
      p.mb, p.mg, p.msb12, p.msb22, p.sxb, std::sqrt(1. - p.sxb * p.sxb),
      p.scale2, 1. / p.tanb, p.vev2, p.lam, p.svev(), p.as);
}

/// neutral Goldstone direction in the basis (Im H_d^0, Im H_u^0, Im S)
Eigen::Vector3d goldstone(double tanb)
{
   const double cb = 1. / std::sqrt(1. + tanb * tanb);
   return {cb, -tanb * cb, 0.};
}

/// heavy CP-odd doublet direction A_NSM in the same basis
Eigen::Vector3d a_nsm(double tanb)
{
   const double cb = 1. / std::sqrt(1. + tanb * tanb);
   return {tanb * cb, cb, 0.};
}

double rel_asymmetry(const Eigen::Matrix3d& m)
{
   return (m - m.transpose()).cwiseAbs().maxCoeff() / m.cwiseAbs().maxCoeff();
}

} // anonymous namespace

// The O(ab as) results are obtained from the O(at as) ones with H_u <-> H_d
// exchanged; the exchange must keep the matrices symmetric.
BOOST_AUTO_TEST_CASE(test_ab_as_symmetric)
{
   for (const double lam : {0.3, -0.3}) {
      Point p;
      p.lam = lam;
      BOOST_TEST_CONTEXT("lambda = " << lam)
      {
         BOOST_CHECK_SMALL(rel_asymmetry(pseudoscalar_ab_as(p)), 1e-14);
         BOOST_CHECK_SMALL(rel_asymmetry(higgs_ab_as(p)), 1e-14);
      }
   }
}

// The tadpole-subtracted CP-odd mass matrix derived from the effective
// potential must have the Goldstone boson as a zero mode.
BOOST_AUTO_TEST_CASE(test_goldstone_zero_mode)
{
   for (const double lam : {0.3, -0.3}) {
      for (const double mu : {150., -150.}) {
         Point p;
         p.lam = lam;
         p.mu = mu;
         const Eigen::Vector3d g = goldstone(p.tanb);
         const Eigen::Matrix3d mt = pseudoscalar_at_as(p);
         const Eigen::Matrix3d mb = pseudoscalar_ab_as(p);
         BOOST_TEST_CONTEXT("lambda = " << lam << ", mu = " << mu)
         {
            BOOST_CHECK_SMALL((mt * g).norm() / mt.cwiseAbs().maxCoeff(),
                              1e-10);
            BOOST_CHECK_SMALL((mb * g).norm() / mb.cwiseAbs().maxCoeff(),
                              1e-10);
            // the lower triangle (read by the eigenvalue solvers) alone
            const Eigen::Matrix3d mb_lower = mb.selfadjointView<Eigen::Lower>();
            BOOST_CHECK_SMALL((mb_lower * g).norm() / mb.cwiseAbs().maxCoeff(),
                              1e-10);
         }
      }
   }
}

// For lambda -> 0 at fixed mu, the doublet part must reproduce the MSSM
// result with the same mu. This fixes the argument svev = -mu/lambda
// (= v_S/sqrt(2) with its sign, as FlexibleSUSY passes mu = -mu_eff).
BOOST_AUTO_TEST_CASE(test_mssm_limit)
{
   for (const double lam : {1e-4, -1e-4}) {
      for (const double mu : {150., -150.}) {
         Point p;
         p.lam = lam;
         p.mu = mu;
         p.tanb = 5.;
         const double gs = std::sqrt(4. * std::numbers::pi * p.as);
         const Eigen::Vector3d a = a_nsm(p.tanb);

         const double dma2_t = mssm_twoloophiggs::
            self_energy_pseudoscalar_2loop_at_as_mssm_with_tadpoles(
               p.mt * p.mt, p.mg, p.mst12, p.mst22, p.sxt,
               std::sqrt(1. - p.sxt * p.sxt), p.scale2, p.mu, p.tanb, p.vev2,
               gs);
         const double dma2_b = mssm_twoloophiggs::
            self_energy_pseudoscalar_2loop_ab_as_mssm_with_tadpoles(
               p.mb * p.mb, p.mg, p.msb12, p.msb22, p.sxb,
               std::sqrt(1. - p.sxb * p.sxb), p.scale2, p.mu, 1. / p.tanb,
               p.vev2, gs);

         BOOST_TEST_CONTEXT("lambda = " << lam << ", mu = " << mu)
         {
            BOOST_CHECK_CLOSE_FRACTION(a.dot(pseudoscalar_at_as(p) * a), dma2_t,
                                       1e-6);
            BOOST_CHECK_CLOSE_FRACTION(a.dot(pseudoscalar_ab_as(p) * a), dma2_b,
                                       1e-6);
         }
      }
   }
}

// At O(at as) (O(ab as)) the effective potential depends on S only through
// mu_eff H_d (mu_eff H_u), i.e. through the stop (sbottom) mixing. Hence the
// tadpoles T_i = (1/v_i) dV/dv_i obey vS^2 T_S = vd^2 T_d (vu^2 T_u), and the
// second derivatives that FlexibleSUSY adds to the CP-even mass matrix
// (tadpole-subtracted matrix + tadpoles) obey
// d^2V/dS^2 = (vd/vS)^2 d^2V/dHd^2 ((vu/vS)^2 d^2V/dHu^2).
BOOST_AUTO_TEST_CASE(test_singlet_tadpole)
{
   for (const double lam : {0.3, -0.3}) {
      for (const double mu : {150., -150.}) {
         Point p;
         p.lam = lam;
         p.mu = mu;
         const double gs = std::sqrt(4. * std::numbers::pi * p.as);
         const double cb = 1. / std::sqrt(1. + p.tanb * p.tanb);
         const double vd = std::sqrt(p.vev2) * cb;
         const double vu = std::sqrt(p.vev2) * p.tanb * cb;
         const double vs = std::numbers::sqrt2 * p.svev();

         const Eigen::Vector3d tt =
            nmssm_twoloophiggs::tadpole_higgs_2loop_at_as_nmssm(
               p.mt * p.mt, p.mg, p.mst12, p.mst22, p.sxt,
               std::sqrt(1. - p.sxt * p.sxt), p.scale2, p.mu, p.tanb, p.vev2,
               gs, p.svev());
         const Eigen::Vector3d tb =
            nmssm_twoloophiggs::tadpole_higgs_2loop_ab_as_nmssm(
               p.mb * p.mb, p.mg, p.msb12, p.msb22, p.sxb,
               std::sqrt(1. - p.sxb * p.sxb), p.scale2, p.mu, 1. / p.tanb,
               p.vev2, gs, p.svev());
         const Eigen::Matrix3d st = higgs_at_as(p);
         const Eigen::Matrix3d sb = higgs_ab_as_with_tadpoles_added(p);

         BOOST_TEST_CONTEXT("lambda = " << lam << ", mu = " << mu)
         {
            BOOST_CHECK_CLOSE_FRACTION(vs * vs * tt(2), vd * vd * tt(0), 1e-12);
            BOOST_CHECK_CLOSE_FRACTION(vs * vs * tb(2), vu * vu * tb(1), 1e-12);
            BOOST_CHECK_CLOSE_FRACTION(vs * vs * st(2, 2), vd * vd * st(0, 0),
                                       1e-10);
            BOOST_CHECK_CLOSE_FRACTION(vs * vs * sb(2, 2), vu * vu * sb(1, 1),
                                       1e-10);
         }
      }
   }
}

// (M3, mu, sin(theta)) -> -(M3, mu, sin(theta)) is an R rotation, i.e. the
// same physical point.  In the NMSSM the sign of mu is the one of v_S; the
// singlet-doublet mixing elements change their sign with it.
BOOST_AUTO_TEST_CASE(test_sign_of_gluino_mass)
{
   const Point p;
   Point m = p;
   m.mg = -p.mg;
   m.mu = -p.mu;
   m.sxt = -p.sxt;
   m.sxb = -p.sxb;

   const Eigen::Matrix3d flip = Eigen::Vector3d(1., 1., -1.).asDiagonal();
   const auto rel_diff = [&flip](const Eigen::Matrix3d& a,
                                 const Eigen::Matrix3d& b) {
      return (a - flip * b * flip).cwiseAbs().maxCoeff() /
             a.cwiseAbs().maxCoeff();
   };

   BOOST_CHECK_SMALL(rel_diff(higgs_at_as(p), higgs_at_as(m)), 1e-10);
   BOOST_CHECK_SMALL(rel_diff(higgs_ab_as(p), higgs_ab_as(m)), 1e-10);
   BOOST_CHECK_SMALL(rel_diff(pseudoscalar_at_as(p), pseudoscalar_at_as(m)),
                     1e-10);
   BOOST_CHECK_SMALL(rel_diff(pseudoscalar_ab_as(p), pseudoscalar_ab_as(m)),
                     1e-10);

   // same check of the MSSM functions, also in their special cases
   // sin(theta) = 0 and equal stop masses
   const double gs = std::sqrt(4. * std::numbers::pi * p.as);
   const auto mssm = [&](double sign, double sxt, double mst22) {
      return mssm_twoloophiggs::self_energy_higgs_2loop_at_as_mssm(
         p.mt * p.mt, sign * p.mg, p.mst12, mst22, sign * sxt,
         std::sqrt(1. - sxt * sxt), p.scale2, sign * p.mu, p.tanb, p.vev2, gs);
   };

   for (const auto& [sxt, mst22] :
        {std::pair(p.sxt, p.mst22), std::pair(0., p.mst22),
         std::pair(0., p.mst12)}) {
      const Eigen::Matrix2d a = mssm(1., sxt, mst22);
      const Eigen::Matrix2d b = mssm(-1., sxt, mst22);
      BOOST_TEST_CONTEXT("sxt = " << sxt << ", mst22 = " << mst22)
      {
         BOOST_CHECK(a.allFinite());
         BOOST_CHECK_SMALL(
            (a - b).cwiseAbs().maxCoeff() / a.cwiseAbs().maxCoeff(), 1e-10);
      }
   }
}

// At zero mixing it must not matter whether the lighter squark is
// left-handed (theta = 0) or right-handed (theta = pi/2, where
// cos(theta) is zero up to rounding errors).
// The tolerance is the effect of the mixing of 1e-5, by which the
// routine replaces zero mixing (Xb = 6 GeV vs. mu tan(beta) = 5850 GeV).
BOOST_AUTO_TEST_CASE(test_zero_mixing_right_handed_squark_lighter)
{
   using Function =
      Eigen::Matrix3d (*)(double, double, double, double, double, double,
                          double, double, double, double, double, double);

   const auto check = [](Function f, double mq, double m12, double m22,
                         double tanb) {
      const Point p;
      const auto calc = [&](double m12_, double m22_, double s, double c) {
         return f(mq, p.mg, m12_, m22_, s, c, p.scale2, tanb, p.vev2, p.lam,
                  p.svev(), p.as);
      };
      const double pi_half = std::numbers::pi / 2;
      const Eigen::Matrix3d left = calc(m12, m22, 0., 1.);

      for (const double theta : {pi_half, -pi_half}) {
         const Eigen::Matrix3d right =
            calc(m22, m12, std::sin(theta), std::cos(theta));
         BOOST_TEST_CONTEXT("theta = " << theta << ", mq = " << mq)
         {
            BOOST_CHECK_SMALL((right - left).cwiseAbs().maxCoeff() /
                                 left.cwiseAbs().maxCoeff(),
                              5e-3);
         }
      }
   };

   using namespace nmssm_twoloophiggs;
   const Point p;
   check(self_energy_higgs_2loop_at_as_nmssm_with_tadpoles, p.mt, p.mst12,
         p.mst22, p.tanb);
   check(self_energy_pseudoscalar_2loop_at_as_nmssm_with_tadpoles, p.mt,
         p.mst12, p.mst22, p.tanb);
   check(self_energy_higgs_2loop_ab_as_nmssm_with_tadpoles, p.mb, p.msb12,
         p.msb22, 1. / p.tanb);
   check(self_energy_pseudoscalar_2loop_ab_as_nmssm_with_tadpoles, p.mb,
         p.msb12, p.msb22, 1. / p.tanb);
}

// lambda = 0 with finite v_S: the singlet decouples, all elements with a
// singlet index vanish (they contain lambda^2/mu with mu = lambda v_S)
BOOST_AUTO_TEST_CASE(test_lambda_0)
{
   const Point p;
   const double cxt = std::sqrt(1. - p.sxt * p.sxt);
   const auto higgs = [&](double lam) {
      return nmssm_twoloophiggs::
         self_energy_higgs_2loop_at_as_nmssm_with_tadpoles(
            p.mt, p.mg, p.mst12, p.mst22, p.sxt, cxt, p.scale2, p.tanb, p.vev2,
            lam, 500., p.as);
   };
   const auto pseudoscalar = [&](double lam) {
      return nmssm_twoloophiggs::
         self_energy_pseudoscalar_2loop_at_as_nmssm_with_tadpoles(
            p.mt, p.mg, p.mst12, p.mst22, p.sxt, cxt, p.scale2, p.tanb, p.vev2,
            lam, 500., p.as);
   };

   const Eigen::Matrix3d h = higgs(0.);
   const Eigen::Matrix3d a = pseudoscalar(0.);

   BOOST_REQUIRE(h.allFinite());
   BOOST_REQUIRE(a.allFinite());
   BOOST_CHECK_GT(std::abs(h(1, 1)), 1.);
   BOOST_CHECK_SMALL((h - higgs(1e-10)).cwiseAbs().maxCoeff(), 1e-4);
   BOOST_CHECK_SMALL((a - pseudoscalar(1e-10)).cwiseAbs().maxCoeff(), 1e-4);
   BOOST_CHECK_SMALL(h.col(2).cwiseAbs().maxCoeff(), 1e-10);
   BOOST_CHECK_SMALL(a.cwiseAbs().maxCoeff(), 1e-10);
}
