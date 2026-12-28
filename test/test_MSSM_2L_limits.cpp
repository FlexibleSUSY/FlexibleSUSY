#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_MSSM_2L_limits

#include <boost/test/unit_test.hpp>
#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

#include "mssm_twoloophiggs.hpp"
#include "mssm_twoloophiggs.h"

using namespace std;
using namespace flexiblesusy;

constexpr double sqr(double x) { return x*x; }

struct Point {
   double mt2 = sqr(173.34);
   double mg = 1000;
   double mst12 = sqr(4000);
   double mst22 = sqr(5000);
   double st = 0.0000001;
   double ct = sqrt (1. - sqr(st));
   double q2 = sqr(3000);
   double mu = 2000;
   double tb = 5;
   double v2 = sqr(245);
   double g3 = sqrt(4*M_PI*0.1184);
   // for O(at*at) corrections
   double mb2 = sqr(4.18);
   double mA2 = sqr(300);
   double msb12 = sqr(1500);
   double msb22 = sqr(2500);
   double sb = 0.0000001;
   double cb = sqrt (1. - sqr(sb));
};

// Pietro Slavich implementation of CP-even Mh correction O(at*as)
Eigen::Matrix<double, 2, 2> calc_dMh_at_as_PS(Point p)
{
   double S11, S22, S12;
   int OS = 0;

   dszhiggsfs_(&p.mt2, &p.mg, &p.mst12, &p.mst22, &p.st, &p.ct, &p.q2, &p.mu,
               &p.tb, &p.v2, &p.g3, &OS, &S11, &S22, &S12);

   Eigen::Matrix<double, 2, 2> result;
   result << S11, S12, S12, S22;

   return result;
}

// Pietro Slavich implementation of CP-even Mh correction O(at*at)
Eigen::Matrix<double, 2, 2> calc_dMh_at_at_PS(Point p)
{
   double S11, S22, S12;

   ddshiggsfs_(&p.mt2, &p.mb2, &p.mA2, &p.mst12, &p.mst22, &p.msb12, &p.msb22,
               &p.st, &p.ct, &p.sb, &p.cb, &p.q2, &p.mu, &p.tb, &p.v2, &S11,
               &S12, &S22);

   Eigen::Matrix<double, 2, 2> result;
   result << S11, S12, S12, S22;

   return result;
}

// Pietro Slavich implementation of CP-odd MA correction O(at*as)
double calc_dMA_at_as_PS(Point p)
{
   double result;

   dszoddfs_(&p.mt2, &p.mg, &p.mst12, &p.mst22, &p.st, &p.ct, &p.q2, &p.mu,
             &p.tb, &p.v2, &p.g3, &result);

   return result;
}

// Pietro Slavich implementation of CP-even tadpoles O(at*as)
Eigen::Matrix<double, 2, 1> calc_tad_at_as_PS(Point p)
{
   double t1, t2;

   ewsb2loopfs_(&p.mt2, &p.mg, &p.mst12, &p.mst22, &p.st, &p.ct, &p.q2, &p.mu,
                &p.tb, &p.v2, &p.g3, &t1, &t2);

   Eigen::Matrix<double, 2, 1> result;
   result << t1, t2;

   return result;
}

// Pietro Slavich implementation of CP-even tadpoles O(at*at)
Eigen::Matrix<double, 2, 1> calc_tad_at_at_PS(Point p)
{
   double t1, t2;

   ddstadfs_(&p.mt2, &p.mb2, &p.mA2, &p.mst12, &p.mst22, &p.msb12, &p.msb22,
             &p.st, &p.ct, &p.sb, &p.cb, &p.q2, &p.mu, &p.tb, &p.v2, &t1, &t2);

   Eigen::Matrix<double, 2, 1> result;
   result << t1, t2;

   return result;
}

// FlexibleSUSY wrapper for CP-even tadpoles O(at*as)
Eigen::Matrix<double, 2, 1> calc_tad_at_as_FS(Point p)
{
   return -mssm_twoloophiggs::tadpole_higgs_2loop_at_as_mssm(
      p.mt2, p.mg, p.mst12, p.mst22, p.st, p.ct, p.q2, p.mu, p.tb, p.v2, p.g3);
}

// FlexibleSUSY wrapper for CP-even tadpoles O(at*at)
Eigen::Matrix<double, 2, 1> calc_tad_at_at_FS(Point p)
{
   return -mssm_twoloophiggs::tadpole_higgs_2loop_at_at_mssm(
      p.mt2, p.mb2, p.mA2, p.mst12, p.mst22, p.msb12, p.msb22, p.st, p.ct, p.sb, p.cb,
      p.q2, p.mu, p.tb, p.v2);
}

// FlexibleSUSY wrapper for CP-even Mh correction O(at*as)
Eigen::Matrix<double, 2, 2> calc_dMh_at_as_FS(Point p)
{
   return -mssm_twoloophiggs::self_energy_higgs_2loop_at_as_mssm_with_tadpoles(
      p.mt2, p.mg, p.mst12, p.mst22, p.st, p.ct, p.q2, p.mu, p.tb,
      p.v2, p.g3, 0);
}

// FlexibleSUSY wrapper for CP-even Mh correction O(at*at)
Eigen::Matrix<double, 2, 2> calc_dMh_at_at_FS(Point p)
{
   return -mssm_twoloophiggs::self_energy_higgs_2loop_at_at_mssm_with_tadpoles(
      p.mt2, p.mb2, p.mA2, p.mst12, p.mst22, p.msb12, p.msb22,
      p.st, p.ct, p.sb, p.cb, p.q2, p.mu, p.tb, p.v2);
}

// FlexibleSUSY wrapper for CP-odd MA correction O(at*as)
double calc_dMA_at_as_FS(Point p)
{
   return -mssm_twoloophiggs::self_energy_pseudoscalar_2loop_at_as_mssm_with_tadpoles(
      p.mt2, p.mg, p.mst12, p.mst22, p.st, p.ct, p.q2, p.mu, p.tb,
      p.v2, p.g3);
}

BOOST_AUTO_TEST_CASE( MSSM_tadpole_at_as_st_0 )
{
   Point p_close, p_exact;
   p_close.st = 0.0000001;
   p_exact.st = 0;

   const auto tad_ps       = calc_tad_at_as_PS(p_close);
   const auto tad_fs_close = calc_tad_at_as_FS(p_close);
   const auto tad_fs_exact = calc_tad_at_as_FS(p_exact);

   BOOST_CHECK_EQUAL(tad_ps(0), tad_fs_close(0));
   BOOST_CHECK_EQUAL(tad_ps(1), tad_fs_close(1));

   BOOST_CHECK_CLOSE(tad_ps(0), tad_fs_exact(0), 1e-3);
   BOOST_CHECK_CLOSE(tad_ps(1), tad_fs_exact(1), 1e-3);

   BOOST_TEST_MESSAGE("Pietro Slavich: " << tad_ps.transpose());
   BOOST_TEST_MESSAGE("Limit st -> 0 : " << tad_fs_exact.transpose());
}

BOOST_AUTO_TEST_CASE( MSSM_tadpole_at_as_st_0_mst1_eq_mst2 )
{
   {
      Point p_close, p_exact;
      p_close.st = 0.0000001;
      p_close.mst12 = sqr(4000);
      p_close.mst22 = sqr(4000.01);
      p_exact.st = 0;
      p_exact.mst12 = sqr(4000);
      p_exact.mst22 = sqr(4000);

      const auto tad_ps       = calc_tad_at_as_PS(p_close);
      const auto tad_fs_close = calc_tad_at_as_FS(p_close);
      const auto tad_fs_exact = calc_tad_at_as_FS(p_exact);

      BOOST_CHECK_CLOSE_FRACTION(tad_ps(0), tad_fs_close(0), 1e-5);
      BOOST_CHECK_CLOSE_FRACTION(tad_ps(1), tad_fs_close(1), 1e-5);

      BOOST_CHECK_CLOSE(tad_ps(0), tad_fs_exact(0), 1e-3);
      BOOST_CHECK_CLOSE(tad_ps(1), tad_fs_exact(1), 1e-3);

      BOOST_TEST_MESSAGE("Pietro Slavich                : " << tad_ps.transpose());
      BOOST_TEST_MESSAGE("Limit st -> 0 and mst1 -> mst2: " << tad_fs_exact.transpose());
   }

   {
      const double eps = 1e-6;

      Point p_close, p_exact;
      p_close.st = eps;
      p_close.mst12 = sqr(3000);
      p_close.mst22 = sqr(3000*(1 + eps));
      p_close.mg = 3000*(1 + eps);
      p_exact.st = 0;
      p_exact.mst12 = sqr(3000);
      p_exact.mst22 = sqr(3000);
      p_exact.mg = 3000;

      const auto tad_ps       = calc_tad_at_as_PS(p_close);
      const auto tad_fs_close = calc_tad_at_as_FS(p_close);
      const auto tad_fs_exact = calc_tad_at_as_FS(p_exact);

      BOOST_CHECK(std::isfinite(tad_fs_exact(0)));
      BOOST_CHECK(std::isfinite(tad_fs_exact(1)));

      BOOST_CHECK_CLOSE_FRACTION(tad_ps(0), tad_fs_close(0), 3e-2);
      BOOST_CHECK_CLOSE_FRACTION(tad_ps(1), tad_fs_close(1), 3e-2);

      BOOST_CHECK_CLOSE_FRACTION(tad_ps(0), tad_fs_exact(0), 3e-2);
      BOOST_CHECK_CLOSE_FRACTION(tad_ps(1), tad_fs_exact(1), 1e-3);

      BOOST_TEST_MESSAGE("Pietro Slavich                : " << tad_ps.transpose());
      BOOST_TEST_MESSAGE("Limit st -> 0 and mst1 -> mst2: " << tad_fs_exact.transpose());
   }
}

BOOST_AUTO_TEST_CASE( MSSM_dMh_at_as_st_0 )
{
   Point p_close, p_exact;
   p_close.st = 0.0000001;
   p_exact.st = 0;

   const auto dMh_ps       = calc_dMh_at_as_PS(p_close);
   const auto dMh_fs_close = calc_dMh_at_as_FS(p_close);
   const auto dMh_fs_exact = calc_dMh_at_as_FS(p_exact);

   BOOST_CHECK_EQUAL(dMh_ps(0,0), dMh_fs_close(0,0));
   BOOST_CHECK_EQUAL(dMh_ps(0,1), dMh_fs_close(0,1));
   BOOST_CHECK_EQUAL(dMh_ps(1,0), dMh_fs_close(1,0));
   BOOST_CHECK_EQUAL(dMh_ps(1,1), dMh_fs_close(1,1));

   BOOST_CHECK_SMALL(dMh_ps(0,0), 1e-3);
   BOOST_CHECK_SMALL(dMh_fs_exact(0,0), 1e-3);
   BOOST_CHECK_CLOSE(dMh_ps(0,1), dMh_fs_exact(0,1), 1e-3);
   BOOST_CHECK_CLOSE(dMh_ps(1,0), dMh_fs_exact(1,0), 1e-3);
   BOOST_CHECK_CLOSE(dMh_ps(1,1), dMh_fs_exact(1,1), 1e-3);

   BOOST_TEST_MESSAGE("Pietro Slavich:\n" << dMh_ps);
   BOOST_TEST_MESSAGE("Limit st -> 0 :\n" << dMh_fs_exact);
}

BOOST_AUTO_TEST_CASE( MSSM_dMh_at_as_st_0_mst1_eq_mst2 )
{
   Point p_close, p_exact;
   p_close.st = 0.0000001;
   p_close.mst12 = sqr(4000);
   p_close.mst22 = sqr(4000.01);
   p_exact.st = 0;
   p_exact.mst12 = sqr(4000);
   p_exact.mst22 = sqr(4000);

   const auto dMh_ps       = calc_dMh_at_as_PS(p_close);
   const auto dMh_fs_close = calc_dMh_at_as_FS(p_close);
   const auto dMh_fs_exact = calc_dMh_at_as_FS(p_exact);

   BOOST_CHECK_SMALL(dMh_ps(0,0), 1e-6);
   BOOST_CHECK_SMALL(dMh_fs_close(0,0), 1e-6);
   BOOST_CHECK_CLOSE(dMh_ps(0,1), dMh_fs_close(0,1), 1e-3);
   BOOST_CHECK_CLOSE(dMh_ps(1,0), dMh_fs_close(1,0), 1e-3);
   BOOST_CHECK_CLOSE(dMh_ps(1,1), dMh_fs_close(1,1), 2e-3);

   BOOST_CHECK_SMALL(dMh_ps(0,0), 1e-3);
   BOOST_CHECK_SMALL(dMh_fs_exact(0,0), 1e-3);
   BOOST_CHECK_CLOSE(dMh_ps(0,1), dMh_fs_exact(0,1), 1e-3);
   BOOST_CHECK_CLOSE(dMh_ps(1,0), dMh_fs_exact(1,0), 1e-3);
   BOOST_CHECK_CLOSE(dMh_ps(1,1), dMh_fs_exact(1,1), 2e-3);

   BOOST_TEST_MESSAGE("Pietro Slavich                 :\n" << dMh_ps);
   BOOST_TEST_MESSAGE("Limit st -> 0 and mst1 -> mst2 :\n" << dMh_fs_exact);
}

// calculate st such that At = 0
double calc_st(Point p)
{
   if (p.mu == 0.)
      return 0.;

   return std::sqrt(p.mt2) * p.mu / (p.ct * (p.mst12 - p.mst22) * p.tb);
}

BOOST_AUTO_TEST_CASE( MSSM_dMA_at_as_At_0_mst1_eq_mst2 )
{
   Point p_close, p_exact;
   p_close.mu = p_exact.mu = 0;
   p_close.mst12 = sqr(4000);
   p_close.mst22 = sqr(4000.01);
   p_exact.mst12 = sqr(4000);
   p_exact.mst22 = sqr(4000);

   // fix st such that At = 0
   p_close.st = calc_st(p_close);
   p_exact.st = calc_st(p_exact);

   const auto dMA_ps       = calc_dMA_at_as_PS(p_close);
   const auto dMA_fs_close = calc_dMA_at_as_FS(p_close);
   const auto dMA_fs_exact = calc_dMA_at_as_FS(p_exact);

   BOOST_CHECK_CLOSE_FRACTION(dMA_ps, dMA_fs_close, 1e-5);
   BOOST_CHECK_CLOSE(dMA_ps, dMA_fs_exact, 1e-3);

   BOOST_TEST_MESSAGE("Pietro Slavich                : " << dMA_ps);
   BOOST_TEST_MESSAGE("Limit At -> 0 and mst1 -> mst2: " << dMA_fs_exact);
}

BOOST_AUTO_TEST_CASE( MSSM_dMA_at_as_mst1_eq_mst2 )
{
   // At != 0

   Point p_close, p_exact;
   p_close.st = 0.0000001;
   p_close.mst12 = sqr(4000);
   p_close.mst22 = sqr(4000.01);
   p_exact.st = 0;
   p_exact.mst12 = sqr(4000);
   p_exact.mst22 = sqr(4000);

   const auto dMA_ps       = calc_dMA_at_as_PS(p_close);
   const auto dMA_fs_close = calc_dMA_at_as_FS(p_close);
   const auto dMA_fs_exact = calc_dMA_at_as_FS(p_exact);

   BOOST_CHECK_CLOSE(dMA_ps, dMA_fs_close, 1e-3);
   BOOST_CHECK_CLOSE(dMA_ps, dMA_fs_exact, 1e-3);

   BOOST_TEST_MESSAGE("Pietro Slavich    : " << dMA_ps);
   BOOST_TEST_MESSAGE("Limit mst1 -> mst2: " << dMA_fs_exact);
}

namespace {

/// O((at + ab)^2) correction to the CP-even Higgs mass matrix,
/// including the correction to the CP-odd Higgs mass
Eigen::Matrix<double, 2, 2> calc_dMh_at_at(
   double mst12, double mst22, double st, double ct,
   double msb12, double msb22, double sb, double cb)
{
   const Point p;
   return mssm_twoloophiggs::self_energy_higgs_2loop_at_at_mssm(
      p.mt2, sqr(50.), p.mA2, mst12, mst22, msb12, msb22,
      st, ct, sb, cb, p.q2, p.mu, 40., p.v2);
}

/// O(atau^2) correction to the CP-even Higgs mass matrix, including
/// the correction to the CP-odd Higgs mass
Eigen::Matrix<double, 2, 2> calc_dMh_atau_atau(
   double mstau12, double mstau22, double stau, double ctau)
{
   const Point p;
   return mssm_twoloophiggs::self_energy_higgs_2loop_atau_atau_mssm(
      sqr(1.777), p.mA2, sqr(1200.), mstau12, mstau22,
      stau, ctau, p.q2, p.mu, 40., p.v2);
}

double max_rel_diff(const Eigen::Matrix<double, 2, 2>& a,
                    const Eigen::Matrix<double, 2, 2>& b)
{
   return (a - b).cwiseAbs().maxCoeff() / a.cwiseAbs().maxCoeff();
}

} // anonymous namespace

// The corrections must be invariant under theta -> theta + Pi,
// i.e. under (sin theta, cos theta) -> (-sin theta, -cos theta), for
// the stop, sbottom and stau mixing angles.
BOOST_AUTO_TEST_CASE( MSSM_2L_mixing_angle_plus_pi )
{
   const double st = std::sin(0.4), ct = std::cos(0.4);
   const double sb = std::sin(-0.7), cb = std::cos(-0.7);
   const double stau = std::sin(0.3), ctau = std::cos(0.3);
   const double mst12 = sqr(900), mst22 = sqr(1100);
   const double msb12 = sqr(950), msb22 = sqr(1050);
   const double mstau12 = sqr(800), mstau22 = sqr(1000);

   const auto at_at = calc_dMh_at_at(mst12, mst22, st, ct, msb12, msb22, sb, cb);
   const auto at_at_t = calc_dMh_at_at(mst12, mst22, -st, -ct, msb12, msb22, sb, cb);
   const auto at_at_b = calc_dMh_at_at(mst12, mst22, st, ct, msb12, msb22, -sb, -cb);
   const auto at_at_tb = calc_dMh_at_at(mst12, mst22, -st, -ct, msb12, msb22, -sb, -cb);

   BOOST_CHECK_SMALL(max_rel_diff(at_at, at_at_t), 1e-12);
   BOOST_CHECK_SMALL(max_rel_diff(at_at, at_at_b), 1e-12);
   BOOST_CHECK_SMALL(max_rel_diff(at_at, at_at_tb), 1e-12);

   const auto atau_atau = calc_dMh_atau_atau(mstau12, mstau22, stau, ctau);
   const auto atau_atau_tau = calc_dMh_atau_atau(mstau12, mstau22, -stau, -ctau);

   BOOST_CHECK_SMALL(max_rel_diff(atau_atau, atau_atau_tau), 1e-12);
}

// For theta = Pi/2 the corrections must be finite and equal to those
// for theta = 0 with interchanged masses.  theta = Pi/2 is returned
// by sfermions::diagonalize_sfermions_2x2() for vanishing mixing and
// mR < mL, e.g. for Xt = 0 and mU3 < mQ3.
BOOST_AUTO_TEST_CASE( MSSM_2L_mixing_angle_pi_half )
{
   const double st = std::sin(0.4), ct = std::cos(0.4);
   const double sb = std::sin(-0.7), cb = std::cos(-0.7);
   const double mst12 = sqr(900), mst22 = sqr(1100);
   const double msb12 = sqr(950), msb22 = sqr(1050);
   const double mstau12 = sqr(800), mstau22 = sqr(1000);

   // stop
   {
      const auto pi_half = calc_dMh_at_at(mst12, mst22, 1., 0., msb12, msb22, sb, cb);
      const auto zero = calc_dMh_at_at(mst22, mst12, 0., 1., msb12, msb22, sb, cb);
      BOOST_CHECK(pi_half.allFinite());
      BOOST_CHECK_SMALL(max_rel_diff(zero, pi_half), 1e-3);
   }

   // sbottom
   {
      const auto pi_half = calc_dMh_at_at(mst12, mst22, st, ct, msb12, msb22, 1., 0.);
      const auto zero = calc_dMh_at_at(mst12, mst22, st, ct, msb22, msb12, 0., 1.);
      BOOST_CHECK(pi_half.allFinite());
      BOOST_CHECK_SMALL(max_rel_diff(zero, pi_half), 1e-3);
   }

   // stau
   {
      const auto pi_half = calc_dMh_atau_atau(mstau12, mstau22, 1., 0.);
      const auto zero = calc_dMh_atau_atau(mstau22, mstau12, 0., 1.);
      BOOST_CHECK(pi_half.allFinite());
      BOOST_CHECK_SMALL(max_rel_diff(zero, pi_half), 1e-3);
   }
}

// The reference values were calculated with a quadruple precision version
// of the routines by P. Slavich.  For equal stop (stau) masses they were
// evaluated at a relative splitting of 1e-10.
BOOST_AUTO_TEST_CASE(MSSM_equal_sfermion_masses)
{
   struct Data {
      double delta; ///< relative splitting of the squared masses
      double mg, theta;
      std::array<double, 6>
         result; ///< self-energies (11, 12, 22), CP-odd, tadpoles
   };

   const auto check = [](const Data& d, const Eigen::Matrix2d& se,
                         double se_odd, const Eigen::Vector2d& tad,
                         double tol) {
      const double max = std::max(
         {std::abs(d.result[0]), std::abs(d.result[1]), std::abs(d.result[2])});

      BOOST_TEST_CONTEXT("delta = " << d.delta << ", mg = " << d.mg
                                    << ", theta = " << d.theta)
      {
         BOOST_CHECK_SMALL(se(0, 0) - d.result[0], tol * max);
         BOOST_CHECK_SMALL(se(0, 1) - d.result[1], tol * max);
         BOOST_CHECK_SMALL(se(1, 0) - d.result[1], tol * max);
         BOOST_CHECK_SMALL(se(1, 1) - d.result[2], tol * max);
         BOOST_CHECK_CLOSE_FRACTION(se_odd, d.result[3], tol);
         BOOST_CHECK_CLOSE_FRACTION(tad(0), d.result[4], tol);
         BOOST_CHECK_CLOSE_FRACTION(tad(1), d.result[5], tol);
      }
   };

   using namespace flexiblesusy::mssm_twoloophiggs;
   const double T2 = sqr(1500);
   const double v2 = sqr(246);

   // O(at*as)
   const std::vector<Data> at_as = {
      {0.,
       2000,
       0.,
       {0, -27.59424301, -2017.4362724, 1251.5232025, -1176.1395448,
        4448.133365}},
      {0.,
       1520,
       0.,
       {0, -28.180956712, -1967.9052024, -2097.4854558, 2006.1455856,
        6576.9586656}},
      {1e-8,
       2000,
       0.3,
       {-2.7409206642e-09, -27.594242699, -2017.4362656, 1251.5232418,
        -1176.1395849, 4448.1334001}},
      {1e-8,
       1520,
       0.3,
       {-1.3906313287e-08, -28.180956478, -1967.9051954, -2097.485514,
        2006.1456424, 6576.9586418}},
      {1e-5,
       2000,
       0.3,
       {-2.7402836109e-06, -27.593931376, -2017.4294749, 1251.562401,
        -1176.179537, 4448.1686065}},
      {1e-5,
       1520,
       0.3,
       {-1.3905920451e-05, -28.180721807, -1967.8982151, -2097.5436345,
        2006.2024164, 6576.9349111}},
      {1e-2,
       2000,
       0.,
       {0, -27.506480098, -2018.4192931, 1240.2047316, -1166.1081266,
        4461.9504658}},
      {1e-2,
       2000,
       0.3,
       {-0.0021122591193, -27.285917297, -2010.6933241, 1289.7778982,
        -1215.1918038, 4483.5336487}},
      {1e-2,
       1520,
       0.3,
       {-0.013518715698, -27.947343089, -1960.9631143, -2156.3112213,
        2063.6204067, 6552.6950708}}};

   for (const auto& d : at_as) {
      const double T1 = T2 * (1 + d.delta);
      const double s = std::sin(d.theta), c = std::cos(d.theta);

      check(d,
            self_energy_higgs_2loop_at_as_mssm_with_tadpoles(
               sqr(160), d.mg, T1, T2, s, c, T2, -500, 10, v2, 1.05),
            self_energy_pseudoscalar_2loop_at_as_mssm_with_tadpoles(
               sqr(160), d.mg, T1, T2, s, c, T2, -500, 10, v2, 1.05),
            tadpole_higgs_2loop_at_as_mssm(sqr(160), d.mg, T1, T2, s, c, T2,
                                           -500, 10, v2, 1.05),
            1e-5);
   }

   // O(atau^2)
   const std::vector<Data> atau_atau = {
      {0.,
       0,
       0.,
       {-3.1561164167e-05, 7.6381657705e-07, 0, -344.0960601, 41.803611266,
        -0.050689669243}},
      {1e-8,
       0,
       0.3,
       {-3.1561275924e-05, 7.6381896768e-07, 0, -344.09568391, 41.803705837,
        -0.050689978825}},
      {1e-5,
       0,
       0.3,
       {-3.1673314423e-05, 7.6623269743e-07, 1.2111427429e-10, -343.72000638,
        41.898052896, -0.050999023816}},
      {1e-2,
       0,
       0.,
       {-3.1850752456e-05, 7.6608223876e-07, 0, -343.7131096, 41.780487861,
        -0.050620234037}},
      {1e-2,
       0,
       0.3,
       {-0.00013892962959, 9.4959517678e-06, -5.4378674983e-07, -87.96258432,
        49.477284909, -0.17453018766}}};

   for (const auto& d : atau_atau) {
      const double T1 = T2 * (1 + d.delta);
      const double s = std::sin(d.theta), c = std::cos(d.theta);

      check(d,
            self_energy_higgs_2loop_atau_atau_mssm_with_tadpoles(
               3.1, 3e6, 2e6, T1, T2, s, c, 2e6, 500, 20, v2),
            self_energy_pseudoscalar_2loop_atau_atau_mssm_with_tadpoles(
               3.1, 3e6, 2e6, T1, T2, s, c, 2e6, 500, 20, v2),
            tadpole_higgs_2loop_atau_atau_mssm(3.1, 3e6, 2e6, T1, T2, s, c, 2e6,
                                               500, 20, v2),
            2e-3);
   }
}

// away from equal masses and vanishing mixing, the wrappers return the
// result of the routines by P. Slavich
BOOST_AUTO_TEST_CASE(MSSM_at_at_generic)
{
   Point p;
   p.st = std::sin(0.4);
   p.ct = std::cos(0.4);
   p.sb = std::sin(-0.7);
   p.cb = std::cos(-0.7);

   const auto se_ps = calc_dMh_at_at_PS(p);
   const auto se_fs = calc_dMh_at_at_FS(p);
   const auto tad_ps = calc_tad_at_at_PS(p);
   const auto tad_fs = calc_tad_at_at_FS(p);

   BOOST_CHECK_EQUAL(se_ps(0, 0), se_fs(0, 0));
   BOOST_CHECK_EQUAL(se_ps(0, 1), se_fs(0, 1));
   BOOST_CHECK_EQUAL(se_ps(1, 0), se_fs(1, 0));
   BOOST_CHECK_EQUAL(se_ps(1, 1), se_fs(1, 1));
   BOOST_CHECK_EQUAL(tad_ps(0), tad_fs(0));
   BOOST_CHECK_EQUAL(tad_ps(1), tad_fs(1));
}

// O((at + ab)^2) for equal squark masses and without squark mixing, where
// the routines by P. Slavich are 0/0.  The reference values were calculated
// with a quadruple precision version of them at relative splittings and
// mixings of 1e-7 and less.
BOOST_AUTO_TEST_CASE(MSSM_at_at_equal_squark_masses_no_mixing)
{
   struct Data {
      double mst1, mst2, msb1, msb2;
      std::array<double, 6>
         result; ///< self-energies (11, 12, 22), CP-odd, tadpoles
   };

   const std::vector<Data> data = {// no mixing
                                   {4000,
                                    5000,
                                    1500,
                                    2500,
                                    {-0.098134658, -2.57316184, 1073.642998,
                                     -5887.67816, 1806.46606, -24415.03517}},
                                   // equal stop masses
                                   {4000,
                                    4000,
                                    1500,
                                    2500,
                                    {-0.11111513, -2.80702751, 1115.126309,
                                     -4672.76520, 1601.99188, -22384.1913}},
                                   // equal sbottom masses
                                   {4000,
                                    5000,
                                    2500,
                                    2500,
                                    {-0.07941167, -1.83589484, 1022.978609,
                                     -5248.41365, 1402.17937, -22265.8186}},
                                   // all masses equal
                                   {4000,
                                    4000,
                                    4000,
                                    4000,
                                    {-0.05508712, -0.79058128, 999.761977,
                                     -3373.79239, 405.988966, -16227.8335}}};

   for (const auto& d : data) {
      // the limit must not depend on how it is approached
      for (const double eps : {0., 1e-12, 1e-9, 1e-7}) {
         const Point p;
         const double mst12 = sqr(d.mst1) * (1 + eps), mst22 = sqr(d.mst2);
         const double msb12 = sqr(d.msb1) * (1 + 2 * eps), msb22 = sqr(d.msb2);
         const double s = eps, c = std::sqrt(1 - sqr(eps));

         using namespace flexiblesusy::mssm_twoloophiggs;
         const auto se = self_energy_higgs_2loop_at_at_mssm_with_tadpoles(
            p.mt2, p.mb2, p.mA2, mst12, mst22, msb12, msb22, s, c, s, c, p.q2,
            p.mu, p.tb, p.v2);
         const auto se_odd =
            self_energy_pseudoscalar_2loop_at_at_mssm_with_tadpoles(
               p.mt2, p.mb2, p.mA2, mst12, mst22, msb12, msb22, s, c, s, c,
               p.q2, p.mu, p.tb, p.v2);
         const auto tad = tadpole_higgs_2loop_at_at_mssm(
            p.mt2, p.mb2, p.mA2, mst12, mst22, msb12, msb22, s, c, s, c, p.q2,
            p.mu, p.tb, p.v2);

         BOOST_TEST_CONTEXT("mst = (" << d.mst1 << ", " << d.mst2
                                      << "), msb = (" << d.msb1 << ", "
                                      << d.msb2 << "), eps = " << eps)
         {
            BOOST_CHECK_CLOSE_FRACTION(se(0, 0), d.result[0], 1e-4);
            BOOST_CHECK_CLOSE_FRACTION(se(0, 1), d.result[1], 1e-4);
            BOOST_CHECK_CLOSE_FRACTION(se(1, 0), d.result[1], 1e-4);
            BOOST_CHECK_CLOSE_FRACTION(se(1, 1), d.result[2], 1e-4);
            BOOST_CHECK_CLOSE_FRACTION(se_odd, d.result[3], 1e-4);
            BOOST_CHECK_CLOSE_FRACTION(tad(0), d.result[4], 1e-4);
            BOOST_CHECK_CLOSE_FRACTION(tad(1), d.result[5], 1e-4);
         }
      }
   }
}

// stau mixing angle close to pi/2: T1 <-> T2, sin <-> cos, up to a sign
BOOST_AUTO_TEST_CASE(MSSM_tadpole_atau_atau_small_cos)
{
   const double T1 = 1.3e6, T2 = 1e6;

   for (const double eps : {0., 1e-12, 1e-9, 1e-6}) {
      const Eigen::Vector2d a =
         mssm_twoloophiggs::tadpole_higgs_2loop_atau_atau_mssm(
            3.1, 4.3e6, 1.1e6, T1, T2, eps, 1., 1.7e6, 500, 20, sqr(246));
      const Eigen::Vector2d b =
         mssm_twoloophiggs::tadpole_higgs_2loop_atau_atau_mssm(
            3.1, 4.3e6, 1.1e6, T2, T1, 1., -eps, 1.7e6, 500, 20, sqr(246));

      BOOST_TEST_CONTEXT("eps = " << eps)
      {
         BOOST_CHECK_GT(std::abs(a(0)), 1);
         BOOST_CHECK_CLOSE_FRACTION(a(0), b(0), 1e-6);
         BOOST_CHECK_CLOSE_FRACTION(a(1), b(1), 1e-6);
      }
   }
}
