// ====================================================================
// This file is part of FlexibleSUSY.
//
// FlexibleSUSY is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published
// by the Free Software Foundation, either version 3 of the License,
// or (at your option) any later version.
//
// FlexibleSUSY is distributed in the hope that it will be useful, but
// WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
// General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with FlexibleSUSY.  If not, see
// <http://www.gnu.org/licenses/>.
// ====================================================================

#include "derivative.hpp"
#include "numerics.h"
#include "pv.hpp"
#include "stopwatch.hpp"
#include "wrappers.hpp"
#include <array>
#include <cmath>
#include <limits>

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_pv

#include <boost/test/unit_test.hpp>
#include "numerics2.hpp"
#include "rk.hpp"
#include <Eigen/Dense>

using namespace std;
using namespace flexiblesusy;
using namespace flexiblesusy::passarino_veltman;

struct B0_args {
   double p{}, m1{}, m2{}, q{};
};

constexpr double TOL = 1e-4;
constexpr double sqr(double a) noexcept { return a*a; }

double refnfn(double x, double p, double m1, double m2, double q) noexcept
{
  using flexiblesusy::fast_log;
  const static std::complex<double> iEpsilon(0.0, TOL * 1.0e-20);

  return std::real(x *
    fast_log(((1 - x) * sqr(m1) + x * sqr(m2)
              - x * (1 - x) * sqr(p) - iEpsilon) / sqr(q)));
}

double integrandThreshbnr(double x, double p, double m1, double m2, double q) noexcept
{
  return refnfn(x, p, m1, m2, q);
}

Eigen::Array<double,1,1> dd(double x, double p, double m1, double m2, double q) noexcept
{
  Eigen::Array<double,1,1> dydx;
  dydx(0) = -integrandThreshbnr(x, p, m1, m2, q);
  return dydx;
}

// Returns real part of integral
double bIntegral(double p, double m1, double m2, double q) noexcept
{
  using namespace flexiblesusy;

  const double from = 0.0, to = 1.0, guess = 0.1, hmin = TOL * 1.0e-5;
  const double eps = TOL * 1.0e-3;
  Eigen::Array<double,1,1> v;
  v(0) = 1.0;

  try {
     runge_kutta::integrateOdes(v, from, to, eps, guess, hmin,
                                [p, m1, m2, q] (double x, const Eigen::Array<double,1,1>&) {
                                   return dd(x, p, m1, m2, q);
                                });
  } catch (...) {
     ERROR("B1 integral did not converge.");
     v(0) = 1.;
  }

  return v(0) - 1.0;
}

BOOST_AUTO_TEST_CASE(test_real_parts)
{
    BOOST_CHECK_CLOSE_FRACTION(ReA0 (2,     1),  0.61370563888010943, 1e-14);
    BOOST_CHECK_CLOSE_FRACTION(ReB0 (2,3,4, 1), -1.14772143349266490, 1e-14);
    BOOST_CHECK_CLOSE_FRACTION(ReB1 (2,3,4, 1),  0.59926550299197479, 1e-14);
    BOOST_CHECK_CLOSE_FRACTION(ReB00(2,3,4, 1), -0.24981786818504056, 1e-14);
}

static constexpr double scale  = 100;
static constexpr double scale2 = Sqr(scale);
static constexpr double p  = 91.0;
static constexpr double p2 = Sqr(p);

BOOST_AUTO_TEST_CASE( test_ReA0 )
{
   BOOST_CHECK_EQUAL(ReA0(0., scale2), 0.);
}

BOOST_AUTO_TEST_CASE( test_ReB0 )
{
   BOOST_CHECK_EQUAL(ReB0(0., 0., 0., scale2), 0.);

   BOOST_CHECK_CLOSE(ReB0(p2, 0., 0., scale2), 2. - log(p2/scale2), 1.0e-10);
   BOOST_CHECK_CLOSE(ReB0(0., p2, 0., scale2), 1. - log(p2/scale2), 1.0e-10);
   BOOST_CHECK_EQUAL(ReB0(0., 0., p2, scale2), ReB0(0., p2, 0., scale2));

   BOOST_CHECK_CLOSE(ReB0(p2, p2, 0., scale2), 2. - log(p2/scale2), 0.005);
   BOOST_CHECK_CLOSE(ReB0(0., p2, p2, scale2), 0. - log(p2/scale2), 0.005);
   BOOST_CHECK_EQUAL(ReB0(p2, 0., p2, scale2), ReB0(p2, p2, 0., scale2));

   BOOST_CHECK_CLOSE(ReB0(1., 1., 2., 1.), -0.263943507355163, 1.0e-9);
}

BOOST_AUTO_TEST_CASE( test_ReD1B0 )
{
   BOOST_CHECK_EQUAL(ReD1B0(0., 0., 0.), 0.);

   BOOST_CHECK_CLOSE_FRACTION(ReD1B0(0., p2, 0.), 1./(2.*p2), 2e-6);
   BOOST_CHECK_EQUAL(ReD1B0(0., 0., p2), ReD1B0(0., p2, 0.));
   BOOST_CHECK_CLOSE_FRACTION(ReD1B0(p2, 0., p2), ReD1B0(p2, p2, 0.), 1e-12);
}

BOOST_AUTO_TEST_CASE( test_ReD1B0_numerical )
{
   const std::vector<B0_args> vals = {
      {1e-2, 1., 0., 1. },
      {1e-2, 1., 1., 1. },
      {1e-2, 1., 1., 10.},
      {1e-2, 2., 1., 1. },
      {1e-2, 1., 2., 1. }
   };

   for (const auto v: vals) {
      auto db0 = [v](double p2) { return ReB0(p2, v.m1, v.m2, v.q); };
      const auto v1 = ReD1B0(v.p, v.m1, v.m2);
      const auto v2 = derivative_central<3>(db0, v.p);

      BOOST_CHECK_CLOSE_FRACTION(v1, v2, 0.01);
   }
}

BOOST_AUTO_TEST_CASE( test_ReB1 )
{
   BOOST_CHECK_EQUAL(ReB1(0., 0., 0., scale2), 0.);

   BOOST_CHECK_CLOSE(ReB1(p2, 0,0, scale2), -0.5*ReB0(p2, 0,0, scale2), 1e-10);
   BOOST_CHECK_CLOSE(ReB1(0,p2,p2, scale2), -0.5*ReB0(0,p2,p2, scale2), 1e-10);

   BOOST_CHECK(ReB1(0,1e300,0,1e-10) != 0.);
}

BOOST_AUTO_TEST_CASE( test_ReB1_integral )
{
   const std::vector<B0_args> vals = {
      {0.  , 1.  , 0., 1.},
      {1e-1, 1.  , 0., 1.},
      {1e-2, 1.  , 0., 1.},
      {1e-3, 1.  , 0., 1.},
      {1e-4, 1.  , 0., 1.},
      {1e-5, 1.  , 0., 1.},
      {0.  , 1.  , 1e-15, 1.},
      {1e-1, 1.  , 1e-15, 1.},
      {1e-2, 1.  , 1e-15, 1.},
      {1e-3, 1.  , 1e-15, 1.},
      {1e-4, 1.  , 1e-15, 1.},
      {1e-5, 1.  , 1e-15, 1.},
      {0.  , 1e20, 0., 1.},
      {1e-1, 1e20, 0., 1.},
      {1e-2, 1e20, 0., 1.},
      {1e-3, 1e20, 0., 1.},
      {1e-4, 1e20, 0., 1.},
      {1e-5, 1e20, 0., 1.},
      {0.  , 0.  , 1., 1.},
      {1e-1, 0.  , 1., 1.},
      {1e-2, 0.  , 1., 1.},
      {1e-3, 0.  , 1., 1.},
      {1e-4, 0.  , 1., 1.},
      {1e-5, 0.  , 1., 1.},
      {0.  , 1e20, 1., 1.},
      {1e-1, 1e20, 1., 1.},
      {1e-2, 1e20, 1., 1.},
      {1e-3, 1e20, 1., 1.},
      {1e-4, 1e20, 1., 1.},
      {1e-5, 1e20, 1., 1.},
      {0.  , 0., 1e20, 1.},
      {1e-1, 0., 1e20, 1.},
      {1e-2, 0., 1e20, 1.},
      {1e-3, 0., 1e20, 1.},
      {1e-4, 0., 1e20, 1.},
      {1e-5, 0., 1e20, 1.},
      {1.  , 1.  , 1., 1.}
   };

   for (const auto v: vals) {
      const auto p = v.p;
      const auto m1 = v.m1;
      const auto m2 = v.m2;
      const auto q = v.q;

      const auto v1 = softsusy::b1(p,m1,m2,q);
      const auto v2 = bIntegral(p,m1,m2,q);
      BOOST_CHECK_CLOSE_FRACTION(v1, v2, 8e-5);
   }
}

BOOST_AUTO_TEST_CASE( test_ReB00 )
{
   BOOST_CHECK_EQUAL(ReB00(0., 0., 0., scale2), 0.);
}

BOOST_AUTO_TEST_CASE( test_ReB22 )
{
   BOOST_CHECK_EQUAL(ReB22(0., 0., 0., scale2), 0.);
}

BOOST_AUTO_TEST_CASE( test_ReH0 )
{
   BOOST_CHECK_EQUAL(ReH0(0., 0., 0., scale2), 0.);
}

BOOST_AUTO_TEST_CASE( test_ReF0 )
{
   BOOST_CHECK_EQUAL(ReF0(0., 0., 0., scale2), 0.);
}

BOOST_AUTO_TEST_CASE( test_ReD1F0_numerical )
{
   const std::vector<B0_args> vals = {
      {1e-2, 1.  , 0., 1. },
      {1e-2, 1.  , 1., 1. },
      {1e-2, 1.  , 1., 10.},
      {1e-2, 2.  , 1., 1. },
      {1e-2, 1.  , 2., 1. }
   };

   for (const auto v: vals) {
      auto df0 = [v](double p2) { return ReF0(p2, v.m1, v.m2, v.q); };
      const auto v1 = ReD1F0(v.p, v.m1, v.m2, v.q);
      const auto v2 = derivative_central<3>(df0, v.p);

      BOOST_CHECK_CLOSE_FRACTION(v1, v2, 0.01);
   }
}

BOOST_AUTO_TEST_CASE( test_ReG0 )
{
   BOOST_CHECK_EQUAL(ReG0(0., 0., 0., scale2), 0.);
}

BOOST_AUTO_TEST_CASE( test_ReD1G0_numerical )
{
   const std::vector<B0_args> vals = {
      {1e-2, 1.  , 0., 1. },
      {1e-2, 1.  , 1., 1. },
      {1e-2, 1.  , 1., 10.},
      {1e-2, 2.  , 1., 1. },
      {1e-2, 1.  , 2., 1. }
   };

   for (const auto v: vals) {
      auto dg0 = [v](double p2) { return ReG0(p2, v.m1, v.m2, v.q); };
      const auto v1 = ReD1G0(v.p, v.m1, v.m2, v.q);
      const auto v2 = derivative_central<3>(dg0, v.p);

      BOOST_CHECK_CLOSE_FRACTION(v1, v2, 0.01);
   }
}

#if defined(ENABLE_LOOPTOOLS) || defined(ENABLE_FFLITE)

const double eps = numeric_limits<double>::min();
const complex<double> neg_m2 = complex<double>(-0.1, -eps);

BOOST_AUTO_TEST_CASE(test_negative_m2)
{
    BOOST_CHECK_SMALL(abs(A0 (neg_m2,1) -
	complex<double>(-0.3302585092994046,-0.3141592653589793)), 1e-14);

    BOOST_CHECK_SMALL(abs(B0 (2,neg_m2,4, 1) -
	complex<double>(0.04191013584834996,0.14336849876951852)), 1e-14);
    BOOST_CHECK_SMALL(abs(B0 (2,3,neg_m2, 1) -
	complex<double>(0.49731133798115157,0.24955609428693504)), 1e-14);

    BOOST_CHECK_SMALL(abs(B1 (2,neg_m2,4, 1) -
	complex<double>(0.32573255511542315,-0.003271354485747599)), 1e-14);
    BOOST_CHECK_SMALL(abs(B1 (2,3,neg_m2, 1) -
	complex<double>(-0.6254665451021995,-0.2396442038760973)), 1e-14);

    BOOST_CHECK_SMALL(abs(B00(2,neg_m2,4, 1) -
	complex<double>(0.16595591599028536,-0.003633975888972291)), 1e-14);
    BOOST_CHECK_SMALL(abs(B00(2,3,neg_m2, 1) -
	complex<double>(0.2828439119832702,-0.006501356567577554)), 1e-14);
}

#endif

// C0, D0, D00 at zero momenta for nearly degenerate masses (e.g. squarks
// split by quark masses, needed for the GIM cancellation of flavour-changing
// boxes), against the divided differences C0 = -g[m1^2, m2^2, m3^2],
// D0 = -g[m1^2, .., m4^2] (g = x log x), D00 = -k[m1^2, .., m4^2]/4
// (k = x^2 log x) evaluated with 80 digits (mpmath)
// Re B0(p^2, m1^2, m2^2) of softsusy::b0 for p != 0 in all kinematic regions,
// compared with the exact expression evaluated with 50 digits (mpmath)
BOOST_AUTO_TEST_CASE(test_softsusy_b0_regions)
{
   struct Point {
      double p, m1, m2, q, b0;
   };

   const Point points[] = {
      {100., 200., 500., 300., -0.35751644997026805799}, // p < m2 - m1
      {400., 200., 500., 300.,
       -0.12797240591601202191},                        // m2 - m1 < p < m1 + m2
      {900., 200., 500., 300., 0.70334164278422216359}, // p > m1 + m2
      {700., 200., 500., 300., 1.5019434563961072423},  // p = m1 + m2
      {300., 200., 500., 300., -0.24337222336418811999}, // p = m2 - m1
      {100., 0., 500., 300., -0.0013791160181044757209}, // m1 = 0, p < m2
      {500., 0., 500., 300., 0.97834875246801863359},    // m1 = 0, p = m2
      {900., 0., 500., 300., 0.42078519088099252109},    // m1 = 0, p > m2
      {900., 0., 0., 300., -0.19722457733621938279},     // m1 = m2 = 0
      {1., 500., 500., 300., -1.0216505808650480329},    // degenerate, small p
      {1., 500., 500.001, 300., -1.0216525808657146515}, // nearly degenerate
      {1., 1e-3, 1000., 300., -1.4079451086793363657}, // hierarchical, small p
      {2000., 1e-3, 1000., 300., -1.231904825142952825}, // hierarchical, p > m2
      {100., 0.000511, 0.000511, 173., 3.0962428183442311629}, // p >> m1 = m2
      {100., 1e-10, 1e-10, 173., 3.0962428170193751578}, // p >> m1 = m2 (tiny)
      {100., 0., 0.0024, 173., 3.0962428298497253078},   // m1 = 0, p >> m2
   };

   for (const auto& pt : points) {
      BOOST_TEST_MESSAGE("p = " << pt.p << ", m1 = " << pt.m1
                                << ", m2 = " << pt.m2);
      BOOST_CHECK_CLOSE_FRACTION(softsusy::b0(pt.p, pt.m1, pt.m2, pt.q), pt.b0,
                                 1e-14);
      BOOST_CHECK_CLOSE_FRACTION(softsusy::b0(pt.p, pt.m2, pt.m1, pt.q), pt.b0,
                                 1e-14);
   }
}

// Re B1 of softsusy::b1 (with the opposite sign) for p^2 << m^2, compared with
// the Feynman parameter integral evaluated with 40 digits (mpmath).  The masses
// cover the nearly degenerate region and one massless particle.
BOOST_AUTO_TEST_CASE(test_softsusy_b1_small_momentum)
{
   struct Point {
      double p, m1, m2, b1;
   };

   const double q = 1000.;

   const Point points[] = {
      {1.0, 1000.0, 1000.000495, -2.4666666699635877e-7},
      {1.0, 1000.000495, 1000.0, -8.1666691333593789e-8},
      {9.0, 1000.0, 1000.000495, 6.4200507069094308e-6},
      {9.0, 1000.000495, 1000.0, 6.5850520025866788e-6},
      {1.0, 1000.0, 1000.049499, -3.2915596586885236e-5},
      {1.0, 1000.049499, 1000.0, -1.6416336620799476e-5},
      {9.0, 1000.0, 1000.049499, -2.6249271234770143e-5},
      {9.0, 1000.049499, 1000.0, -9.7498792796051075e-6},
      {1.0, 1000.0, 1000.050499, -3.3582246687444494e-5},
      {1.0, 1000.050499, 1000.0, -1.6749670020538289e-5},
      {9.0, 1000.0, 1000.050499, -2.6915929334787719e-5},
      {9.0, 1000.050499, 1000.0, -1.0083218012504305e-5},
      {1.0, 1000.0, 1000.099995, -6.657834352368395e-5},
      {1.0, 1000.099995, 1000.0, -3.3248339957687423e-5},
      {9.0, 1000.0, 1000.099995, -5.9912422095555618e-5},
      {9.0, 1000.099995, 1000.0, -2.6582151913095035e-5},
      {1.0, 1000.0, 1000.499875, -0.00033312507495313476},
      {1.0, 1000.499875, 1000.0, -0.00016654169581302205},
      {9.0, 1000.0, 1000.499875, -0.00032646235101632486},
      {9.0, 1000.499875, 1000.0, -0.00015987763985964071},
      {1.0, 1000.0, 1004.987562, -0.0033208166749785858},
      {1.0, 1004.987562, 1000.0, -0.0016624335447783724},
      {9.0, 1000.0, 1004.987562, -0.003314189689486617},
      {9.0, 1004.987562, 1000.0, -0.0016557933579994106},
      {1.0, 1000.0, 1019.803903, -0.013137414976822332},
      {1.0, 1019.803903, 1000.0, -0.006600963876801635},
      {9.0, 1000.0, 1019.803903, -0.013130904109590342},
      {9.0, 1019.803903, 1000.0, -0.0065944017381966616},
      {1.0, 1000.0, 1029.563014, -0.019563800774319161},
      {1.0, 1029.563014, 1000.0, -0.0098534141450808339},
      {9.0, 1000.0, 1029.563014, -0.019557364850271654},
      {9.0, 1029.563014, 1000.0, -0.0098469027850736219},
      {1.0, 1000.0, 1224.744871, -0.14180227310804498},
      {1.0, 1224.744871, 1000.0, -0.074592916435025692},
      {9.0, 1000.0, 1224.744871, -0.14179711340026207},
      {9.0, 1224.744871, 1000.0, -0.074587322575387688},
      {1.0, 1000.0, 0.0, 0.75000033333345833},
      {1.0, 0.0, 1000.0, 0.25000016666670833},
      {9.0, 1000.0, 0.0, 0.75002700082016043},
      {9.0, 0.0, 1000.0, 0.25001350027338386},
   };

   for (const auto& pt : points) {
      BOOST_TEST_MESSAGE("p = " << pt.p << ", m1 = " << pt.m1
                                << ", m2 = " << pt.m2);
      BOOST_CHECK_SMALL(softsusy::b1(pt.p, pt.m1, pt.m2, q) - pt.b1, 1e-13);
   }
}

BOOST_AUTO_TEST_CASE(test_zero_momentum_nearly_degenerate)
{
   struct Data {
      std::array<double, 4> m;
      double c0, d0, d00;
   };
   const Data data[] = {
      {{1000., 1000.000004, 2000., 3000.},
       -2.8279749325185581e-7,
       1.9762557475993052e-14,
       -2.6233618991979588e-8},
      {{1000., 1000.0004, 1500., 1500.00001},
       -3.6773942670481492e-7,
       6.9387855938163225e-14,
       -5.2904187190577993e-8},
      {{1000., 1000.000000001, 1000.000000002, 1200.},
       -4.99999999999e-7,
       1.3751310613937842e-13,
       -7.5495281789573767e-8},
      {{1000., 1000.000004, 1000.000008, 1000.000012},
       -4.9999999600000002e-7,
       1.6666666266666673e-13,
       -8.3333332333333342e-8},
      {{0., 100., 1000., 1000.000001},
       -4.6516870565536276e-6,
       3.6885727779560425e-12,
       -2.4077856780510989e-7},
      {{1.7, 1000., 1000.000001, 80.},
       -9.9996602900114526e-7,
       4.1068474594070824e-12,
       -2.4342055131523498e-7},
   };

   for (const auto& d : data) {
      BOOST_TEST_MESSAGE("masses " << d.m[0] << ", " << d.m[1] << ", " << d.m[2]
                                   << ", " << d.m[3]);
      BOOST_CHECK_CLOSE_FRACTION(softsusy::c0(d.m[0], d.m[1], d.m[2]), d.c0,
                                 1e-12);
      BOOST_CHECK_CLOSE_FRACTION(softsusy::d0(d.m[0], d.m[1], d.m[2], d.m[3]),
                                 d.d0, 1e-12);
      BOOST_CHECK_CLOSE_FRACTION(softsusy::d27(d.m[0], d.m[1], d.m[2], d.m[3]),
                                 d.d00, 1e-12);
   }

   // exactly degenerate masses
   const double m = 1000.;
   BOOST_CHECK_CLOSE_FRACTION(softsusy::c0(m, m, m), -0.5 / (m * m), 1e-14);
   BOOST_CHECK_CLOSE_FRACTION(softsusy::d0(m, m, m, m),
                              1. / (6. * std::pow(m, 4)), 1e-14);
   BOOST_CHECK_CLOSE_FRACTION(softsusy::d27(m, m, m, m), -1. / (12. * m * m),
                              1e-14);
}

// masses whose squares differ by 1% to 100%, where the recursion of the
// divided differences lost up to 1e-8 to cancellations; references from
// Lagrange's formula with 60 digits (mpmath)
BOOST_AUTO_TEST_CASE(test_zero_momentum_moderate_spread)
{
   struct Data {
      std::array<double, 4> m;
      double c0, d0, d00;
   };
   // clang-format off
   const Data data[] = {
      // masses m1, m2, m3, m4                     c0                      d0                      d00
      {{  80.379 ,   91.1876,  100.    ,  110.    }, -6.1016915641217563e-5,  2.0233711781012914e-9 , -9.1335310965479844e-6},
      {{1000.    , 1020.    , 1050.    , 1080.    }, -4.7745882581645990e-7,  1.4389481169497553e-13, -7.7404979363860110e-8},
      {{ 500.    ,  505.    ,  520.    ,  540.    }, -1.9349646630384014e-6,  2.3472965686218471e-12, -3.1262324590706770e-7},
      {{  91.1876,   80.379 ,   85.    ,   95.    }, -6.8361905200972721e-5,  2.7974711941414303e-9 , -1.0778681918461578e-5},
      {{1000.    , 1010.    , 1300.    , 1400.    }, -4.1083941508120791e-7,  8.7491578542899308e-14, -5.9838980284281317e-8},
   };
   // clang-format on

   for (const auto& d : data) {
      BOOST_TEST_MESSAGE("masses " << d.m[0] << ", " << d.m[1] << ", " << d.m[2]
                                   << ", " << d.m[3]);
      BOOST_CHECK_CLOSE_FRACTION(softsusy::c0(d.m[0], d.m[1], d.m[2]), d.c0,
                                 1e-13);
      BOOST_CHECK_CLOSE_FRACTION(softsusy::d0(d.m[0], d.m[1], d.m[2], d.m[3]),
                                 d.d0, 1e-13);
      BOOST_CHECK_CLOSE_FRACTION(softsusy::d27(d.m[0], d.m[1], d.m[2], d.m[3]),
                                 d.d00, 1e-13);
   }
}
