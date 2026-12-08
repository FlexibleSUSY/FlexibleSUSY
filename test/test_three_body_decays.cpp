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

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_three_body_decays

#include <boost/test/unit_test.hpp>

#include "decays/decay_functions.hpp"
#include "decays/three_body_decays.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <numbers>
#include <stdexcept>
#include <thread>
#include <vector>

using namespace flexiblesusy::three_body;

namespace
{

FFFF_diagram make_diagram(int pairing, Propagator p, std::complex<double> aL,
                          std::complex<double> aR, std::complex<double> bL,
                          std::complex<double> bR, double mass,
                          double width = 0.)
{
   FFFF_diagram d;
   d.pairing = pairing;
   d.propagator = p;
   d.aL = aL;
   d.aR = aR;
   d.bL = bL;
   d.bR = bR;
   d.mass = mass;
   d.width = width;
   d.kappa = p == Propagator::vector ? 1. / (mass * mass) : 0.;
   return d;
}

} // anonymous namespace

// one diagram of each kind; the reference values are calculated with
// explicit Dirac spinors by utils/three_body_decays/print_reference.py
BOOST_AUTO_TEST_CASE(test_FFFF_squared_amplitude)
{
   using C = std::complex<double>;
   const std::array<double, 4> masses{500., 120., 30., 7.};

   const auto diagrams = [](double width_ratio) {
      const auto d = [width_ratio](int pairing, Propagator p, C aL, C aR, C bL,
                                   C bR, double mass) {
         return make_diagram(pairing, p, aL, aR, bL, bR, mass,
                             width_ratio * mass);
      };
      return std::vector<FFFF_diagram>{
         d(1, Propagator::scalar, C(0.3, 0.1), C(-0.2, 0.4), C(0.7, -0.3),
           C(0.1, 0.2), 610.),
         d(1, Propagator::vector, C(0.5, -0.2), C(0.1, 0.3), C(-0.4, 0.1),
           C(0.6, 0.0), 91.2),
         d(2, Propagator::scalar, C(-0.1, 0.5), C(0.3, -0.3), C(0.2, 0.2),
           C(-0.5, 0.1), 720.),
         d(2, Propagator::vector, C(0.2, 0.2), C(-0.6, 0.1), C(0.3, -0.4),
           C(0.1, -0.1), 850.),
         d(3, Propagator::scalar, C(0.4, -0.1), C(0.2, 0.6), C(-0.3, -0.2),
           C(0.4, 0.3), 680.),
         d(3, Propagator::vector, C(-0.3, 0.3), C(0.5, 0.2), C(0.1, 0.5),
           C(-0.2, -0.4), 900.),
      };
   };

   // {s12, s23, sum over spins of |M|^2}
   const double reference_no_width[][3] = {
      {181030.59164526282, 4405.994321941107, 495.72424257442049},
      {39589.853782654354, 34433.456437226268, 12.070579877657352},
      {154733.93174213963, 29306.450698244538, 28.782663878949755},
   };
   // Gamma = 0.05 M for every propagator
   const double reference_width[][3] = {
      {181030.59164526282, 4405.994321941107, 490.23724456898827},
      {39589.853782654354, 34433.456437226268, 12.022719531420984},
      {154733.93174213963, 29306.450698244538, 28.75826569922426},
   };

   for (const auto& r : reference_no_width) {
      BOOST_CHECK_CLOSE_FRACTION(
         FFFF_squared_amplitude(masses, r[0], r[1], diagrams(0.)), r[2], 1e-12);
   }
   for (const auto& r : reference_width) {
      BOOST_CHECK_CLOSE_FRACTION(
         FFFF_squared_amplitude(masses, r[0], r[1], diagrams(0.05)), r[2],
         1e-12);
   }
}

// muon decay in the Fermi limit, Gamma = G_F^2 m^5/(192 pi^3) f(me^2/m^2)
// with f(x) = 1 - 8 x + 8 x^3 - x^4 - 12 x^2 log(x)
BOOST_AUTO_TEST_CASE(test_FFFF_width_muon_decay)
{
   const double g = 0.65;
   const double MW = 1e4;
   const double mmu = 1.;
   // [ubar_numu gamma^mu (g/sqrt2) PL u_mu][ubar_e gamma_mu (g/sqrt2) PL
   // v_nuebar]
   const std::vector<FFFF_diagram> diagrams{make_diagram(
      1, Propagator::vector, g / std::sqrt(2.), 0., g / std::sqrt(2.), 0., MW)};
   const double GF = std::sqrt(2.) * g * g / (8. * MW * MW);
   const double pi = std::numbers::pi;

   for (const double me : {0., 0.05, 0.3}) {
      const double x = me * me / (mmu * mmu);
      const double f = x > 0. ? 1. - 8. * x + 8. * x * x * x - x * x * x * x -
                                   12. * x * x * std::log(x)
                              : 1.;
      const double expected =
         GF * GF * std::pow(mmu, 5) / (192. * pi * pi * pi) * f;
      const auto width = FFFF_width({mmu, 0., me, 0.}, diagrams, {}, 1e-8);
      BOOST_TEST_MESSAGE("me = " << me << ": width = " << width.value << " +- "
                                 << width.error << ", expected " << expected);
      // corrections of order mmu^2/MW^2 = 1e-8
      BOOST_CHECK_CLOSE_FRACTION(width.value, expected, 1e-6);
      BOOST_CHECK_LT(width.error, 1e-6 * width.value);
   }
}

// below the threshold there is no phase space
BOOST_AUTO_TEST_CASE(test_FFFF_width_closed)
{
   const std::vector<FFFF_diagram> diagrams{
      make_diagram(1, Propagator::scalar, 1., 1., 1., 1., 100.)};
   const auto width = FFFF_width({10., 5., 3., 3.}, diagrams);
   BOOST_CHECK_EQUAL(width.value, 0.);
}

// a propagator that can go on shell is rejected
BOOST_AUTO_TEST_CASE(test_FFFF_width_resonant)
{
   const std::array<double, 4> masses{500., 120., 30., 7.};
   const auto Z = make_diagram(1, Propagator::vector, 1., 1., 1., 1., 91.2);
   const auto heavy = make_diagram(1, Propagator::vector, 1., 1., 1., 1., 400.);
   // pairing 3: q^2 = s12 in [(m1 + m2)^2, (m0 - m3)^2] = [150^2, 493^2]
   const auto S3 = make_diagram(3, Propagator::scalar, 1., 1., 1., 1., 200.);
   BOOST_CHECK(FFFF_is_resonant(masses, Z));
   BOOST_CHECK(!FFFF_is_resonant(masses, heavy));
   BOOST_CHECK(FFFF_is_resonant(masses, S3));
   BOOST_CHECK_THROW(FFFF_width(masses, std::vector<FFFF_diagram>{Z}),
                     std::invalid_argument);
   // with a width it is accepted
   const auto Z_width =
      make_diagram(1, Propagator::vector, 1., 1., 1., 1., 91.2, 2.5);
   BOOST_CHECK_NO_THROW(FFFF_width(masses, std::vector<FFFF_diagram>{Z_width}));
   BOOST_CHECK_NO_THROW(FFFF_width(masses, std::vector<FFFF_diagram>{heavy}));
}

// a colour matrix scales the diagonal and interference terms of the
// colour structures separately
BOOST_AUTO_TEST_CASE(test_FFFF_colour_matrix)
{
   using C = std::complex<double>;
   const std::array<double, 4> masses{500., 120., 30., 7.};
   auto D1 = make_diagram(1, Propagator::scalar, C(0.3, 0.1), C(-0.2, 0.4),
                          C(0.7, -0.3), C(0.1, 0.2), 610.);
   auto D2 = make_diagram(2, Propagator::vector, C(0.2, 0.2), C(-0.6, 0.1),
                          C(0.3, -0.4), C(0.1, -0.1), 850.);
   D1.colour = 0;
   D2.colour = 1;
   const std::vector<FFFF_diagram> both{D1, D2};
   const double s12 = 154733.93174213963, s23 = 29306.450698244538;

   const double sq1 =
      FFFF_squared_amplitude(masses, s12, s23, std::vector<FFFF_diagram>{D1});
   const double sq2 =
      FFFF_squared_amplitude(masses, s12, s23, std::vector<FFFF_diagram>{D2});
   const double sq12 = FFFF_squared_amplitude(masses, s12, s23, both);
   const double interference = sq12 - sq1 - sq2;

   const FFFF_colour_matrix colour{{3., 1.}, {1., 3.}};
   BOOST_CHECK_CLOSE_FRACTION(
      FFFF_squared_amplitude(masses, s12, s23, both, colour),
      3. * sq1 + 3. * sq2 + interference, 1e-12);

   // a complex (hermitian) colour matrix: a factor i in the colour
   // structure of D2 is the same as a factor i in its couplings
   auto D2i = D2;
   for (auto* c : {&D2i.aL, &D2i.aR}) {
      *c *= C(0., 1.);
   }
   const FFFF_colour_matrix colour_i{{C(3.), C(0., -1.)}, {C(0., 1.), C(3.)}};
   BOOST_CHECK_CLOSE_FRACTION(
      FFFF_squared_amplitude(masses, s12, s23, both, colour_i),
      FFFF_squared_amplitude(masses, s12, s23,
                             std::vector<FFFF_diagram>{D1, D2i}, colour),
      1e-12);
   // and it changes the interference
   BOOST_CHECK_GT(
      std::abs(FFFF_squared_amplitude(masses, s12, s23, both, colour_i) -
               FFFF_squared_amplitude(masses, s12, s23, both, colour)),
      1e-3 * std::abs(interference));
}

namespace
{

// one diagram of each kind of S0 -> S1 F2 F3, as in
// utils/three_body_decays/print_reference_sffs.py
std::vector<Diagram> sffs_diagrams(double width_ratio)
{
   using C = std::complex<double>;
   const auto d = [width_ratio](int pairing, Propagator p, C aL, C aR, C bL,
                                C bR, double mass) {
      auto res = make_diagram(pairing, Propagator::scalar, aL, aR, bL, bR, mass,
                              width_ratio * mass);
      res.propagator = p;
      res.kappa = p == Propagator::vector ? 1. / (mass * mass) : 0.;
      return res;
   };
   return {
      d(1, Propagator::scalar, C(0.8, 0.3), 0., C(0.3, -0.2), C(-0.1, 0.4),
        900.),
      d(1, Propagator::vector, C(0.5, -0.1), 0., C(0.2, 0.1), C(0.6, -0.3),
        1000.),
      d(2, Propagator::fermion, C(0.4, 0.2), C(-0.3, 0.1), C(0.2, -0.5),
        C(0.1, 0.3), 800.),
      d(3, Propagator::fermion, C(-0.2, 0.6), C(0.5, 0.2), C(0.3, 0.1),
        C(-0.4, -0.2), 850.),
   };
}

} // anonymous namespace

// |M|^2 of S0 -> S1 F2 F3 against explicit Dirac spinors
BOOST_AUTO_TEST_CASE(test_SFFS_squared_amplitude)
{
   const std::array<double, 4> masses{700., 150., 40., 9.};

   // {s12, s23, sum over spins of |M|^2}
   const double reference_no_width[][3] = {
      {351394.96894314291, 8447.4908821290592, 0.014656422264921098},
      {70049.844550417882, 70754.189646687926, 0.058760664178893862},
      {299294.719408946, 60027.608513119005, 0.031687478539551409},
   };
   // Gamma = 0.05 M for every propagator
   const double reference_width[][3] = {
      {351394.96894314291, 8447.4908821290592, 0.013208913435698515},
      {70049.844550417882, 70754.189646687926, 0.057619554101631852},
      {299294.719408946, 60027.608513119005, 0.03068364019886826},
   };

   for (const auto& r : reference_no_width) {
      BOOST_CHECK_CLOSE_FRACTION(
         SFFS_squared_amplitude(masses, r[0], r[1], sffs_diagrams(0.)), r[2],
         1e-12);
   }
   for (const auto& r : reference_width) {
      BOOST_CHECK_CLOSE_FRACTION(
         SFFS_squared_amplitude(masses, r[0], r[1], sffs_diagrams(0.05)), r[2],
         1e-12);
   }
}

// width of S0 -> S1 F2 F3 against a Gauss-Legendre integration of the
// explicit-spinor |M|^2 (n = 96 points per dimension, converged to 2e-6)
BOOST_AUTO_TEST_CASE(test_SFFS_width)
{
   const std::array<double, 4> masses{700., 150., 40., 9.};
   const auto width = SFFS_width(masses, sffs_diagrams(0.), {}, 1e-8);
   BOOST_CHECK_CLOSE_FRACTION(width.value, 0.0014909544748263628, 1e-5);
   BOOST_CHECK_LT(width.error, 1e-6 * width.value);
}

// an absolute tolerance stops the integration early, within that tolerance
BOOST_AUTO_TEST_CASE(test_width_absolute_tolerance)
{
   const std::array<double, 4> masses{700., 150., 40., 9.};
   const double expected = 0.0014909544748263628;

   // negligible absolute tolerance: the relative one decides
   const auto tight = SFFS_width(masses, sffs_diagrams(0.), {}, 1e-8, 1e-20);
   BOOST_CHECK_CLOSE_FRACTION(tight.value, expected, 1e-5);

   for (const double abs_tolerance : {1e-8, 1e-6, 1e-4, 1e-2}) {
      const auto width =
         SFFS_width(masses, sffs_diagrams(0.), {}, 1e-8, abs_tolerance);
      BOOST_TEST_MESSAGE("abs_tolerance = " << abs_tolerance
                                            << ": width = " << width.value
                                            << " +- " << width.error);
      BOOST_CHECK_LE(std::abs(width.value - expected),
                     abs_tolerance + 1e-5 * expected);
   }
}

namespace
{

// one diagram of each kind of S0 -> F1 F2 V3, as in
// utils/three_body_decays/print_reference_sffv.py
std::vector<Diagram> sffv_diagrams(double width_ratio)
{
   using C = std::complex<double>;
   const auto d = [width_ratio](int pairing, Propagator p, C aL, C aR, C bL,
                                C bR, double mass) {
      auto res = make_diagram(pairing, Propagator::scalar, aL, aR, bL, bR, mass,
                              width_ratio * mass);
      res.propagator = p;
      res.kappa = p == Propagator::vector ? 1. / (mass * mass) : 0.;
      return res;
   };
   return {
      d(1, Propagator::fermion, C(0.4, 0.2), C(-0.3, 0.1), C(0.2, -0.5),
        C(0.1, 0.3), 800.),
      d(2, Propagator::fermion, C(-0.2, 0.6), C(0.5, 0.2), C(0.3, 0.1),
        C(-0.4, -0.2), 850.),
      d(3, Propagator::scalar, C(0.7, -0.2), 0., C(0.3, -0.2), C(-0.1, 0.4),
        900.),
      d(3, Propagator::vector, C(90., 20.), 0., C(0.2, 0.1), C(0.6, -0.3),
        1000.),
   };
}

} // anonymous namespace

// |M|^2 of S0 -> F1 F2 V3 against explicit spinors and polarization vectors
BOOST_AUTO_TEST_CASE(test_SFFV_squared_amplitude)
{
   const std::array<double, 4> masses{700., 150., 40., 91.2};

   // {s12, s23, sum over spins and polarizations of |M|^2}
   const double reference_no_width[][3] = {
      {230839.43106694339, 27912.341862701054, 1.3680842645079163},
      {64009.179927745019, 97714.735360851715, 3.2756744956690058},
      {255199.2116795558, 87052.358195776731, 1.1877395077232951},
   };
   // Gamma = 0.05 M for every propagator
   const double reference_width[][3] = {
      {230839.43106694339, 27912.341862701054, 1.3520049155440139},
      {64009.179927745019, 97714.735360851715, 3.1736654115690413},
      {255199.2116795558, 87052.358195776731, 1.1781043651521756},
   };

   for (const auto& r : reference_no_width) {
      BOOST_CHECK_CLOSE_FRACTION(
         SFFV_squared_amplitude(masses, r[0], r[1], sffv_diagrams(0.)), r[2],
         1e-12);
   }
   for (const auto& r : reference_width) {
      BOOST_CHECK_CLOSE_FRACTION(
         SFFV_squared_amplitude(masses, r[0], r[1], sffv_diagrams(0.05)), r[2],
         1e-12);
   }
}

// width of S0 -> F1 F2 V3 against a Gauss-Legendre integration of the
// explicit |M|^2 (n = 64 points per dimension, converged to 1e-14)
BOOST_AUTO_TEST_CASE(test_SFFV_width)
{
   const std::array<double, 4> masses{700., 150., 40., 91.2};
   const auto width = SFFV_width(masses, sffv_diagrams(0.), {}, 1e-8);
   BOOST_CHECK_CLOSE_FRACTION(width.value, 0.047903967878133634, 1e-6);
   BOOST_CHECK_LT(width.error, 1e-6 * width.value);
   BOOST_CHECK_THROW(SFFV_width({700., 150., 40., 0.}, sffv_diagrams(0.)),
                     std::invalid_argument);
}

// the rough estimates agree with the integrated widths to a few per cent at
// most (they only set the scale of an absolute tolerance)
BOOST_AUTO_TEST_CASE(test_width_estimate)
{
   const double g = 0.65;
   const std::vector<FFFF_diagram> muon{
      make_diagram(1, Propagator::vector, g / std::numbers::sqrt2, 0.,
                   g / std::numbers::sqrt2, 0., 1e4)};
   const std::array<double, 4> mu_masses{1., 0., 0.3, 0.};
   BOOST_CHECK_CLOSE_FRACTION(FFFF_width_estimate(mu_masses, muon),
                              FFFF_width(mu_masses, muon, {}, 1e-8).value,
                              1e-2);

   const std::array<double, 4> sffs_masses{700., 150., 40., 9.};
   BOOST_CHECK_CLOSE_FRACTION(
      SFFS_width_estimate(sffs_masses, sffs_diagrams(0.)),
      SFFS_width(sffs_masses, sffs_diagrams(0.), {}, 1e-8).value, 1e-2);

   const std::array<double, 4> sffv_masses{700., 150., 40., 91.2};
   BOOST_CHECK_CLOSE_FRACTION(
      SFFV_width_estimate(sffv_masses, sffv_diagrams(0.)),
      SFFV_width(sffv_masses, sffv_diagrams(0.), {}, 1e-8).value, 1e-2);
   BOOST_CHECK_THROW(
      SFFV_width_estimate({700., 150., 40., 0.}, sffv_diagrams(0.)),
      std::invalid_argument);

   // closed phase space
   BOOST_CHECK_EQUAL(FFFF_width_estimate({10., 5., 3., 3.}, muon), 0.);
}

// h -> Z f fbar through Z* with massless fermions against the single
// off-shell width of decay_H_to_ZZ.inc (HDECAY, R_T(x) of Keung and
// Marciano) for one fermion pair: deltaV = 2/9 sum_f (v_f^2 + a_f^2) and
// |b_L|^2 + |b_R|^2 = 2 g^2/cw^2 (v_f^2 + a_f^2) give
// Gamma = |g_hZZ|^2 (|b_L|^2 + |b_R|^2) R_T(x)/(1536 pi^3 m_h x)
BOOST_AUTO_TEST_CASE(test_SFFV_width_single_off_shell_Z)
{
   using std::numbers::pi;
   const double mh = 125.;
   const double mZ = 91.1876;
   const double x = mZ * mZ / (mh * mh);
   const std::complex<double> ghZZ(60., 15.);
   const std::complex<double> bL(0.3, -0.1);
   const std::complex<double> bR(-0.05, 0.12);

   Diagram d;
   d.pairing = 3;
   d.propagator = Propagator::vector;
   d.aL = ghZZ;
   d.bL = bL;
   d.bR = bR;
   d.mass = mZ;
   d.kappa = 1. / (mZ * mZ);

   const std::vector<Diagram> diagrams{d};
   const auto width = SFFV_width({mh, 0., 0., mZ}, diagrams, {}, 1e-8);
   const double expected = std::norm(ghZZ) * (std::norm(bL) + std::norm(bR)) *
                           flexiblesusy::RT(x) /
                           (1536. * pi * pi * pi * mh * x);

   BOOST_CHECK_CLOSE_FRACTION(width.value, expected, 1e-8);
}

BOOST_AUTO_TEST_CASE(test_SFFV_width_propagator_width_range)
{
   const double mh = 125.;
   const double mZ = 91.1876;

   Diagram d;
   d.pairing = 3;
   d.propagator = Propagator::vector;
   d.aL = 60.;
   d.bL = 0.3;
   d.bR = -0.05;
   d.mass = mZ;
   d.kappa = 1. / (mZ * mZ);

   const std::array<double, 4> masses{mh, 0., 0., mZ};
   const auto width_with = [&](double gamma) {
      d.width = gamma;
      const std::vector<Diagram> diagrams{d};
      return SFFV_width(masses, diagrams, {}, 1e-10).value;
   };

   // |q^2 - mZ^2| >= mZ^2 - (mh - mZ)^2 = 7173 GeV^2 is far outside
   // sqrt(2.7^2 + 1) mZ Gamma = 654 GeV^2: no effect of the width
   BOOST_CHECK_EQUAL(width_with(2.4952), width_with(0.));

   // within sqrt(2.7^2 + 1) mZ Gamma = 7876 GeV^2 for Gamma = 30 GeV: the
   // width is used, which reduces the decay width (1/|den|^2 smaller)
   BOOST_CHECK_LT(width_with(30.), width_with(0.));
}

BOOST_AUTO_TEST_CASE(test_number_of_threads)
{
   // requested, at most the number of tasks, at least 1
   BOOST_CHECK_EQUAL(number_of_threads(4, 30), 4U);
   BOOST_CHECK_EQUAL(number_of_threads(4, 2), 2U);
   BOOST_CHECK_EQUAL(number_of_threads(4, 0), 1U);
   // automatic
   const unsigned n = number_of_threads(0, 1000);
   BOOST_CHECK_GE(n, 1U);
   BOOST_CHECK_LE(n, std::max(1U, std::thread::hardware_concurrency()));
   BOOST_CHECK_LE(n, max_automatic_threads);
   BOOST_CHECK_EQUAL(number_of_threads(0, 1), 1U);
   // an explicit request isn't capped
   BOOST_CHECK_EQUAL(number_of_threads(max_automatic_threads + 4, 1000),
                     max_automatic_threads + 4);
}

// SMT siblings (same package and core id) count once, unknown ids each
BOOST_AUTO_TEST_CASE(test_count_physical_cores)
{
   using Ids = std::vector<std::array<int, 2>>;
   BOOST_CHECK_EQUAL(count_physical_cores(Ids{}), 0U);
   // 2 cores with 2 threads each, listed as Linux does (siblings apart)
   BOOST_CHECK_EQUAL(count_physical_cores(Ids{{0, 0}, {0, 1}, {0, 0}, {0, 1}}),
                     2U);
   // same core id in two packages
   BOOST_CHECK_EQUAL(count_physical_cores(Ids{{0, 0}, {1, 0}}), 2U);
   // unknown topology
   BOOST_CHECK_EQUAL(count_physical_cores(Ids{{-1, -1}, {-1, -1}, {0, 3}}), 3U);
}
