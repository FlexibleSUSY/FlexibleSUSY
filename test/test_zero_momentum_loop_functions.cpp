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
#define BOOST_TEST_MODULE test_zero_momentum_loop_functions

#include <boost/test/unit_test.hpp>
#include <boost/test/tools/floating_point_comparison.hpp>

#include "loop_libraries/loop_library.hpp"
#include "zero_momentum_loop_functions.hpp"

#include <cmath>
#include <iostream>
#include <random>

using namespace flexiblesusy;
namespace zm = flexiblesusy::zero_momentum_loop_functions;

namespace {

// random squared masses, uniform in [1e4, 1e5] GeV^2 (positive) or
// with a random sign; the seed is printed to reproduce failures
constexpr unsigned seed = 2026111201u;
std::mt19937 rng(seed);

double random_positive_mass2()
{
   std::uniform_real_distribution<double> dist(1e4, 1e5);
   return dist(rng);
}

double random_signed_mass2()
{
   std::uniform_int_distribution<int> sign(0, 1);
   return (sign(rng) ? 1. : -1.) * random_positive_mass2();
}

double random_scale2()
{
   return random_positive_mass2();
}

// reference implementations with the loop library at p^2 = 0, as in
// the generated model classes (mass_eigenstates.cpp.in)
struct Reference {
   double q2;
   double A0(double x) const { return Loop_library::get().A0(x, q2).real(); }
   double B0(double x, double y) const { return Loop_library::get().B0(0., x, y, q2).real(); }
   double B1(double x, double y) const { return Loop_library::get().B1(0., x, y, q2).real(); }
   double B00(double x, double y) const { return Loop_library::get().B00(0., x, y, q2).real(); }
   double B22(double x, double y) const { return B00(x, y) - A0(x)/4 - A0(y)/4; }
   double F0(double x, double y) const { return A0(x) - 2*A0(y) - (2*x - y)*B0(x, y); }
   double G0(double x, double y) const { return -(x + y)*B0(x, y) - A0(x) - A0(y); }
   double H0(double x, double y) const { return 4*B00(x, y) + G0(x, y); }
};

} // anonymous namespace

BOOST_AUTO_TEST_CASE(initialize)
{
   Loop_library::set(0); // Softsusy
   BOOST_TEST_MESSAGE("random seed: " << seed);
}

// for positive squared masses the functions agree with the loop
// library at p^2 = 0
BOOST_AUTO_TEST_CASE(test_positive_masses_vs_loop_library)
{
   for (int i = 0; i < 2; i++) {
      const double x = random_positive_mass2();
      const double y = random_positive_mass2();
      const double q2 = random_scale2();
      const Reference ref{q2};

      BOOST_TEST_MESSAGE("x = " << x << ", y = " << y << ", q2 = " << q2);

      BOOST_CHECK_CLOSE_FRACTION(zm::A0(x, q2), ref.A0(x), 1e-12);
      BOOST_CHECK_CLOSE_FRACTION(zm::B0(x, y, q2), ref.B0(x, y), 1e-10);
      BOOST_CHECK_CLOSE_FRACTION(zm::B0(x, x, q2), ref.B0(x, x), 1e-10);
      BOOST_CHECK_CLOSE_FRACTION(zm::B1(x, y, q2), ref.B1(x, y), 1e-10);
      BOOST_CHECK_CLOSE_FRACTION(zm::B1(y, x, q2), ref.B1(y, x), 1e-10);
      BOOST_CHECK_CLOSE_FRACTION(zm::B00(x, y, q2), ref.B00(x, y), 1e-10);
      BOOST_CHECK_CLOSE_FRACTION(zm::B22(x, y, q2), ref.B22(x, y), 1e-10);
      BOOST_CHECK_CLOSE_FRACTION(zm::F0(x, y, q2), ref.F0(x, y), 1e-10);
      BOOST_CHECK_CLOSE_FRACTION(zm::G0(x, y, q2), ref.G0(x, y), 1e-10);
      BOOST_CHECK_CLOSE_FRACTION(zm::H0(x, y, q2), ref.H0(x, y), 1e-10);

      // one vanishing mass
      BOOST_CHECK_CLOSE_FRACTION(zm::B0(0., y, q2), ref.B0(0., y), 1e-10);
      BOOST_CHECK_CLOSE_FRACTION(zm::B1(0., y, q2), ref.B1(0., y), 1e-10);
      BOOST_CHECK_CLOSE_FRACTION(zm::B00(0., y, q2), ref.B00(0., y), 1e-10);
   }
}

// B0, B1 and B00 are symmetric/antisymmetric as expected and the
// series expansion near degenerate masses joins the closed form
// smoothly at the switching point |y - x| = 0.2 |x|
BOOST_AUTO_TEST_CASE(test_series_continuity)
{
   for (int i = 0; i < 2; i++) {
      const double x = random_signed_mass2();
      const double q2 = random_scale2();
      for (const double u: {0.2 - 1e-12, 0.2 + 1e-12, -0.2 - 1e-12, -0.2 + 1e-12}) {
         const double y1 = x * (1 + u);
         const double y2 = x * (1 + u + 2e-12 * (u > 0 ? 1 : -1));
         // values on both sides of the switching point differ only by
         // the change of the argument
         BOOST_CHECK_SMALL(zm::B0(x, y1, q2) - zm::B0(x, y2, q2), 1e-10);
         BOOST_CHECK_SMALL(zm::DB0(x, y1) * x - zm::DB0(x, y2) * x, 1e-10);
         BOOST_CHECK_SMALL((zm::B00(x, y1, q2) - zm::B00(x, y2, q2)) / x, 1e-10);
      }
   }
}

// near degeneracy the series reproduces the limit x = y
BOOST_AUTO_TEST_CASE(test_degenerate_limit)
{
   const double x = random_signed_mass2();
   const double q2 = random_scale2();
   BOOST_CHECK_CLOSE_FRACTION(zm::B0(x, x, q2), -std::log(std::abs(x)/q2), 1e-14);
   BOOST_CHECK_CLOSE_FRACTION(zm::DB0(x, x), 1/(6*x), 1e-14);
   BOOST_CHECK_CLOSE_FRACTION(zm::B1(x, x, q2), 0.5*std::log(std::abs(x)/q2), 1e-14);
   BOOST_CHECK_CLOSE_FRACTION(zm::B00(x, x, q2), 0.5*zm::A0(x, q2), 1e-14);
   // the series is smooth: compare with a tiny splitting
   BOOST_CHECK_CLOSE_FRACTION(zm::B0(x, x*(1 + 1e-9), q2), -std::log(std::abs(x)/q2) - 0.5e-9, 1e-14);
}

// for negative squared masses the functions are the real parts of the
// analytically continued functions: dA0/dx = B0(0, x, x), and
// (A0(x) - A0(y))/(x - y) = B0(0, x, y) for opposite signs
BOOST_AUTO_TEST_CASE(test_negative_masses)
{
   const double a = random_positive_mass2();
   const double b = random_positive_mass2();
   const double q2 = random_scale2();

   // derivative of A0 at negative x
   const double x = -a, h = 1e-4 * a;
   const double dA0 = (zm::A0(x + h, q2) - zm::A0(x - h, q2)) / (2*h);
   BOOST_CHECK_CLOSE_FRACTION(dA0, zm::B0(x, x, q2), 1e-8);

   // divided difference with opposite signs
   BOOST_CHECK_CLOSE_FRACTION(zm::B0(-a, b, q2), (zm::A0(-a, q2) - zm::A0(b, q2))/(-a - b), 1e-14);

   // DB0 is the principal value of int_0^1 t(1-t)/(x(1-t) + y t)
   // (a pole in the interval for opposite signs): compare with the
   // derivative of the real part of B0(p^2, x, y) via
   // B1 = -1/2 [B0 + (x - y) DB0] and the integral representation
   // B1(0, x, y) = int_0^1 t log(|x (1-t) + y t|/q2) dt
   const int n = 400000; // midpoint rule, log singularity integrable
   double integral = 0.;
   for (int k = 0; k < n; k++) {
      const double t = (k + 0.5) / n;
      integral += t * std::log(std::abs(-a*(1-t) + b*t)/q2);
   }
   integral /= n;
   BOOST_CHECK_CLOSE_FRACTION(zm::B1(-a, b, q2), integral, 1e-5);

   // IR divergent case is set to zero
   BOOST_CHECK_EQUAL(zm::B0(0., 0., q2), 0.);
}

namespace {

/// C0(0,0,0; x, y, z) = -sum_i x_i log|x_i| / prod_{j!=i} (x_i - x_j), in long double
long double C0_closed(long double x, long double y, long double z)
{
   const auto f = [](long double a) { return a == 0.L ? 0.L : a * std::log(std::abs(a)); };
   return -(f(x) / ((x - y) * (x - z)) + f(y) / ((y - x) * (y - z)) + f(z) / ((z - x) * (z - y)));
}

} // anonymous namespace

// C0 = A0[x,y,z] (second divided difference of A0), used for the mass
// insertions of the symbolic 2-loop shifts
BOOST_AUTO_TEST_CASE(test_C0)
{
   for (int i = 0; i < 100; i++) {
      const double q2 = random_scale2();
      const double x = random_signed_mass2(), y = random_signed_mass2(), z = random_signed_mass2();

      // well separated arguments: closed formula
      const double c0 = zm::C0(x, y, z, q2);
      BOOST_CHECK_CLOSE_FRACTION(c0, static_cast<double>(C0_closed(x, y, z)), 1e-10);

      // symmetric in all arguments
      BOOST_CHECK_CLOSE_FRACTION(c0, zm::C0(y, z, x, q2), 1e-13);
      BOOST_CHECK_CLOSE_FRACTION(c0, zm::C0(z, x, y, q2), 1e-13);
      BOOST_CHECK_CLOSE_FRACTION(c0, zm::C0(y, x, z, q2), 1e-13);

      // independent of q2
      BOOST_CHECK_CLOSE_FRACTION(c0, zm::C0(x, y, z, 2.7 * q2), 1e-13);

      // divided difference of B0 in its first argument
      BOOST_CHECK_CLOSE_FRACTION(c0, (zm::B0(x, z, q2) - zm::B0(y, z, q2)) / (x - y), 1e-9);

      // confluent limit: derivative of B0 w.r.t. its first argument
      const double h = 1e-5 * std::abs(x);
      const double dB0 = (zm::B0(x + h, z, q2) - zm::B0(x - h, z, q2)) / (2 * h);
      BOOST_CHECK_CLOSE_FRACTION(zm::C0(x, x, z, q2), dB0, 1e-8);

      // all arguments equal: A0''(x)/2 = -1/(2 x)
      BOOST_CHECK_CLOSE_FRACTION(zm::C0(x, x, x, q2), -0.5 / x, 1e-14);

      // one vanishing argument
      if (std::abs(y - z) > 1e-3 * std::abs(y)) {
         BOOST_CHECK_CLOSE_FRACTION(zm::C0(0., y, z, q2), static_cast<double>(C0_closed(0.L, y, z)), 1e-10);
      }

      // two vanishing arguments: IR divergent, divided difference with
      // the convention B0(0, 0, 0) = 0, in any order and for z < 0
      for (const double w : {z, -z}) {
         const double c0 = (zm::B0(0., 0., q2) - zm::B0(w, 0., q2)) / (0. - w);
         BOOST_CHECK_CLOSE_FRACTION(zm::C0(0., w, 0., q2), c0, 1e-14);
         BOOST_CHECK_CLOSE_FRACTION(zm::C0(w, 0., 0., q2), c0, 1e-14);
         BOOST_CHECK_CLOSE_FRACTION(zm::C0(0., 0., w, q2), c0, 1e-14);
      }
      BOOST_CHECK_EQUAL(zm::C0(0., 0., 0., q2), 0.);
   }
}

// continuity across the switch between the series and the closed form
BOOST_AUTO_TEST_CASE(test_C0_series)
{
   std::uniform_real_distribution<double> frac(0.3, 1.);
   for (int i = 0; i < 100; i++) {
      const double q2 = random_scale2();
      const double x = random_signed_mass2();
      for (const double u : {0.19999, 0.20001, 0.05, 1e-3, 1e-7}) {
         const double uy = u * frac(rng);
         const double y = x * (1 + uy);
         const double z = x * (1 + u);
         const double c0 = zm::C0(x, y, z, q2);
         // reference: divided difference of B0 in the first argument,
         // well conditioned for |x - y| >= 0.015 |x|
         if (u > 0.01) {
            BOOST_CHECK_CLOSE_FRACTION(c0, (zm::B0(x, z, q2) - zm::B0(y, z, q2)) / (x - y), 1e-11);
         }
         // expansion around x = y = z: -1/(2 x) (1 - (u_y + u_z)/3) + O(u^2)
         BOOST_CHECK_SMALL(c0 * x + 0.5 * (1 - (uy + u) / 3), u * u);
      }
   }
}
