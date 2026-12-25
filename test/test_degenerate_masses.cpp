#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_degenerate_masses

#include <boost/test/unit_test.hpp>

#include "degenerate_masses.hpp"

#include <array>
#include <cmath>
#include <initializer_list>

using namespace flexiblesusy;

namespace
{

using Masses = std::array<double, 2>;

/// (x log(x) - y log(y))/(x - y) with the squared masses x, y; 0/0 at x = y
double divided_difference(const Masses& m)
{
   const double x = m[0] * m[0];
   const double y = m[1] * m[1];
   return (x * std::log(x) - y * std::log(y)) / (x - y);
}

constexpr Masses step{0.01, 0.};

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_equal_masses)
{
   constexpr std::array<Singular_pair<double>, 1> pairs = {{{0, 1}}};

   for (const double sign : {-1., 1.}) {
      for (const double eps : {0., 1e-15, 1e-12, 1e-9, 1e-6, 1e-4, 4e-3}) {
         const Masses m{sign * 1.5 * (1 + eps), 1.5};
         // Taylor expansion of the divided difference around the mean
         const double x = m[0] * m[0];
         const double y = m[1] * m[1];
         const double mean = (x + y) / 2;
         const double h = (x - y) / 2;
         const double exact =
            std::log(mean) + 1 - h * h / (6 * mean * mean) -
            h * h * h * h / (20 * mean * mean * mean * mean);

         BOOST_TEST_CONTEXT("sign = " << sign << ", eps = " << eps)
         {
            BOOST_CHECK_CLOSE_FRACTION(evaluate_near_degenerate_masses(
                                          m, step, pairs, divided_difference),
                                       exact, 1e-10);
         }
      }
   }
}

// far from the singularity the function itself is called, once
BOOST_AUTO_TEST_CASE(test_different_masses)
{
   constexpr std::array<Singular_pair<double>, 1> pairs = {{{0, 1}}};
   const Masses m{1.52, 1.5};
   int calls = 0;

   const double result =
      evaluate_near_degenerate_masses(m, step, pairs, [&](const Masses& x) {
         calls++;
         return divided_difference(x);
      });

   BOOST_CHECK_EQUAL(calls, 1);
   BOOST_CHECK_EQUAL(result, divided_difference(m));
}

BOOST_AUTO_TEST_CASE(test_offset)
{
   constexpr double offset = 0.3;
   constexpr std::array<Singular_pair<double>, 1> pairs = {{{0, 1, offset}}};
   const auto f = [](const Masses& m) {
      return std::sin(m[0] - m[1] - offset) / (m[0] - m[1] - offset);
   };

   for (const double eps : {0., 1e-12, 1e-3}) {
      BOOST_CHECK_CLOSE_FRACTION(
         evaluate_near_degenerate_masses(Masses{1.8 + eps, 1.5}, step, pairs, f),
         1. - eps * eps / 6, 1e-10);
   }
}
