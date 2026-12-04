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
#define BOOST_TEST_MODULE test_minimizer_1d

#include <boost/test/unit_test.hpp>

#include "error.hpp"
#include "minimizer_1d.hpp"

#include <gsl/gsl_errno.h>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <vector>

using namespace flexiblesusy;

namespace
{

std::vector<double> linear_grid(double start, double end, std::size_t n)
{
   std::vector<double> grid(n);
   for (std::size_t i = 0; i < n; ++i) {
      grid[i] = start + (end - start) * static_cast<double>(i) /
                           static_cast<double>(n - 1);
   }
   return grid;
}

/// two minima: a local one at x = 2 (f = -1) and the global one at x = 7 (f =
/// -2)
double two_wells(double x)
{
   return -std::exp(-(x - 2) * (x - 2)) - 2 * std::exp(-2 * (x - 7) * (x - 7));
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_bracket)
{
   const auto parabola = [](double x) { return (x - 2) * (x - 2) + 1; };

   Minimizer_1D minimizer(parabola, 100, 1e-7);
   const int status = minimizer.minimize(0., 1., 5.);

   BOOST_CHECK_EQUAL(status, GSL_SUCCESS);
   BOOST_CHECK_CLOSE_FRACTION(minimizer.get_minimum_point(), 2., 1e-6);
   BOOST_CHECK_CLOSE_FRACTION(minimizer.get_minimum_value(), 1., 1e-14);
}

BOOST_AUTO_TEST_CASE(test_solver_types)
{
   using Solver_type = Minimizer_1D::Solver_type;

   for (const auto type : {Solver_type::Brent, Solver_type::Golden_section,
                           Solver_type::Quad_golden}) {
      Minimizer_1D minimizer([](double x) { return std::cos(x); }, 200, 1e-5,
                             type);
      const int status = minimizer.minimize(2., 3., 4.);
      BOOST_TEST_MESSAGE("solver type " << static_cast<int>(type) << " used "
                                        << minimizer.get_number_of_evaluations()
                                        << " evaluations");
      BOOST_CHECK_EQUAL(status, GSL_SUCCESS);
      BOOST_CHECK_CLOSE_FRACTION(minimizer.get_minimum_point(),
                                 std::numbers::pi, 1e-5);
   }
}

BOOST_AUTO_TEST_CASE(test_minimum_at_zero)
{
   // the bracket contains 0, so only the absolute precision applies
   Minimizer_1D minimizer([](double x) { return x * x; });
   minimizer.set_absolute_precision(1e-8);
   const int status = minimizer.minimize(-1., 0.3, 2.);

   BOOST_CHECK_EQUAL(status, GSL_SUCCESS);
   BOOST_CHECK_SMALL(minimizer.get_minimum_point(), 1e-8);
}

BOOST_AUTO_TEST_CASE(test_invalid_bracket)
{
   // f(guess) > f(lower): GSL's error handler would abort
   Minimizer_1D minimizer([](double x) { return x; });

   BOOST_CHECK_EQUAL(minimizer.minimize(1., 2., 3.), GSL_EINVAL);
   // the lowest of the three points is kept
   BOOST_CHECK_EQUAL(minimizer.get_minimum_point(), 1.);
   BOOST_CHECK_EQUAL(minimizer.get_minimum_value(), 1.);

   // points not ordered
   BOOST_CHECK_EQUAL(minimizer.minimize(3., 2., 1.), GSL_EINVAL);
}

BOOST_AUTO_TEST_CASE(test_max_iterations)
{
   Minimizer_1D minimizer([](double x) { return std::cos(x); }, 3, 1e-12);
   const int status = minimizer.minimize(2., 3., 4.);

   BOOST_CHECK_EQUAL(status, GSL_EMAXITER);
   // the best point found so far is kept
   BOOST_CHECK_LT(minimizer.get_minimum_value(), std::cos(3.));
}

BOOST_AUTO_TEST_CASE(test_grid_global_minimum)
{
   const auto grid = linear_grid(0., 10., 21);

   // a single bracket around the local minimum finds only that one
   Minimizer_1D minimizer(two_wells, 100, 1e-7);
   BOOST_CHECK_EQUAL(minimizer.minimize(1., 2.5, 4.), GSL_SUCCESS);
   BOOST_CHECK_CLOSE_FRACTION(minimizer.get_minimum_point(), 2., 1e-6);

   // the grid search finds the global one
   const int status = minimizer.minimize(grid);
   BOOST_CHECK_EQUAL(status, GSL_SUCCESS);
   BOOST_CHECK_CLOSE_FRACTION(minimizer.get_minimum_point(), 7., 1e-6);
   BOOST_CHECK_CLOSE_FRACTION(minimizer.get_minimum_value(),
                              -2. - std::exp(-25.), 1e-12);
}

BOOST_AUTO_TEST_CASE(test_grid_minimum_at_boundary)
{
   const auto grid = linear_grid(1., 3., 5);

   // increasing function: the minimum is at the lower end
   Minimizer_1D increasing([](double x) { return x * x; });
   BOOST_CHECK_EQUAL(increasing.minimize(grid), GSL_SUCCESS);
   BOOST_CHECK_EQUAL(increasing.get_minimum_point(), 1.);
   BOOST_CHECK_EQUAL(increasing.get_minimum_value(), 1.);
   BOOST_CHECK_EQUAL(increasing.get_number_of_evaluations(), grid.size());

   // decreasing function: the minimum is at the upper end
   Minimizer_1D decreasing([](double x) { return -x; });
   BOOST_CHECK_EQUAL(decreasing.minimize(grid), GSL_SUCCESS);
   BOOST_CHECK_EQUAL(decreasing.get_minimum_point(), 3.);
}

BOOST_AUTO_TEST_CASE(test_grid_boundary_below_interior_minimum)
{
   // local minimum at x = 2 (f = 0), but the lower end is lower (f = -1)
   const auto fun = [](double x) {
      return x < 0.5 ? -1. - x : (x - 2) * (x - 2);
   };
   const auto grid = linear_grid(0., 4., 9);

   Minimizer_1D minimizer(fun, 100, 1e-7);
   BOOST_CHECK_EQUAL(minimizer.minimize(grid), GSL_SUCCESS);
   BOOST_CHECK_EQUAL(minimizer.get_minimum_point(), 0.);
   BOOST_CHECK_EQUAL(minimizer.get_minimum_value(), -1.);
}

BOOST_AUTO_TEST_CASE(test_grid_non_finite_values)
{
   // NaN or an exception in parts of the interval: GSL's error
   // handler would abort for a non-finite value
   const auto fun = [](double x) -> double {
      if (x > 8.) {
         return std::numeric_limits<double>::quiet_NaN();
      }
      if (x < 1.) {
         throw SetupError("not calculable");
      }
      return (x - 3) * (x - 3);
   };
   const auto grid = linear_grid(0., 10., 11);

   Minimizer_1D minimizer(fun, 100, 1e-7);
   BOOST_CHECK_EQUAL(minimizer.minimize(grid), GSL_SUCCESS);
   BOOST_CHECK_CLOSE_FRACTION(minimizer.get_minimum_point(), 3., 1e-6);
}

BOOST_AUTO_TEST_CASE(test_grid_evaluations)
{
   // grid points are not evaluated again by the refinement
   int calls = 0;
   const auto parabola = [&calls](double x) {
      calls++;
      return (x - 2.1) * (x - 2.1);
   };
   const auto grid = linear_grid(0., 4., 5);

   Minimizer_1D minimizer(parabola, 100, 1e-6);
   BOOST_CHECK_EQUAL(minimizer.minimize(grid), GSL_SUCCESS);
   BOOST_CHECK_EQUAL(static_cast<std::size_t>(calls),
                     minimizer.get_number_of_evaluations());
   BOOST_TEST_MESSAGE("evaluations: " << calls);
   BOOST_CHECK_GT(calls, 5);
   BOOST_CHECK_CLOSE_FRACTION(minimizer.get_minimum_point(), 2.1, 1e-5);
}

BOOST_AUTO_TEST_CASE(test_invalid_grid)
{
   Minimizer_1D minimizer([](double x) { return x; });

   const std::vector<double> too_short{1.};
   const std::vector<double> unsorted{1., 3., 2.};
   const std::vector<double> repeated{1., 2., 2.};
   const std::vector<double> non_finite{
      1., std::numeric_limits<double>::quiet_NaN(), 2.};

   BOOST_CHECK_THROW(minimizer.minimize(too_short), SetupError);
   BOOST_CHECK_THROW(minimizer.minimize(unsorted), SetupError);
   BOOST_CHECK_THROW(minimizer.minimize(repeated), SetupError);
   BOOST_CHECK_THROW(minimizer.minimize(non_finite), SetupError);

   Minimizer_1D no_function;
   BOOST_CHECK_THROW(no_function.minimize(0., 1., 2.), SetupError);
}
