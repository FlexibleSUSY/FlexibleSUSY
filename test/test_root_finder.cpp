
#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_root_finder

#include <boost/test/unit_test.hpp>
#include <cmath>

#include "root_finder.hpp"
#include "wrappers.hpp"

#include <limits>

using namespace flexiblesusy;

typedef Eigen::Matrix<double,2,1> EV2_t;

BOOST_AUTO_TEST_CASE( test_parabola_2dim )
{
   auto parabola = [](const EV2_t& x) -> EV2_t {
      const double y = x(0);
      const double z = x(1);
      EV2_t f;
      f << y*(y - 5.0), z*(z - 1.0);
      return f;
   };

   Root_finder<2> root_finder(parabola, 100, 1.0e-5);
   Eigen::Matrix<double,2,1> start;
   start << 10, 10;
   const int status = root_finder.find_root(start);
   const auto root = root_finder.get_solution();

   BOOST_CHECK_EQUAL(status, GSL_SUCCESS);
   BOOST_CHECK_CLOSE_FRACTION(root(0), 5.0, 1.0e-5);
   BOOST_CHECK_CLOSE_FRACTION(root(1), 1.0, 1.0e-5);
}

static int number_of_calls = 0;

auto parabola = [](const EV2_t& x) -> EV2_t {
   number_of_calls++;
   const double y = x(0);
   const double z = x(1);
   EV2_t f;
   f << y*(y - 5.0), z*(z - 1.0);
   return f;
};

BOOST_AUTO_TEST_CASE( test_number_of_calls )
{
   const double precision = 1.0e-5;
   Root_finder<2> root_finder(parabola, 100, precision);
   Eigen::Matrix<double,2,1> start;
   start << 10, 10;
   int status = GSL_SUCCESS;

   Root_finder<2>::Solver_type solvers[] =
      { Root_finder<2>::GSLHybrid,
        Root_finder<2>::GSLHybridS,
        Root_finder<2>::GSLBroyden,
        Root_finder<2>::GSLNewton };

   for (std::size_t i = 0; i < sizeof(solvers)/sizeof(*solvers); ++i) {
      number_of_calls = 0;
      root_finder.set_solver_type(solvers[i]);
      status = root_finder.find_root(start);
      const auto root = root_finder.get_solution();

      BOOST_REQUIRE(status == GSL_SUCCESS);
      BOOST_CHECK_CLOSE_FRACTION(root(0), 5.0, precision);
      BOOST_CHECK_CLOSE_FRACTION(root(1), 1.0, precision);
      BOOST_TEST_MESSAGE("solver type " << i << " used " << number_of_calls << " calls");
   }
}

BOOST_AUTO_TEST_CASE(test_partly_non_finite_function)
{
   // the second component is NaN everywhere, the first one is finite,
   // so the function must be rejected (the status set by GSL depends
   // on where the solver detects the non-finite value)
   const auto fun = [](const EV2_t& x) -> EV2_t {
      EV2_t f;
      f << x(0) - 5.0, std::numeric_limits<double>::quiet_NaN();
      return f;
   };

   Root_finder<2> root_finder(fun, 100, 1.0e-5);
   EV2_t start;
   start << 10, 10;

   for (const auto solver :
        {Root_finder<2>::GSLHybrid, Root_finder<2>::GSLHybridS,
         Root_finder<2>::GSLBroyden, Root_finder<2>::GSLNewton}) {
      root_finder.set_solver_type(solver);
      BOOST_CHECK_NE(root_finder.find_root(start), GSL_SUCCESS);
   }
}

// The terms of these functions are so large that rounding errors keep
// the absolute residual above the precision goal at the root (as in
// EWSB equations with very large VEVs): the root must still be found.
BOOST_AUTO_TEST_CASE(test_large_function_values)
{
   const double scale = 1e14;

   const auto fun = [scale](const EV2_t& x) -> EV2_t {
      const double y = x(0);
      const double z = x(1);
      EV2_t f;
      f << scale * (y * y - 2.0), scale * (z * z * z - 3.0);
      return f;
   };

   const double precision = 1.0e-5;
   Root_finder<2> root_finder(fun, 100, precision);
   Eigen::Matrix<double, 2, 1> start;
   start << 1, 1;

   const Root_finder<2>::Solver_type solvers[] = {
      Root_finder<2>::GSLHybrid, Root_finder<2>::GSLHybridS,
      Root_finder<2>::GSLBroyden, Root_finder<2>::GSLNewton};

   for (const auto solver : solvers) {
      root_finder.set_solver_type(solver);
      const int status = root_finder.find_root(start);
      const auto root = root_finder.get_solution();

      BOOST_TEST_MESSAGE("solver type "
                         << solver << ": |f| = " << fun(root).cwiseAbs().sum());
      BOOST_CHECK_EQUAL(status, GSL_SUCCESS);
      BOOST_CHECK_CLOSE_FRACTION(root(0), std::sqrt(2.0), 1.0e-14);
      BOOST_CHECK_CLOSE_FRACTION(root(1), std::cbrt(3.0), 1.0e-14);
   }
}

// The first component jumps from -1e3 to +1e3 at y = 2 and has no
// root.  The solvers approach the jump with ever smaller steps, so the
// relative step criterion alone accepted y = 2 as a root, with a
// residual of 1e3 (bug: GSLBroyden stalled in the EWSB of CMSSMCPV
// with a residual of 1e55).
BOOST_AUTO_TEST_CASE(test_no_root_at_jump)
{
   const auto fun = [](const EV2_t& x) -> EV2_t {
      const double y = x(0);
      const double z = x(1);
      EV2_t f;
      f << 1e3 * (std::cbrt(y - 2.0) + (y < 2.0 ? -1.0 : 1.0)), z - 1.0;
      return f;
   };

   Root_finder<2> root_finder(fun, 100, 1.0e-5);
   EV2_t start;
   start << 10, 10;

   for (const auto solver :
        {Root_finder<2>::GSLHybrid, Root_finder<2>::GSLHybridS,
         Root_finder<2>::GSLBroyden, Root_finder<2>::GSLNewton}) {
      root_finder.set_solver_type(solver);
      BOOST_CHECK_NE(root_finder.find_root(start), GSL_SUCCESS);
   }
}
