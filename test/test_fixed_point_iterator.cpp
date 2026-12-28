
#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_fixed_point_iterator

#include <boost/test/unit_test.hpp>

#define ENABLE_VERBOSE 1
#undef ENABLE_DEBUG

#include "error.hpp"
#include "fixed_point_iterator.hpp"
#include "wrappers.hpp"

#include <cmath>
#include <limits>

using namespace flexiblesusy;

typedef Eigen::Matrix<double,2,1> EV2_t;

static int number_of_calls = 0;
void reset() { number_of_calls = 0; }
int get_number_of_calls() { return number_of_calls; }

/**
 * Finding root of f(x,y) = ((x-5)^2, (y-1)^2) ,
 *
 * => Update steps
 *
 * (x,y) = (-25/(x-10), -1/(y-2))
 *
 * @param x touple (x,y)
 *
 * @return fixed point iteration update steps
 */
auto parabola1 = [](EV2_t x) -> EV2_t {
   const double y = x(0);
   const double z = x(1);
   EV2_t f;
   f(0) = -25./(y - 10.);
   f(1) = -1./(z - 2.);
   number_of_calls++;
   return f;
};

/**
 * Finding root of f(x,y) = ((x-5)^2, (y-1)^2) ,
 *
 * => Update steps in the problematic form
 *
 * (x,y) = ((y^2 + 25)/10, (z^2+1)/2)
 *
 * @param x touple (x,y)
 *
 * @return fixed point iteration update steps
 */
auto parabola2 = [](EV2_t x) -> EV2_t {
   const double y = x(0);
   const double z = x(1);
   EV2_t f;
   f(0) = (y*y + 25.) / 10.;
   f(1) = (z*z + 1.) / 2.;
   number_of_calls++;
   return f;
};

BOOST_AUTO_TEST_CASE( test_parabola1 )
{
   const double precision = 1.0e-4;
   Eigen::Matrix<double,2,1> start;
   start << 9, 9;
   Fixed_point_iterator<2> fpi(parabola1, 1000, fixed_point_iterator::Convergence_tester_relative<2>(precision));

   reset();

   int status = fpi.find_fixed_point(start);
   const auto fixed_point = fpi.get_solution();

   const double residual_1 = MaxRelDiff(5.0, fixed_point(0));
   const double residual_2 = MaxRelDiff(1.0, fixed_point(1));

   // Note: The convergence criterion
   // MaxRelDiff(x_{n+1}, x_{n}) < precision
   // is not very good: The method converges slowly.  This means
   // subsequent steps are very close to each other, but x_n might not
   // be close to the true fixed point.

   BOOST_REQUIRE(status == EWSB_solver::SUCCESS);
   BOOST_CHECK_LT(residual_1, 200*precision);
   BOOST_CHECK_LT(residual_2, 200*precision);
   BOOST_TEST_MESSAGE("fixed point iterator used " << get_number_of_calls() << " calls");
}

BOOST_AUTO_TEST_CASE( test_parabola2 )
{
   const double precision = 1.0e-4;
   Eigen::Matrix<double,2,1> start;
   start << 9, 9;
   Fixed_point_iterator<2> fpi(parabola2, 1000, fixed_point_iterator::Convergence_tester_relative<2>(precision));

   reset();

   int status = fpi.find_fixed_point(start);

   // The form of the update steps in Parabola2 is problematic,
   // because they are quadratic in the variables and are therefore
   // not small.

   BOOST_REQUIRE(status != EWSB_solver::SUCCESS);
}

/**
 * Update function which has the form of a constant plus a
 * perturbation term.
 */
auto perturbation = [](EV2_t x) -> EV2_t {
   const double y = x(0);
   const double z = x(1);
   const double f1 = 1 + (y - z*z)/(16.*Sqr(Pi));
   const double f2 = 2 + (y*y - z)/(16.*Sqr(Pi));
   EV2_t f;
   f(0) = f1;
   f(1) = f2;
   number_of_calls++;
   return f;
};

BOOST_AUTO_TEST_CASE( test_perturbation )
{
   const double precision = 1.0e-4;
   Eigen::Matrix<double,2,1> start;
   start << 10, 10;
   Fixed_point_iterator<2> fpi(perturbation, 1000, fixed_point_iterator::Convergence_tester_relative<2>(precision));

   reset();

   int status = fpi.find_fixed_point(start);
   const auto fixed_point = fpi.get_solution();

   BOOST_REQUIRE(status == EWSB_solver::SUCCESS);
   BOOST_CHECK_CLOSE_FRACTION(fixed_point(0), 1.0, 0.02);
   BOOST_CHECK_CLOSE_FRACTION(fixed_point(1), 2.0, 0.04);

   BOOST_TEST_MESSAGE("fixed point iterator used " << get_number_of_calls() << " calls");
   BOOST_CHECK(get_number_of_calls() < 6);
}

/**
 * Update function with a finite first and a NaN second component.
 * The relative convergence test treats NaN as equal to NaN, so
 * the iteration must be stopped by the check for finite values.
 */
const auto partly_non_finite = [](const EV2_t& /* x */) -> EV2_t {
   EV2_t f;
   f << 1.0, std::numeric_limits<double>::quiet_NaN();
   number_of_calls++;
   return f;
};

BOOST_AUTO_TEST_CASE(test_partly_non_finite)
{
   EV2_t start;
   start << 1, 1;
   Fixed_point_iterator<2> fpi(
      partly_non_finite, 100,
      fixed_point_iterator::Convergence_tester_relative<2>(1.0e-4));

   reset();

   const int status = fpi.find_fixed_point(start);

   BOOST_CHECK_EQUAL(status, EWSB_solver::FAIL);
   BOOST_CHECK_EQUAL(get_number_of_calls(), 1);
}

/**
 * Slowly converging linear iteration, x -> x + (1 - q) (x0 - x), with
 * the contraction factor q and the fixed point x0 = (300, 1000).
 */
const double contraction = 0.9;
const auto fixed_point_of_linear_step = []() -> EV2_t { return {300., 1000.}; };

const auto linear_step = [](const EV2_t& x) -> EV2_t {
   number_of_calls++;
   return x + (1 - contraction) * (fixed_point_of_linear_step() - x);
};

/// tadpoles that vanish at the fixed point of linear_step
const auto linear_tadpoles = [](const EV2_t& x) -> EV2_t {
   return x - fixed_point_of_linear_step();
};

BOOST_AUTO_TEST_CASE(test_tadpole_convergence_tester)
{
   using Tester = fixed_point_iterator::Convergence_tester_tadpole<2>;

   const double precision = 1.0e-4;
   const Tester tester(precision, linear_tadpoles);
   const EV2_t x0 = fixed_point_of_linear_step();
   const EV2_t small_shift(0.1 * precision, 0.1 * precision);
   const EV2_t large_shift(10 * precision, 10 * precision);

   // small step and small tadpoles
   BOOST_CHECK_EQUAL(tester(x0 + small_shift, x0), Tester::SUCCESS);
   // small step, but large tadpoles
   BOOST_CHECK_EQUAL(tester(x0 + large_shift, x0), Tester::CONTINUE);
   // small tadpoles, but large step
   BOOST_CHECK_EQUAL(tester(x0, 2 * x0), Tester::CONTINUE);
   // large tadpoles, but steps of the size of rounding errors
   BOOST_CHECK_EQUAL(tester(2 * x0, 2 * x0 * (1 + 1e-11)), Tester::SUCCESS);
   BOOST_CHECK_EQUAL(tester(2 * x0, 2 * x0 * (1 + 1e-9)), Tester::CONTINUE);
}

BOOST_AUTO_TEST_CASE(test_tadpole_slow_convergence)
{
   const double precision = 1.0e-2;
   const EV2_t start(310., 1010.);

   // the relative step size alone stops the iteration too early
   Fixed_point_iterator<2> fpi_relative(
      linear_step, 100,
      fixed_point_iterator::Convergence_tester_relative<2>(precision));

   BOOST_REQUIRE_EQUAL(fpi_relative.solve(start), EWSB_solver::SUCCESS);
   BOOST_CHECK_GT(linear_tadpoles(fpi_relative.get_solution()).cwiseAbs().sum(),
                  precision);

   Fixed_point_iterator<2, fixed_point_iterator::Convergence_tester_tadpole<2>>
      fpi_tadpole(linear_step, 100,
                  fixed_point_iterator::Convergence_tester_tadpole<2>(
                     precision, linear_tadpoles));

   reset();

   BOOST_REQUIRE_EQUAL(fpi_tadpole.solve(start), EWSB_solver::SUCCESS);
   BOOST_CHECK_LT(linear_tadpoles(fpi_tadpole.get_solution()).cwiseAbs().sum(),
                  precision);

   // the iteration stops at the first point where the sum of the
   // tadpoles, 20 q^n, is below the precision
   const int expected_calls = static_cast<int>(
      std::ceil(std::log(precision / 20.) / std::log(contraction)));
   BOOST_CHECK_EQUAL(get_number_of_calls(), expected_calls);
}

BOOST_AUTO_TEST_CASE(test_tadpole_throws)
{
   const auto throwing_tadpoles = [](const EV2_t& /* x */) -> EV2_t {
      throw NonPerturbativeSinThetaW();
   };

   Fixed_point_iterator<2, fixed_point_iterator::Convergence_tester_tadpole<2>>
      fpi(linear_step, 50,
          fixed_point_iterator::Convergence_tester_tadpole<2>(
             1.0e-2, throwing_tadpoles));

   int status = EWSB_solver::SUCCESS;
   BOOST_REQUIRE_NO_THROW(status = fpi.solve(EV2_t(310., 1010.)));
   BOOST_CHECK_NE(status, EWSB_solver::SUCCESS);
}
