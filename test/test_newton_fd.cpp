#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_newton_fd

#include <boost/test/unit_test.hpp>

#include "newton_fd.hpp"

#include <Eigen/Core>

#include <cmath>
#include <limits>

using namespace flexiblesusy;

BOOST_AUTO_TEST_CASE(test_nonlinear_2d)
{
   // roots of x^2 + y^2 = 4, x y = 1 with x > y > 0
   const auto f = [](const Eigen::VectorXd& x) -> Eigen::VectorXd {
      Eigen::VectorXd r(2);
      r(0) = x(0) * x(0) + x(1) * x(1) - 4.;
      r(1) = x(0) * x(1) - 1.;
      return r;
   };

   Eigen::VectorXd x0(2);
   x0 << 2., 0.3;

   const auto res =
      newton_fd(f, x0, {.precision = 1e-10, .max_evaluations = 100});

   BOOST_REQUIRE(res.converged);
   BOOST_CHECK_SMALL(f(res.x).norm(), 1e-8);
   BOOST_CHECK_LT(res.evaluations, 50);
}

BOOST_AUTO_TEST_CASE(test_scales_and_noise)
{
   // a mass^2-like and a mass-like unknown, with noise of relative
   // size 1e-9: converges to the precision goal 1e-6
   const auto f = [](const Eigen::VectorXd& x) -> Eigen::VectorXd {
      Eigen::VectorXd r(2);
      const double noise = 1e-9 * std::sin(1e7 * x(1));
      r(0) = (x(0) - 1.4e6) / 1e6 + 0.01 * (x(1) - 100.) / 100. + noise;
      r(1) = (x(1) * x(1) - 1e4) / 1e4 - 2. * (x(0) - 1.4e6) / 1e6 + noise;
      return r;
   };

   Eigen::VectorXd x0(2);
   x0 << 1e6, 70.;

   const auto res =
      newton_fd(f, x0, {.precision = 1e-6, .max_evaluations = 100});

   BOOST_REQUIRE(res.converged);
   BOOST_CHECK_CLOSE_FRACTION(res.x(0), 1.4e6, 1e-5);
   BOOST_CHECK_CLOSE_FRACTION(res.x(1), 100., 1e-5);
}

BOOST_AUTO_TEST_CASE(test_failed_region_is_avoided)
{
   // f fails (NaN) for x > 3; the full Newton step from x0 = 0.1
   // lands there and must be shortened
   const auto f = [](const Eigen::VectorXd& x) -> Eigen::VectorXd {
      Eigen::VectorXd r(1);
      r(0) =
         x(0) > 3. ? std::numeric_limits<double>::quiet_NaN() : std::log(x(0));
      return r;
   };

   Eigen::VectorXd x0(1);
   x0 << 0.1;

   const auto res =
      newton_fd(f, x0, {.precision = 1e-10, .max_evaluations = 100});

   BOOST_REQUIRE(res.converged);
   BOOST_CHECK_CLOSE_FRACTION(res.x(0), 1., 1e-9);
}

BOOST_AUTO_TEST_CASE(test_no_root)
{
   // x^2 + 1 has no real root: no convergence within the budget
   const auto f = [](const Eigen::VectorXd& x) -> Eigen::VectorXd {
      Eigen::VectorXd r(1);
      r(0) = x(0) * x(0) + 1.;
      return r;
   };

   Eigen::VectorXd x0(1);
   x0 << 3.;

   const auto res =
      newton_fd(f, x0, {.precision = 1e-10, .max_evaluations = 30});

   BOOST_CHECK(!res.converged);
   BOOST_CHECK_LE(res.evaluations, 30);
}

BOOST_AUTO_TEST_CASE(test_median_of_second_half)
{
   const auto vec = [](double a, double b) {
      Eigen::VectorXd v(2);
      v << a, b;
      return v;
   };

   BOOST_CHECK_EQUAL(median_of_second_half({}).size(), 0);
   BOOST_CHECK_EQUAL(median_of_second_half({vec(1., 2.)}), vec(1., 2.));

   // the first two points are ignored, odd number of remaining points
   BOOST_CHECK_EQUAL(
      median_of_second_half({vec(1e10, 0.), vec(-1e10, 0.), vec(3., -1.),
                             vec(1., 5.), vec(2., 1e10)}),
      vec(2., 5.));

   // even number of remaining points
   BOOST_CHECK_EQUAL(median_of_second_half({vec(1e10, 0.), vec(-1e10, 0.),
                                            vec(3., -1.), vec(1., 5.)}),
                     vec(2., 2.));
}
