#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_basic_rk_integrator

#include <boost/test/unit_test.hpp>

#include "basic_rk_integrator.hpp"
#include "error.hpp"

#include <Eigen/Core>

using namespace flexiblesusy;

namespace
{

/// integrates dy/dx = sign * y^2, y(0) = 1, which diverges at x = sign
RGIntegrationError integrate_towards_pole(double sign)
{
   const auto beta = [sign](double, const Eigen::ArrayXd& y) -> Eigen::ArrayXd {
      return sign * y.square();
   };
   Eigen::ArrayXd y(Eigen::ArrayXd::Ones(1));

   try {
      const runge_kutta::Basic_rk_integrator<Eigen::ArrayXd> integrator;
      integrator(0., 2. * sign, y, beta, 1e-5);
   } catch (const RGIntegrationError& e) {
      return e;
   }

   throw SetupError("integration over the pole didn't fail");
}

} // anonymous namespace

// the minimum step size must be the same for running up and down
BOOST_AUTO_TEST_CASE(test_minimum_step_size)
{
   const auto up = integrate_towards_pole(1.);
   const auto down = integrate_towards_pole(-1.);

   BOOST_CHECK(up.get_reason() ==
               RGIntegrationError::Reason::step_size_underflow);
   BOOST_CHECK(down.get_reason() ==
               RGIntegrationError::Reason::step_size_underflow);
   BOOST_CHECK_CLOSE_FRACTION(up.get_parameter_value(),
                              down.get_parameter_value(), 1e-6);
}
