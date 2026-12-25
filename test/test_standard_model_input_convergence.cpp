#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_standard_model_input_convergence

#include <boost/test/unit_test.hpp>

#include "error.hpp"
#include "ew_input.hpp"
#include "lowe.h"
#include "physical_input.hpp"
#include "standard_model.hpp"

#include <cmath>
#include <limits>

using namespace flexiblesusy;

namespace
{

standard_model::Standard_model
initialise_sm(double mt_pole, double mh_pole,
              double mz_pole = Electroweak_constants::MZ)
{
   softsusy::QedQcd qedqcd;
   qedqcd.setPoleMt(mt_pole);
   qedqcd.setPoleMZ(mz_pole);

   Physical_input input;
   input.set(Physical_input::mh_pole, mh_pole);

   standard_model::Standard_model sm{};
   sm.set_physical_input(input);
   sm.initialise_from_input(qedqcd);

   return sm;
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_converges)
{
   const auto sm = initialise_sm(173.34, 125.09);

   BOOST_CHECK(!sm.get_problems().have_problem());
   BOOST_CHECK_GT(sm.get_v(), 240.);
   BOOST_CHECK_LT(sm.get_v(), 260.);
}

// needs about 700 iterations
BOOST_AUTO_TEST_CASE(test_converges_slowly)
{
   const auto sm = initialise_sm(173.34, 600.);

   BOOST_CHECK(std::isfinite(sm.get_v()));
   BOOST_CHECK(std::isfinite(sm.get_Lambdax()));
}

// the iteration oscillates for these inputs
BOOST_AUTO_TEST_CASE(test_oscillation)
{
   BOOST_CHECK_THROW(initialise_sm(173.34, 650.), NoConvergenceError);
   BOOST_CHECK_THROW(initialise_sm(800., 125.09), NoConvergenceError);
}

BOOST_AUTO_TEST_CASE(test_nan)
{
   constexpr double nan = std::numeric_limits<double>::quiet_NaN();

   BOOST_CHECK_THROW(initialise_sm(173.34, nan), NoConvergenceError);
   BOOST_CHECK_THROW(initialise_sm(173.34, 125.09, 60.), NoConvergenceError);
}
