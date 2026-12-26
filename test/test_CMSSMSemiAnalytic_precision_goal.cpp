#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_CMSSMSemiAnalytic_precision_goal

#include <boost/test/unit_test.hpp>

#include "CMSSMSemiAnalytic_input_parameters.hpp"
#include "CMSSMSemiAnalytic_semi_analytic_spectrum_generator.hpp"
#include "lowe.h"
#include "spectrum_generator_settings.hpp"

#include <Eigen/Core>

using namespace flexiblesusy;

namespace
{

/// up-type squark, neutralino and gluino masses for a given precision goal
Eigen::ArrayXd calculate_masses(double precision_goal)
{
   CMSSMSemiAnalytic_input_parameters input;
   input.m12 = 500.;
   input.TanBeta = 10.;
   input.Azero = 0.;
   input.MuInput = 622.64193;

   softsusy::QedQcd qedqcd;
   qedqcd.to(qedqcd.displayPoleMZ());

   Spectrum_generator_settings settings;
   settings.set(Spectrum_generator_settings::precision, precision_goal);

   CMSSMSemiAnalytic_spectrum_generator<Semi_analytic> generator;
   generator.set_settings(settings);
   generator.run(qedqcd, input);

   BOOST_REQUIRE(!generator.get_problems().have_problem());

   const auto physical = generator.get_model().get_physical();
   Eigen::ArrayXd masses(physical.MSu.size() + physical.MSe.size() +
                         physical.MChi.size() + 1);
   masses << physical.MSu, physical.MSe, physical.MChi, physical.MGlu;

   return masses.abs();
}

} // anonymous namespace

/**
 * The RG running must be more precise than the precision goal, because
 * its errors shift the solution of the boundary value problem.  In
 * this model they are amplified: with a running precision equal to the
 * precision goal the masses differ from the exact ones by 30 times the
 * goal (about 3 times with a 10 times more precise running).
 */
BOOST_AUTO_TEST_CASE( test_masses_reach_precision_goal )
{
   const Eigen::ArrayXd exact = calculate_masses(1e-8);

   for (const double goal : {1e-4, 1e-5}) {
      const double max_rel_diff =
         (calculate_masses(goal) / exact - 1.).abs().maxCoeff();
      BOOST_TEST_MESSAGE("goal " << goal << ": " << max_rel_diff / goal);
      BOOST_CHECK_LT(max_rel_diff, 10 * goal);
   }
}
