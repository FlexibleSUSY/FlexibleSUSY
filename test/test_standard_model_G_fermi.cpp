#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_standard_model_G_fermi

#include <boost/test/unit_test.hpp>

#include "config.h"
#include "error.hpp"
#include "ew_input.hpp"
#include "lowe.h"
#include "standard_model.hpp"
#include "weinberg_angle.hpp"
#include "wrappers.hpp"

using namespace flexiblesusy;


// Initializes the SM at the given `loops' level with G_Fermi as input.
// Then re-calculates G_Fermi at the given `loops' level.
// The resulting G_Fermi should be equal to the input value of G_Fermi in qedqcd.
double calculate_G_fermi(const softsusy::QedQcd& qedqcd, int loops, double precision)
{
   Threshold_corrections tc;
   tc.sin_theta_w = loops;

   BOOST_TEST_MESSAGE("initialize SM ...");
   standard_model::Standard_model sm;
   sm.set_precision(precision);
   sm.set_pole_mass_loop_order(loops);
   sm.set_ewsb_loop_order(loops);
   sm.set_threshold_corrections(tc);

   // determines sin(theta_w) from input value of G_Fermi
   sm.initialise_from_input(qedqcd);
   sm.calculate_DRbar_masses();
   sm.solve_ewsb();
   sm.calculate_pole_masses();

   // determines G_Fermi from value of sin(theta_w)
   BOOST_TEST_MESSAGE("calculate G_Fermi ...");
   return sm.calculate_G_fermi(qedqcd);
}


BOOST_AUTO_TEST_CASE( test_G_fermi )
{
   softsusy::QedQcd qedqcd;
   const double precision = 1e-5;
   const double G_fermi_input = qedqcd.displayFermiConstant();
   const double G_fermi_0l = calculate_G_fermi(qedqcd, 0, precision);
   const double G_fermi_1l = calculate_G_fermi(qedqcd, 1, precision);
   const double G_fermi_2l = calculate_G_fermi(qedqcd, 2, precision);

   BOOST_TEST_MESSAGE("G_fermi_input = " << G_fermi_input);
   BOOST_TEST_MESSAGE("G_fermi_0l = " << G_fermi_0l);
   BOOST_TEST_MESSAGE("G_fermi_1l = " << G_fermi_1l);
   BOOST_TEST_MESSAGE("G_fermi_2l = " << G_fermi_2l);

   BOOST_CHECK_CLOSE_FRACTION(G_fermi_input, G_fermi_0l, precision);
   BOOST_CHECK_CLOSE_FRACTION(G_fermi_input, G_fermi_1l, precision);
   BOOST_CHECK_CLOSE_FRACTION(G_fermi_input, G_fermi_2l, precision);
}

// convergence in the last allowed iteration isn't an error
BOOST_AUTO_TEST_CASE(test_G_fermi_convergence_in_last_iteration)
{
   softsusy::QedQcd qedqcd;
   standard_model::Standard_model sm;
   sm.initialise_from_input(qedqcd);
   sm.calculate_DRbar_masses();

   weinberg_angle::Weinberg_angle::Parameters pars;
   pars.fermi_constant = qedqcd.displayFermiConstant();
   pars.mw_pole = qedqcd.displayPoleMW();
   pars.mz_pole = qedqcd.displayPoleMZ();
   pars.mt_pole = qedqcd.displayPoleMt();
   pars.alpha_s = qedqcd.displayAlphaSInput();

   weinberg_angle::Weinberg_angle wein(&sm, pars);
   wein.set_number_of_loops(2);
   wein.set_number_of_iterations(1);

   wein.set_precision_goal(1.); // reached in the first iteration
   BOOST_CHECK_NO_THROW(wein.calculate_G_fermi());

   wein.set_precision_goal(1e-300); // not reached
   BOOST_CHECK_THROW(wein.calculate_G_fermi(), NoGFermiConvergenceError);
}
