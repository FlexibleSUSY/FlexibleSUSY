#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_CMSSMSemiAnalytic_semi_analytic_solutions

#include <boost/test/unit_test.hpp>

#include "CMSSMSemiAnalytic_mass_eigenstates_decoupling_scheme.hpp"
#include "CMSSMSemiAnalytic_semi_analytic_model.hpp"
#include "CMSSMSemiAnalytic_semi_analytic_solutions.hpp"
#include "test.hpp"
#include "test_CMSSMSemiAnalytic.hpp"

using namespace flexiblesusy;

BOOST_AUTO_TEST_CASE( test_CMSSMSemiAnalytic_coefficients )
{
   CMSSMSemiAnalytic_input_parameters input;
   CMSSMSemiAnalytic_mass_eigenstates model(input);
   setup_CMSSMSemiAnalytic(model, input);

   const double high_scale = 2.e16;
   model.run_to(high_scale);

   Boundary_values values;
   setup_high_scale_CMSSMSemiAnalytic(model, values);

   CMSSMSemiAnalytic_semi_analytic_solutions solns;
   solns.set_input_scale(high_scale);
   solns.set_output_scale(Electroweak_constants::MZ);

   solns.calculate_coefficients(model);

   model.run_to(Electroweak_constants::MZ);

   CMSSMSemiAnalytic_mass_eigenstates coeffs_model(model);
   solns.evaluate_solutions(coeffs_model);

   BOOST_CHECK_CLOSE_FRACTION(model.get_MassB(), coeffs_model.get_MassB(), 1.0e-3);
   BOOST_CHECK_CLOSE_FRACTION(model.get_MassWB(), coeffs_model.get_MassWB(), 1.0e-3);
   BOOST_CHECK_CLOSE_FRACTION(model.get_MassG(), coeffs_model.get_MassG(), 1.0e-3);

   BOOST_CHECK_CLOSE_FRACTION(model.get_BMu(), coeffs_model.get_BMu(), 1.0e-3);

   BOOST_CHECK_CLOSE_FRACTION(model.get_mHd2(), coeffs_model.get_mHd2(), 1.0e-3);
   BOOST_CHECK_CLOSE_FRACTION(model.get_mHu2(), coeffs_model.get_mHu2(), 1.0e-3);

   TEST_CLOSE_REL(model.get_TYu(), coeffs_model.get_TYu(), 1.0e-3);
   TEST_CLOSE_REL(model.get_TYd(), coeffs_model.get_TYd(), 1.0e-3);
   TEST_CLOSE_REL(model.get_TYe(), coeffs_model.get_TYe(), 1.0e-3);

   TEST_CLOSE_REL(model.get_mq2(), coeffs_model.get_mq2(), 1.0e-2);
   TEST_CLOSE_REL(model.get_mu2(), coeffs_model.get_mu2(), 1.0e-2);
   TEST_CLOSE_REL(model.get_md2(), coeffs_model.get_md2(), 1.0e-2);
   TEST_CLOSE_REL(model.get_ml2(), coeffs_model.get_ml2(), 1.0e-2);
   TEST_CLOSE_REL(model.get_me2(), coeffs_model.get_me2(), 1.0e-2);

   BOOST_CHECK_EQUAL(get_errors(), 0);
}

// the semi-analytic solutions can be evaluated in the decoupling scheme
BOOST_AUTO_TEST_CASE(test_CMSSMSemiAnalytic_evaluate_in_decoupling_scheme)
{
   CMSSMSemiAnalytic_input_parameters input;
   CMSSMSemiAnalytic_mass_eigenstates model(input);
   setup_CMSSMSemiAnalytic(model, input);

   const double high_scale = 2.e16;
   model.run_to(high_scale);

   Boundary_values values;
   setup_high_scale_CMSSMSemiAnalytic(model, values);

   CMSSMSemiAnalytic_semi_analytic_solutions solns;
   solns.set_input_scale(high_scale);
   solns.set_output_scale(Electroweak_constants::MZ);
   solns.calculate_coefficients(model);

   model.run_to(Electroweak_constants::MZ);

   CMSSMSemiAnalytic_mass_eigenstates full_model(model);
   solns.evaluate_solutions(full_model);

   CMSSMSemiAnalytic_mass_eigenstates_decoupling_scheme decoupling_model(model);
   decoupling_model.set_mHd2(0.);
   decoupling_model.set_mHu2(0.);
   decoupling_model.set_BMu(0.);
   decoupling_model.set_mq2(Eigen::Matrix<double, 3, 3>::Zero());
   decoupling_model.set_TYu(Eigen::Matrix<double, 3, 3>::Zero());
   solns.evaluate_solutions(decoupling_model);

   BOOST_CHECK_EQUAL(decoupling_model.get_MassB(), full_model.get_MassB());
   BOOST_CHECK_EQUAL(decoupling_model.get_MassG(), full_model.get_MassG());
   BOOST_CHECK_EQUAL(decoupling_model.get_BMu(), full_model.get_BMu());
   BOOST_CHECK_EQUAL(decoupling_model.get_mHd2(), full_model.get_mHd2());
   BOOST_CHECK_EQUAL(decoupling_model.get_mHu2(), full_model.get_mHu2());
   BOOST_CHECK(decoupling_model.get_TYu() == full_model.get_TYu());
   BOOST_CHECK(decoupling_model.get_mq2() == full_model.get_mq2());
   BOOST_CHECK(decoupling_model.get_me2() == full_model.get_me2());
   BOOST_CHECK(!full_model.get_mq2().isZero());
}

// a copy of the semi-analytic model has its own semi-analytic solutions
BOOST_AUTO_TEST_CASE(test_CMSSMSemiAnalytic_copy_owns_solutions)
{
   CMSSMSemiAnalytic_input_parameters input;
   CMSSMSemiAnalytic<Semi_analytic> model(input);
   setup_CMSSMSemiAnalytic(model, input);
   model.run_to(Electroweak_constants::MZ);

   model.calculate_semi_analytic_solutions(2.e16);
   const double coeff = model.get_mHd2Coeff1();

   CMSSMSemiAnalytic<Semi_analytic> copy(model);
   BOOST_CHECK(copy.get_ewsb_solver() != model.get_ewsb_solver());
   BOOST_CHECK_EQUAL(copy.get_mHd2Coeff1(), coeff);

   copy.calculate_semi_analytic_solutions(1.e10);
   BOOST_CHECK(copy.get_mHd2Coeff1() != coeff);
   BOOST_CHECK_EQUAL(model.get_mHd2Coeff1(), coeff);
   BOOST_CHECK_EQUAL(model.get_semi_analytic_solutions().get_input_scale(),
                     2.e16);

   CMSSMSemiAnalytic<Semi_analytic> assigned;
   assigned = model;
   BOOST_CHECK(assigned.get_ewsb_solver() != model.get_ewsb_solver());
   BOOST_CHECK_EQUAL(assigned.get_mHd2Coeff1(), coeff);
}
