
#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_SMnoGUT_initial_guesser

#include <boost/test/unit_test.hpp>

#include "SMnoGUT_ewsb_solver_interface.hpp"
#include "SMnoGUT_input_parameters.hpp"
#include "SMnoGUT_two_scale_initial_guesser.hpp"
#include "SMnoGUT_two_scale_low_scale_constraint.hpp"
#include "SMnoGUT_two_scale_model.hpp"
#include "SMnoGUT_two_scale_susy_scale_constraint.hpp"
#include "error.hpp"
#include "lowe.h"

#include <memory>

using namespace flexiblesusy;

namespace
{

/// EWSB solver which always throws
class Throwing_ewsb_solver : public SMnoGUT_ewsb_solver_interface
{
public:
   void set_loop_order(int l) override { loop_order = l; }
   void set_number_of_iterations(int n) override { iterations = n; }
   void set_precision(double p) override { precision = p; }

   int get_loop_order() const override { return loop_order; }
   int get_number_of_iterations() const override { return iterations; }
   double get_precision() const override { return precision; }

   int solve(SMnoGUT_mass_eigenstates& /* model */) override
   {
      throw PhysicalError("EWSB failed");
   }

private:
   int loop_order{2};
   int iterations{100};
   double precision{1e-5};
};

} // anonymous namespace

/// The initial guess is made with tree-level EWSB.  The EWSB loop order
/// of the model must be restored also if an error occurs.
BOOST_AUTO_TEST_CASE(test_ewsb_loop_order_is_restored_after_error)
{
   SMnoGUT_input_parameters input;
   input.LambdaIN = 0.25;

   softsusy::QedQcd qedqcd;
   qedqcd.to(qedqcd.displayPoleMZ());

   SMnoGUT<Two_scale> model(input);
   model.set_ewsb_solver(std::make_shared<Throwing_ewsb_solver>());
   model.set_ewsb_loop_order(2);

   const SMnoGUT_low_scale_constraint<Two_scale> low_constraint(&model, qedqcd);
   const SMnoGUT_susy_scale_constraint<Two_scale> susy_constraint(&model,
                                                                  qedqcd);

   SMnoGUT_initial_guesser<Two_scale> guesser(&model, qedqcd, low_constraint,
                                              susy_constraint);

   BOOST_CHECK_THROW(guesser.guess(), PhysicalError);
   BOOST_CHECK_EQUAL(model.get_ewsb_loop_order(), 2);
}
