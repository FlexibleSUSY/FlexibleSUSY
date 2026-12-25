#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_convergence_tester_drbar

#include <boost/test/unit_test.hpp>

#include "convergence_tester_drbar.hpp"

using namespace flexiblesusy;

namespace
{

struct Model {
   double scale{1000.};
   double get_scale() const { return scale; }
   void run_to(double q) { scale = q; }
   void calculate_DRbar_masses() {}
};

/// tester for which the parameters never change
struct Tester : public Convergence_tester_DRbar<Model> {
   using Convergence_tester_DRbar<Model>::Convergence_tester_DRbar;
   double max_rel_diff() const override { return 0.; }
};

bool converged_after_scale_change(double new_scale)
{
   Model model;
   Tester tester(&model, 1e-4);
   BOOST_CHECK(!tester.accuracy_goal_reached()); // nothing to compare with
   model.scale = new_scale;
   return tester.accuracy_goal_reached();
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_scale_change)
{
   BOOST_CHECK(converged_after_scale_change(1000.));
   BOOST_CHECK(converged_after_scale_change(1001.));
   BOOST_CHECK(converged_after_scale_change(999.));
   BOOST_CHECK(!converged_after_scale_change(1100.));
   BOOST_CHECK(!converged_after_scale_change(900.));
}

BOOST_AUTO_TEST_CASE(test_max_iterations)
{
   const Model model;
   BOOST_CHECK_EQUAL(Tester(&model, 1e-4).max_iterations(), 40);
   BOOST_CHECK_EQUAL(Tester(&model, 0.9).max_iterations(), 2);
   BOOST_CHECK_EQUAL(Tester(&model, 1.).max_iterations(), 2);
   BOOST_CHECK_EQUAL(Tester(&model, 10.).max_iterations(), 2);
}
