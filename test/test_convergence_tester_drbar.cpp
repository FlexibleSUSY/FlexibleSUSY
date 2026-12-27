#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_convergence_tester_drbar

#include <boost/test/unit_test.hpp>

#include "convergence_tester_drbar.hpp"

#include <cstddef>
#include <vector>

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

/// tester with given relative differences to the last iteration
struct Step_tester : public Convergence_tester_DRbar<Model> {
   Step_tester(const Model* model, const std::vector<double>& steps_)
      : Convergence_tester_DRbar<Model>(model, 1e-4), steps(steps_)
   {
   }
   double max_rel_diff() const override
   {
      return steps.at(get_iteration() - 1);
   }

   /// number of iterations until convergence (0: not converged)
   std::size_t count_iterations()
   {
      restart();
      for (std::size_t i = 1; i <= steps.size() + 1; i++) {
         if (accuracy_goal_reached()) {
            return i;
         }
      }
      return 0;
   }

private:
   std::vector<double> steps;
};

bool converged_after_scale_change(double new_scale)
{
   Model model;
   Tester tester(&model, 1e-4);
   tester.set_required_steps(1);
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

/// a single small step can be accidental, so two in a row are needed
BOOST_AUTO_TEST_CASE(test_required_steps)
{
   const Model model;

   Step_tester accidental(&model, {1e-2, 1e-5, 1e-3, 1e-5, 1e-6, 1e-7});
   BOOST_CHECK_EQUAL(accidental.count_iterations(), 6);
   BOOST_CHECK_EQUAL(accidental.count_iterations(), 6); // after restart()
   accidental.set_required_steps(1);
   BOOST_CHECK_EQUAL(accidental.count_iterations(), 3);

   Step_tester alternating(&model, {1e-5, 1e-3, 1e-5, 1e-3});
   BOOST_CHECK_EQUAL(alternating.count_iterations(), 0);
}

BOOST_AUTO_TEST_CASE(test_max_iterations)
{
   const Model model;
   BOOST_CHECK_EQUAL(Tester(&model, 1e-4).max_iterations(), 40);
   BOOST_CHECK_EQUAL(Tester(&model, 0.9).max_iterations(), 3);
   BOOST_CHECK_EQUAL(Tester(&model, 1.).max_iterations(), 3);
   BOOST_CHECK_EQUAL(Tester(&model, 10.).max_iterations(), 3);
}
