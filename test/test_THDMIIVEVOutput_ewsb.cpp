// ====================================================================
// This file is part of FlexibleSUSY.
//
// FlexibleSUSY is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published
// by the Free Software Foundation, either version 3 of the License,
// or (at your option) any later version.
//
// FlexibleSUSY is distributed in the hope that it will be useful, but
// WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
// General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with FlexibleSUSY.  If not, see
// <http://www.gnu.org/licenses/>.
// ====================================================================

/**
 * Tests the tree-level EWSB in a model without an analytic solution of
 * the EWSB equations and without soft masses that
 * calculate_DRbar_masses() could solve them for.  It then solves them
 * iteratively, which must not calculate the masses again (endless
 * recursion), and must leave the results of the loop-level EWSB alone.
 */

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_THDMIIVEVOutput_ewsb

#include <boost/test/unit_test.hpp>

#include "THDMIIVEVOutput_mass_eigenstates.hpp"
#include "THDMIIVEVOutput_two_scale_ewsb_solver.hpp"
#include "ewsb_solver.hpp"

#include <cmath>
#include <limits>
#include <memory>

using namespace flexiblesusy;

namespace
{

using Solver = THDMIIVEVOutput_ewsb_solver<Two_scale>;

constexpr double v1 = 50.;
constexpr double v2 = 240.;

/// model with a tree-level vacuum at (v1, v2)
THDMIIVEVOutput_mass_eigenstates make_model()
{
   THDMIIVEVOutput_mass_eigenstates m;
   m.set_ewsb_solver(std::make_shared<Solver>());
   m.set_ewsb_iteration_precision(1e-9);
   m.set_scale(173.);
   m.set_g1(0.46);
   m.set_g2(0.65);
   m.set_g3(1.1);
   m.set_Yu(2, 2, 0.9);
   m.set_Lambda1(2.);
   m.set_Lambda2(1.);
   m.set_Lambda3(0.5);
   m.set_Lambda4(0.8);
   m.set_Lambda5(-2.);
   m.set_M122(1000.);
   m.set_v1(v1);
   m.set_v2(v2);

   // the EWSB equations are linear in M112 and M222
   const double eq1 = m.get_ewsb_eq_hh_1();
   const double eq2 = m.get_ewsb_eq_hh_2();
   m.set_M112(1.);
   m.set_M222(1.);
   m.set_M112(-eq1 / (m.get_ewsb_eq_hh_1() - eq1));
   m.set_M222(-eq2 / (m.get_ewsb_eq_hh_2() - eq2));

   return m;
}

double get_mw(const THDMIIVEVOutput_mass_eigenstates& m, double vu, double vd)
{
   return 0.5 * m.get_g2() * std::hypot(vu, vd);
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_tree_level_solution)
{
   auto m = make_model();
   m.set_v1(1.05 * v1);
   m.set_v2(1.05 * v2);

   BOOST_REQUIRE_EQUAL(m.solve_ewsb_tree_level(), EWSB_solver::SUCCESS);
   BOOST_CHECK_CLOSE_FRACTION(m.get_v1(), v1, 1e-6);
   BOOST_CHECK_CLOSE_FRACTION(m.get_v2(), v2, 1e-6);
}

BOOST_AUTO_TEST_CASE(test_DRbar_masses)
{
   auto m = make_model();
   m.set_v1(1.05 * v1);
   m.set_v2(1.05 * v2);

   m.calculate_DRbar_masses();

   // masses at the tree-level vacuum, VEVs restored
   BOOST_CHECK_CLOSE_FRACTION(m.get_MVWm(), get_mw(m, v1, v2), 1e-6);
   BOOST_CHECK_EQUAL(m.get_v1(), 1.05 * v1);
   BOOST_CHECK_EQUAL(m.get_v2(), 1.05 * v2);
   BOOST_CHECK(!m.get_problems().have_problem());
}

BOOST_AUTO_TEST_CASE(test_failure_flags_the_loop_order)
{
   auto m = make_model();
   m.set_M112(std::numeric_limits<double>::quiet_NaN());

   BOOST_REQUIRE(m.solve_ewsb_tree_level() != EWSB_solver::SUCCESS);
   BOOST_CHECK(m.get_problems().no_ewsb_tree_level());
   BOOST_CHECK(!m.get_problems().no_ewsb());

   // a solution at tree level doesn't remove a loop-level problem
   m = make_model();
   m.get_problems().flag_no_ewsb();
   m.get_problems().flag_no_ewsb_tree_level();
   BOOST_REQUIRE_EQUAL(m.solve_ewsb_tree_level(), EWSB_solver::SUCCESS);
   BOOST_CHECK(!m.get_problems().no_ewsb_tree_level());
   BOOST_CHECK(m.get_problems().no_ewsb());
}

BOOST_AUTO_TEST_CASE(test_one_loop_solution)
{
   auto m = make_model();
   const auto solver = std::make_shared<Solver>();
   m.set_ewsb_solver(solver);
   m.set_ewsb_loop_order(1);
   m.calculate_DRbar_masses();

   BOOST_REQUIRE_EQUAL(m.solve_ewsb(), EWSB_solver::SUCCESS);
   BOOST_CHECK(!m.get_problems().no_ewsb());

   // the loop corrections move the VEVs, but not the tree-level masses
   BOOST_CHECK_GT(std::abs(m.get_v2() - v2), 1.);
   BOOST_CHECK_CLOSE_FRACTION(m.get_MVWm(), get_mw(m, v1, v2), 1e-6);
   BOOST_CHECK_SMALL(m.tadpole_equations().norm() / std::pow(v2, 3), 1e-6);

   // the solver keeps the loop-level solution, not the tree-level one
   const auto last = solver->get_last_ewsb_solution();
   BOOST_REQUIRE_EQUAL(last.size(), 2);
   BOOST_CHECK_EQUAL(last(0), m.get_v1());
   BOOST_CHECK_EQUAL(last(1), m.get_v2());
}
