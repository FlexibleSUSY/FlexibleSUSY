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

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_SMNoFV_top_pole_mass

#include <algorithm>
#include <array>
#include <limits>
#include <numbers>
#include <sstream>

#include <Eigen/Core>
#include <boost/test/unit_test.hpp>

#include "SMNoFV_physical.hpp"
#include "SMNoFV_two_scale_model.hpp"
#include "SM_physical.hpp"
#include "SM_two_scale_model.hpp"
#include "loop_corrections.hpp"

/*
 * Tests of the top pole mass in the Standard Model, where the top quark is
 *
 *  - part of the multiplet Fu (model SM), or
 *  - a field of its own, Ft (model SMNoFV).
 *
 * The meta code creates different pole mass functions for the two cases.
 */

using namespace flexiblesusy;

namespace
{

constexpr double mt_running = 163.; // running top mass at 173.34 GeV

/// SM with realistic running parameters at 173.34 GeV, without quark mixing
SM<Two_scale> make_SM()
{
   const double v = 246.;
   const auto yukawa = [v](double mass) {
      Eigen::Matrix<double, 3, 3> y(Eigen::Matrix<double, 3, 3>::Zero());
      y(2, 2) = std::numbers::sqrt2 * mass / v;
      return y;
   };

   SM<Two_scale> m;
   m.set_scale(173.34);
   m.set_loops(5);
   m.set_g1(0.4626);
   m.set_g2(0.6478);
   m.set_g3(1.1666);
   m.set_Yu(yukawa(mt_running));
   m.set_Yd(yukawa(2.8));
   m.set_Ye(yukawa(1.75));
   m.set_Lambdax(0.2519);
   m.set_v(v);
   return m;
}

/// SMNoFV with the running parameters of the SM
SMNoFV<Two_scale> make_SMNoFV(const SM<Two_scale>& sm)
{
   SMNoFV<Two_scale> m;
   m.set_scale(sm.get_scale());
   m.set_g1(sm.get_g1());
   m.set_g2(sm.get_g2());
   m.set_g3(sm.get_g3());
   m.set_Yu(sm.get_Yu());
   m.set_Yd(sm.get_Yd());
   m.set_Ye(sm.get_Ye());
   m.set_Lambdax(sm.get_Lambdax());
   m.set_v(sm.get_v());
   return m;
}

double get_mt_pole(const SM_physical& physical) { return physical.MFu(2); }
double get_mt_pole(const SMNoFV_physical& physical) { return physical.MFt; }

/// top pole mass at the scale of the model, with loop_order >= 1
template <class Model>
double calculate_mt_pole(Model m, int loop_order)
{
   Loop_corrections loop_corrections;
   loop_corrections.top_qcd = loop_order - 1; // 0 = 1L, ..., 3 = 4L

   m.do_calculate_sm_pole_masses(true);
   m.set_precision(1e-8);
   m.set_loop_corrections(loop_corrections);
   m.set_pole_mass_loop_order(loop_order);
   m.set_ewsb_loop_order(loop_order);
   m.solve_ewsb_tree_level();
   m.calculate_DRbar_masses();
   m.solve_ewsb();
   m.calculate_pole_masses();

   if (m.get_problems().have_problem()) {
      std::ostringstream ostr;
      m.get_problems().print_problems(ostr);
      BOOST_FAIL(ostr.str());
   }

   return get_mt_pole(m.get_physical());
}

/// max(Mt) - min(Mt) for renormalization scales between mt/2 and 2 mt;
/// the parameters are run with the 5-loop beta functions of the SM
template <class Make_model>
double calculate_mt_pole_variation(int loop_order, Make_model make_model)
{
   constexpr std::array<double, 7> scale_factors{0.5,  0.65, 0.8, 1.,
                                                 1.25, 1.6,  2.};

   double mt_min = std::numeric_limits<double>::infinity();
   double mt_max = -mt_min;

   for (const double factor : scale_factors) {
      auto sm = make_SM();
      sm.run_to(factor * mt_running, 1e-8);
      const double mt_pole = calculate_mt_pole(make_model(sm), loop_order);
      mt_min = std::min(mt_min, mt_pole);
      mt_max = std::max(mt_max, mt_pole);
   }

   BOOST_TEST_MESSAGE(loop_order << "L: variation of Mt = " << mt_max - mt_min
                                 << " GeV");

   return mt_max - mt_min;
}

/// each loop order must reduce the scale dependence of Mt
template <class Make_model>
void check_scale_dependence(Make_model make_model)
{
   double previous = calculate_mt_pole_variation(1, make_model);

   for (int loop_order = 2; loop_order <= 4; ++loop_order) {
      const double variation =
         calculate_mt_pole_variation(loop_order, make_model);
      BOOST_CHECK_LT(variation, previous);
      previous = variation;
   }
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_scale_dependence_SM)
{
   check_scale_dependence([](const SM<Two_scale>& sm) { return sm; });
}

BOOST_AUTO_TEST_CASE(test_scale_dependence_SMNoFV)
{
   check_scale_dependence(make_SMNoFV);
}

BOOST_AUTO_TEST_CASE(test_SMNoFV_agrees_with_SM)
{
   const auto sm = make_SM();
   const auto smnofv = make_SMNoFV(sm);

   for (int loop_order = 1; loop_order <= 4; ++loop_order) {
      const double mt_sm = calculate_mt_pole(sm, loop_order);
      const double mt_smnofv = calculate_mt_pole(smnofv, loop_order);
      BOOST_TEST_MESSAGE(loop_order << "L: Mt = " << mt_sm << " GeV (SM), "
                                    << mt_smnofv << " GeV (SMNoFV)");
      BOOST_CHECK_CLOSE_FRACTION(mt_sm, mt_smnofv, 1e-8);
   }
}
