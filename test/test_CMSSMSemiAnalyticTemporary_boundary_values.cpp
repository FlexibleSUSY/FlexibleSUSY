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

// Checks that the semi-analytic solutions of CMSSMSemiAnalyticTemporary
// use the temporary setting {FSTemporary[Yu], 2 Yu} of its high-scale
// constraint in the boundary condition {T[Yu], Azero*Yu}, i.e. that
// TYu = 2 Azero Yu at the input scale, while Yu keeps its value.

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_CMSSMSemiAnalyticTemporary_boundary_values

#include <boost/test/unit_test.hpp>

#define private public

#include "CMSSMSemiAnalyticTemporary_input_parameters.hpp"
#include "CMSSMSemiAnalyticTemporary_mass_eigenstates.hpp"
#include "CMSSMSemiAnalyticTemporary_semi_analytic_solutions.hpp"

#undef private

#include "error_count.hpp"
#include "ew_input.hpp"
#include "test.hpp"
#include "wrappers.hpp"

#include <Eigen/Core>

using namespace flexiblesusy;

namespace
{

using Model = CMSSMSemiAnalyticTemporary_mass_eigenstates;
using Solutions = CMSSMSemiAnalyticTemporary_semi_analytic_solutions;

constexpr double m12 = 300.;
constexpr double Azero = -200.;
constexpr double m0Sq = 250. * 250.;
constexpr double BMu0 = -1.e4;
constexpr double Mu = 500.;

/// model at MZ with the third-generation Yukawa couplings
Model make_model()
{
   CMSSMSemiAnalyticTemporary_input_parameters input;
   input.m12 = m12;
   input.Azero = Azero;
   input.TanBeta = 7.;
   input.MuInput = Mu;

   const double alpha_s = 0.1176;
   const double alpha_em = 1. / 127.918;
   const double sw2 = 0.23122;
   const double vev = 246.;
   const double beta = ArcTan(input.TanBeta);

   Eigen::Matrix<double, 3, 3> Yu(Eigen::Matrix<double, 3, 3>::Zero());
   Eigen::Matrix<double, 3, 3> Yd(Eigen::Matrix<double, 3, 3>::Zero());
   Eigen::Matrix<double, 3, 3> Ye(Eigen::Matrix<double, 3, 3>::Zero());
   Yu(2, 2) = 165. * Sqrt(2.) / (vev * Sin(beta));
   Yd(2, 2) = 2.9 * Sqrt(2.) / (vev * Cos(beta));
   Ye(2, 2) = 1.77699 * Sqrt(2.) / (vev * Cos(beta));

   Model model(input);
   model.set_scale(Electroweak_constants::MZ);
   model.set_loops(1);
   model.set_thresholds(3);
   model.set_g1(Sqrt(4. * Pi * 5. * alpha_em / (3. * (1. - sw2))));
   model.set_g2(Sqrt(4. * Pi * alpha_em / sw2));
   model.set_g3(Sqrt(4. * Pi * alpha_s));
   model.set_Yu(Yu);
   model.set_Yd(Yd);
   model.set_Ye(Ye);
   model.set_Mu(Mu);
   model.set_vu(vev * Sin(beta));
   model.set_vd(vev * Cos(beta));

   return model;
}

/// boundary conditions of the high-scale constraint, with the
/// temporary value 2 Yu in the trilinear
void set_boundary_conditions(Model& model)
{
   model.set_TYu(2. * Azero * model.get_Yu());
   model.set_TYd(Azero * model.get_Yd());
   model.set_TYe(Azero * model.get_Ye());
   model.set_mq2(m0Sq * UNITMATRIX(3));
   model.set_mu2(m0Sq * UNITMATRIX(3));
   model.set_md2(m0Sq * UNITMATRIX(3));
   model.set_ml2(m0Sq * UNITMATRIX(3));
   model.set_me2(m0Sq * UNITMATRIX(3));
   model.set_mHd2(m0Sq);
   model.set_mHu2(m0Sq);
   model.set_MassB(m12);
   model.set_MassWB(m12);
   model.set_MassG(m12);
   model.set_BMu(BMu0);
   // values of the basis of the semi-analytic solutions
   model.set_m0Sq(m0Sq);
   model.set_BMu0(BMu0);
   model.set_MuBV(Mu);
}

Solutions::Boundary_values make_boundary_values()
{
   Solutions::Boundary_values values;
   values.m12 = m12;
   values.Azero = Azero;
   values.m0Sq = m0Sq;
   values.BMu0 = BMu0;
   values.Mu = Mu;
   return values;
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_set_to_boundary_values)
{
   Model model = make_model();
   const Eigen::Matrix<double, 3, 3> Yu = model.get_Yu();

   const Solutions solutions;
   solutions.set_to_boundary_values(model, make_boundary_values());

   const Eigen::Matrix<double, 3, 3> TYu = Azero * 2. * Yu;
   const Eigen::Matrix<double, 3, 3> TYd = Azero * model.get_Yd();
   TEST_CLOSE_REL(model.get_TYu(), TYu, 1e-15);
   TEST_CLOSE_REL(model.get_TYd(), TYd, 1e-15);
   // the temporary value of Yu is restored afterwards
   TEST_EQUALITY(model.get_Yu(), Yu);
}

BOOST_AUTO_TEST_CASE(test_coefficients)
{
   const double high_scale = 2.e16;

   Model model = make_model();
   model.run_to(high_scale);
   model.set_Mu(Mu);
   set_boundary_conditions(model);

   Solutions solutions;
   solutions.set_input_scale(high_scale);
   solutions.set_output_scale(Electroweak_constants::MZ);
   solutions.calculate_coefficients(model);

   model.run_to(Electroweak_constants::MZ);

   Model from_solutions(model);
   solutions.evaluate_solutions(from_solutions);

   // without the temporary value in the semi-analytic boundary
   // conditions, TYu(MZ) differs by O(1)
   TEST_CLOSE_REL(model.get_TYu(), from_solutions.get_TYu(), 1.0e-3);
   TEST_CLOSE_REL(model.get_TYd(), from_solutions.get_TYd(), 1.0e-3);
   BOOST_CHECK_CLOSE_FRACTION(model.get_mHu2(), from_solutions.get_mHu2(),
                              1.0e-3);
   TEST_CLOSE_REL(model.get_mq2(), from_solutions.get_mq2(), 1.0e-2);

   BOOST_CHECK_EQUAL(get_errors(), 0);
}
