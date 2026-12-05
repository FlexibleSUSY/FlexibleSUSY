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

// Tests the loop tadpoles in the FlexibleEFTHiggs matching of a model
// whose tree-level EWSB output parameters include VEVs (vS, vT), so
// that the tadpoles don't simply shift the diagonal of the Higgs mass
// matrix (issue #287).

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_MRSSMEFTHiggs_tadpoles

#include <boost/test/unit_test.hpp>

#include "MRSSMEFTHiggs_input_parameters.hpp"
#include "MRSSMEFTHiggs_mass_eigenstates.hpp"
#include "MRSSMEFTHiggs_two_scale_spectrum_generator.hpp"
#include "ewsb_solver.hpp"
#include "linalg2.hpp"
#include "lowe.h"
#include "spectrum_generator_settings.hpp"
#include "two_scale_solver.hpp"
#include "wrappers.hpp"

#include <Eigen/Core>
#include <cmath>

using namespace flexiblesusy;

namespace
{

/// input of model_files/MRSSMEFTHiggs/LesHouches.in.MRSSMEFTHiggs
MRSSMEFTHiggs_input_parameters make_input()
{
   MRSSMEFTHiggs_input_parameters input;
   input.TanBeta = 5;
   input.MS = 1000;
   input.LamTDInput = -0.1;
   input.LamTUInput = -0.1;
   input.LamSDInput = -0.1;
   input.LamSUInput = -0.1;
   input.MuDInput = 1000;
   input.MuUInput = 1000;
   input.BMuInput = 1000;
   input.mq2Input = 1e6 * Eigen::Matrix<double, 3, 3>::Identity();
   input.ml2Input = 1e6 * Eigen::Matrix<double, 3, 3>::Identity();
   input.mu2Input = 1e6 * Eigen::Matrix<double, 3, 3>::Identity();
   input.md2Input = 1e6 * Eigen::Matrix<double, 3, 3>::Identity();
   input.me2Input = 1e6 * Eigen::Matrix<double, 3, 3>::Identity();
   input.mS2Input = 1e6;
   input.mT2Input = 1e6;
   input.moc2Input = 1e6;
   input.mRd2Input = 1e6;
   input.mRu2Input = 1e6;
   input.MDBSInput = 1000;
   input.MDWBTInput = 1000;
   input.MDGocInput = 1000;
   return input;
}

/// BSM model at the matching scale, with the parameters of
/// solve_ewsb_tree_level_custom() solved at tree level
MRSSMEFTHiggs_mass_eigenstates make_model()
{
   Spectrum_generator_settings settings;
   settings.set(Spectrum_generator_settings::calculate_sm_masses, 0);
   settings.set(Spectrum_generator_settings::calculate_bsm_masses, 0);
   settings.set(Spectrum_generator_settings::eft_matching_loop_order_down, 1);
   settings.set(Spectrum_generator_settings::loop_library, 1);

   MRSSMEFTHiggs_spectrum_generator<Two_scale> sg;
   sg.set_settings(settings);
   sg.run(softsusy::QedQcd(), make_input());
   BOOST_REQUIRE(!sg.get_problems().have_problem());

   MRSSMEFTHiggs_mass_eigenstates model(sg.get_model());
   model.run_to(make_input().MS);
   model.set_pole_mass_loop_order(1);
   model.set_ewsb_loop_order(0);
   model.solve_ewsb_tree_level_custom();
   model.calculate_DRbar_masses();

   return model;
}

/// 1-loop tadpoles, as in tadpole_equations()
Eigen::Matrix<double, MRSSMEFTHiggs_mass_eigenstates::number_of_ewsb_equations,
              1>
calculate_loop_tadpoles(MRSSMEFTHiggs_mass_eigenstates model)
{
   model.set_ewsb_loop_order(0);
   const auto eqs_0l = model.tadpole_equations();
   model.set_ewsb_loop_order(1);
   const auto eqs_1l = model.tadpole_equations();
   return (eqs_0l - eqs_1l).eval();
}

double lightest_eigenvalue(const Eigen::Matrix<double, 4, 4>& m)
{
   Eigen::Array<double, 4, 1> ev;
   fs_diagonalize_hermitian(m, ev);
   return ev(0);
}

} // anonymous namespace

// The EWSB equations, solved with given tadpoles, must hold with these
// tadpoles.
BOOST_AUTO_TEST_CASE(test_solve_ewsb_tree_level_custom_with_tadpoles)
{
   const auto model = make_model();
   const auto tadpole = calculate_loop_tadpoles(model);

   BOOST_TEST_MESSAGE("1L tadpoles: " << tadpole.transpose());
   BOOST_REQUIRE(tadpole.cwiseAbs().maxCoeff() > 0);

   auto model_t = model;
   BOOST_REQUIRE_EQUAL(model_t.solve_ewsb_tree_level_custom(tadpole),
                       EWSB_solver::SUCCESS);
   model_t.set_ewsb_loop_order(0);
   const auto eqs = model_t.tadpole_equations();

   for (int i = 0; i < tadpole.size(); ++i) {
      BOOST_CHECK_CLOSE_FRACTION(eqs(i), tadpole(i), 1e-9);
   }

   // with zero tadpoles, the result of solve_ewsb_tree_level_custom()
   auto model_0 = model;
   model_0.solve_ewsb_tree_level_custom(decltype(tadpole)::Zero());
   BOOST_CHECK_CLOSE_FRACTION(model_0.get_vS(), model.get_vS(), 1e-12);
   BOOST_CHECK_CLOSE_FRACTION(model_0.get_vT(), model.get_vT(), 1e-12);
   BOOST_CHECK_CLOSE_FRACTION(model_0.get_mHd2(), model.get_mHd2(), 1e-12);
   BOOST_CHECK_CLOSE_FRACTION(model_0.get_mHu2(), model.get_mHu2(), 1e-12);
}

// The 1-loop Higgs mass from the tree-level mass matrix with the loop
// tadpoles (as in the matching) agrees with the one from the parameters
// that solve the 1-loop EWSB equations, up to 2-loop terms.  Adding the
// tadpoles to the diagonal of the mass matrix, as before issue #287 was
// fixed, does not.
BOOST_AUTO_TEST_CASE(test_mh2_1loop_with_tadpoles)
{
   const auto model = make_model();
   const auto tadpole = calculate_loop_tadpoles(model);
   const double p = model.get_Mhh(0);
   const Eigen::Matrix<double, 4, 4> self_energy =
      Re(model.self_energy_hh_1loop(p));

   // as in the matching
   auto model_t = model;
   model_t.solve_ewsb_tree_level_custom(tadpole);
   const double mh2_new =
      lightest_eigenvalue(model_t.get_mass_matrix_hh() - self_energy);

   // parameters that solve the 1-loop EWSB equations
   auto model_1l = model;
   model_1l.set_ewsb_loop_order(1);
   BOOST_REQUIRE_EQUAL(model_1l.solve_ewsb(), EWSB_solver::SUCCESS);
   const double mh2_full =
      lightest_eigenvalue(model_1l.get_mass_matrix_hh() - self_energy);

   // tadpoles on the diagonal, as before issue #287 was fixed
   Eigen::Matrix<double, 4, 1> vevs;
   vevs << model.get_vd(), model.get_vu(), model.get_vS(), model.get_vT();
   const double mh2_diag = lightest_eigenvalue(
      model.get_mass_matrix_hh() - self_energy +
      Eigen::Matrix<double, 4, 4>(tadpole.cwiseQuotient(vevs).asDiagonal()));

   const double mh2_tree = Sqr(model.get_Mhh(0));

   BOOST_TEST_MESSAGE("mh2: tree = " << mh2_tree << ", new = " << mh2_new
                                     << ", full 1L EWSB = " << mh2_full
                                     << ", diagonal = " << mh2_diag);

   const double delta_1l = std::abs(mh2_full - mh2_tree);

   BOOST_CHECK_SMALL(mh2_new - mh2_full, 1e-3 * delta_1l);
   BOOST_CHECK_GT(std::abs(mh2_diag - mh2_full), 1e-2 * delta_1l);
}
