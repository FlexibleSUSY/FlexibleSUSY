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

#ifndef TEST_CONSISTENT_EWSB_H
#define TEST_CONSISTENT_EWSB_H

/**
 * @file test_consistent_ewsb.hpp
 * @brief checks of the consistent solution of the EWSB eqs.
 *
 * The checks use the Goldstone theorem: the 1-loop effective
 * potential is gauge invariant for any field values and parameters,
 * so the CP-odd Goldstone direction G of the Higgs doublets fulfils
 *
 *    G^T Sigma_A(0) G = sum_i v_i t_i / v^2
 *
 * for the 1-loop tadpoles t_i (in the FlexibleSUSY convention, where
 * the EWSB eqs. read t_0 - t_i = 0) and the 1-loop CP-odd self-energy
 * at zero momentum, at every point in parameter space.  Hence, the
 * same relation holds for the derivatives along any direction in
 * parameter space, in particular for the 2-loop shifts of the
 * consistent EWSB solution (as long as no Goldstone mass is frozen,
 * which is the case in SUSY models, where the Goldstone bosons get a
 * mass from the D-terms in the gaugeless limit).
 */

#include "ewsb_solver.hpp"
#include "spectrum_generator_settings.hpp"
#include "lowe.h"

#include <Eigen/Core>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <utility>

namespace flexiblesusy {
namespace test_consistent_ewsb {

/// Goldstone direction in the basis (sigma_d, sigma_u, other CP-odd scalars)
inline Eigen::VectorXd goldstone_direction(double vd, double vu, Eigen::Index dim)
{
   Eigen::VectorXd G = Eigen::VectorXd::Zero(dim);
   const double v = std::sqrt(vd*vd + vu*vu);
   G(0) = vd / v;
   G(1) = -vu / v;
   return G;
}

/// copy of the model with the EWSB output parameters at their tree-level solution
template <class Model>
Model make_tree_level_model(const Model& model)
{
   Model tree(model);
   using Tadpoles_t = Eigen::Array<double,Model::number_of_ewsb_equations,1>;
   if (tree.solve_ewsb_tree_level_with_tadpoles(Tadpoles_t::Zero()) != EWSB_solver::SUCCESS) {
      throw std::runtime_error("no tree-level EWSB solution");
   }
   tree.calculate_DRbar_masses();
   return tree;
}

/// {lhs, rhs} of the 1-loop Goldstone identity in the gaugeless Landau gauge copy
template <class Landau, class Model>
std::pair<double,double> one_loop_goldstone_identity(const Model& tree)
{
   const Landau landau(tree, false);
   const auto t = landau.tadpoles_1loop_effpot();
   const Eigen::MatrixXd SA = landau.self_energy_Ah_1loop_effpot_matrix();
   const double vd = tree.get_vd(), vu = tree.get_vu();
   const Eigen::VectorXd G = goldstone_direction(vd, vu, SA.rows());
   return {G.dot(SA*G), (vd*t(0) + vu*t(1)) / (vd*vd + vu*vu)};
}

/// {lhs, rhs} of the Goldstone identity for the 2-loop shifts
template <class Shifts, class Model>
std::pair<double,double> shift_goldstone_identity(const Model& tree, const Shifts& shifts)
{
   const double vd = tree.get_vd(), vu = tree.get_vu();
   const Eigen::VectorXd G = goldstone_direction(vd, vu, shifts.self_energy_Ah.rows());
   return {G.dot(shifts.self_energy_Ah*G),
           (vd*shifts.tadpoles(0) + vu*shifts.tadpoles(1)) / (vd*vd + vu*vu)};
}

/// result of the comparison of the symbolic and numerical shifts
struct Shift_comparison {
   double deviation{0.};     ///< largest |symbolic - numerical| / largest |numerical|
   double norm{0.};          ///< largest |numerical| entry
   double error_estimate{0.};///< error estimate of the numerical derivative
   double step{0.};          ///< step of the numerical derivative (0 if not calculated)
   bool symbolic{false};     ///< symbolic shifts available
};

/// compares the symbolic 2-loop shifts with the numerical derivative
template <class Model>
Shift_comparison compare_symbolic_numerical_shifts(const Model& tree)
{
   const auto sym = tree.calculate_consistent_ewsb_shifts_symbolically();
   const auto num = tree.calculate_consistent_ewsb_shifts_numerically();

   const auto flatten = [](const auto& sh) {
      Eigen::VectorXd v(sh.tadpoles.size() + sh.self_energy_hh.size() + sh.self_energy_Ah.size());
      v << sh.tadpoles.matrix(),
           Eigen::Map<const Eigen::VectorXd>(sh.self_energy_hh.data(), sh.self_energy_hh.size()),
           Eigen::Map<const Eigen::VectorXd>(sh.self_energy_Ah.data(), sh.self_energy_Ah.size());
      return v;
   };

   const Eigen::VectorXd vs = flatten(sym), vn = flatten(num);

   Shift_comparison result;
   result.symbolic = sym.symbolic;
   result.error_estimate = num.error_estimate;
   result.step = num.step;
   result.norm = vn.cwiseAbs().maxCoeff();
   if (vs.size() != vn.size()) {
      result.deviation = 1.;
   } else if (result.norm > 0.) {
      result.deviation = (vs - vn).cwiseAbs().maxCoeff() / result.norm;
   } else {
      result.deviation = vs.cwiseAbs().maxCoeff();
   }

   std::cout << "   symbolic vs numerical shifts: rel. deviation " << result.deviation
             << ", largest shift " << result.norm
             << ", error estimate of the numerical derivative " << result.error_estimate
             << (result.symbolic ? "" : " (symbolic shifts not available)") << '\n';

   return result;
}

inline double rel_diff(const std::pair<double,double>& p)
{
   const double norm = std::max(std::abs(p.first), std::abs(p.second));
   return norm == 0. ? 0. : std::abs(p.first - p.second) / norm;
}

inline softsusy::QedQcd make_qedqcd()
{
   softsusy::QedQcd qedqcd;
   qedqcd.setPoleMZ(91.1876);
   qedqcd.setPoleMW(80.384);
   qedqcd.setPoleMt(173.34);
   qedqcd.setPoleMtau(1.777);
   qedqcd.setMbMb(4.18);
   qedqcd.setAlphaEmInput(1/127.944);
   qedqcd.setAlphaSInput(0.1184);
   qedqcd.setFermiConstant(1.1663787e-5);
   qedqcd.to(qedqcd.displayPoleMZ());
   return qedqcd;
}

/// runs the two-scale spectrum generator at 2-loop with the given EWSB solution method
template <class Spectrum_generator, class Input>
Spectrum_generator run(const Input& input, int ewsb_solution_method)
{
   Spectrum_generator_settings settings;
   settings.set(Spectrum_generator_settings::precision, 1.0e-6);
   settings.set(Spectrum_generator_settings::pole_mass_loop_order, 2);
   settings.set(Spectrum_generator_settings::ewsb_loop_order, 2);
   settings.set(Spectrum_generator_settings::beta_loop_order, 3);
   settings.set(Spectrum_generator_settings::threshold_corrections_loop_order, 2);
   settings.set(Spectrum_generator_settings::calculate_sm_masses, 0);
   settings.set(Spectrum_generator_settings::loop_library, 0);
   settings.set(Spectrum_generator_settings::ewsb_solution_method, ewsb_solution_method);

   Spectrum_generator spectrum_generator;
   spectrum_generator.set_settings(settings);
   spectrum_generator.run(make_qedqcd(), input);

   return spectrum_generator;
}

} // namespace test_consistent_ewsb
} // namespace flexiblesusy

#endif
