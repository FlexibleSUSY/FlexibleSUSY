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

// The PMNS matrix of the SLHA output of UMSSM (Dirac neutrinos) is
// calculated from the DR-bar neutrino and charged-lepton mixing.  For
// neutrino Yukawa couplings built from a given PMNS matrix, the
// output must give it back in the PDG convention, whatever the signs
// of the lepton fields and the basis of the right-handed neutrinos.
// (The Yukawa couplings of UMSSM are real, so the PMNS matrix is real.)
//
// The weak mixing angle from muon decay mustn't depend on the PMNS
// matrix either, when the neutrino masses are negligible: the rate is
// summed over the unobserved neutrinos (bug 309).
//
// The low-scale constraint builds the neutrino Yukawa couplings from the
// PMNS matrix of the input (UPMNSIN) and the neutrino masses, so the
// output must give the input PMNS matrix back.  As the parameters are
// real, an input phase delta is replaced by 0 or pi, and the Majorana
// phases are dropped (they aren't physical for Dirac neutrinos).

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_UMSSM_pmns

#include <boost/test/unit_test.hpp>

#include "UMSSM_input_parameters.hpp"
#include "UMSSM_mass_eigenstates.hpp"
#include "UMSSM_model_slha.hpp"
#include "UMSSM_two_scale_low_scale_constraint.hpp"
#include "UMSSM_two_scale_model.hpp"
#include "UMSSM_two_scale_spectrum_generator.hpp"
#include "UMSSM_weinberg_angle.hpp"
#include "ew_input.hpp"
#include "lowe.h"
#include "pmns.hpp"
#include "spectrum_generator_settings.hpp"

#include <Eigen/Core>
#include <Eigen/Geometry>

#include <cmath>
#include <complex>
#include <numbers>
#include <utility>

using namespace flexiblesusy;

namespace
{

using Mat3 = Eigen::Matrix<double, 3, 3>;
using CMat3 = Eigen::Matrix<std::complex<double>, 3, 3>;

/// diagonal matrix of signs
Mat3 signs(double s1, double s2, double s3)
{
   return Eigen::Vector3d(s1, s2, s3).asDiagonal();
}

/// rotation by the angle a around the given axis
Mat3 rotation(double a, const Eigen::Vector3d& axis)
{
   return Eigen::AngleAxisd(a, axis.normalized()).toRotationMatrix();
}

/// PMNS matrix in PDG convention with delta = 0 (real)
Mat3 make_pmns()
{
   PMNS_parameters pars;
   pars.theta_12 = 0.5764;
   pars.theta_13 = 0.1472;
   pars.theta_23 = 0.7101;
   return pars.get_real_pmns();
}

/// largest absolute difference of the elements
double max_diff(const CMat3& a, const CMat3& b)
{
   return (a - b).cwiseAbs().maxCoeff();
}

constexpr double vu = 240.;
constexpr double vd = 24.;

/// sets the lepton Yukawa couplings built from the given PMNS matrix,
/// rotated by the given orthogonal matrices of the left-handed leptons
/// (rl), right-handed charged leptons (re) and right-handed neutrinos
/// (rv)
void set_lepton_yukawas(UMSSM_mass_eigenstates& model, const Mat3& pmns,
                        const Mat3& rl, const Mat3& re, const Mat3& rv)
{
   // neutrino masses (normal ordering) and charged-lepton Yukawas
   const Eigen::Vector3d mv(1.0e-11, 1.5e-11, 5.0e-11);
   const Eigen::Vector3d ye(2.9e-6, 6.0e-4, 1.0e-2);

   // Y = ZR^T diag ZL: mass matrix vu/sqrt(2) Yv = ZVL^T diag(mv) ZVR
   // with ZVL = pmns^T rl, so that ZEL ZVL^T = pmns for ZEL = rl
   const Mat3 Yv =
      std::sqrt(2.) / vu * rl.transpose() * pmns * mv.asDiagonal() * rv;
   const Mat3 Ye = re * ye.asDiagonal() * rl;

   model.set_Yv(Yv);
   model.set_Ye(Ye);
}

UMSSM_mass_eigenstates make_model()
{
   UMSSM_mass_eigenstates model;
   model.set_scale(91.1876);
   model.set_vu(vu);
   model.set_vd(vd);
   return model;
}

/// calculates the PMNS matrix of the SLHA output for Yukawa couplings
/// built from the given PMNS matrix, rotated by the given orthogonal
/// matrices of the left-handed leptons (rl), right-handed charged
/// leptons (re) and right-handed neutrinos (rv)
CMat3 calculate_slha_pmns(const Mat3& pmns, const Mat3& rl, const Mat3& re,
                          const Mat3& rv)
{
   auto model = make_model();
   set_lepton_yukawas(model, pmns, rl, re, rv);
   model.calculate_DRbar_masses();

   const bool convert_masses_to_slha = false;
   const UMSSM_slha slha(model, convert_masses_to_slha);

   return slha.get_pmns_matrix();
}

/// input parameters of model_files/UMSSM/LesHouches.in.UMSSM
UMSSM_input_parameters make_input()
{
   UMSSM_input_parameters input;
   input.m0 = 10000.;
   input.m12 = 10000.;
   input.TanBeta = 10.;
   input.Azero = 10000.;
   input.LambdaInput = 0.1;
   input.ALambdaInput = 10000.;
   input.vSInput = 10000.;
   input.Qq = 1. / std::sqrt(40.);
   input.Ql = 2. / std::sqrt(40.);
   input.QHd = -3. / std::sqrt(40.);
   input.QHu = -2. / std::sqrt(40.);
   input.Qd = 2. / std::sqrt(40.);
   input.Qu = 1. / std::sqrt(40.);
   input.Qe = 1. / std::sqrt(40.);
   input.Qs = 5. / std::sqrt(40.);
   input.Qv = 0.;
   return input;
}

/// SM input with neutrino masses (normal ordering) and the given PMNS
/// parameters
softsusy::QedQcd make_qedqcd(const PMNS_parameters& pars)
{
   softsusy::QedQcd qedqcd;
   qedqcd.setNeutrinoPoleMass(1, 1.0e-11);
   qedqcd.setNeutrinoPoleMass(2, 1.5e-11);
   qedqcd.setNeutrinoPoleMass(3, 5.0e-11);
   qedqcd.setPMNS(pars);
   return qedqcd;
}

/// solution of the spectrum generator for the given SM input
UMSSM<Two_scale> solve(const softsusy::QedQcd& qedqcd)
{
   const Spectrum_generator_settings settings;
   UMSSM_spectrum_generator<Two_scale> spectrum_generator;
   spectrum_generator.set_settings(settings);
   spectrum_generator.run(qedqcd, make_input());

   BOOST_REQUIRE(!spectrum_generator.get_problems().have_problem());

   return std::get<0>(spectrum_generator.get_models());
}

/// applies the low-scale constraint with the given PMNS parameters to
/// the model and returns the PMNS matrix of the SLHA output at that
/// scale
CMat3 calculate_slha_pmns_from_input(UMSSM<Two_scale> model,
                                     const PMNS_parameters& pars)
{
   softsusy::QedQcd qedqcd = make_qedqcd(pars);
   qedqcd.to(qedqcd.displayPoleMZ());

   UMSSM_low_scale_constraint<Two_scale> constraint(&model, qedqcd);
   constraint.initialize();
   model.run_to(constraint.get_scale());
   constraint.apply();
   model.calculate_DRbar_masses();

   const bool convert_masses_to_slha = false;
   const UMSSM_slha slha(model, convert_masses_to_slha);

   return slha.get_pmns_matrix();
}

PMNS_parameters make_pmns_parameters(double delta, double alpha_1,
                                     double alpha_2)
{
   PMNS_parameters pars;
   pars.theta_12 = 0.5764;
   pars.theta_13 = 0.1472;
   pars.theta_23 = 0.7101;
   pars.delta = delta;
   pars.alpha_1 = alpha_1;
   pars.alpha_2 = alpha_2;
   return pars;
}

/// sin(theta_W) and M_W from muon decay, as in the low-scale constraint,
/// with neutrino Yukawa couplings Yv = sqrt(2)/vu pmns diag(m_nu) rv,
/// which give the PMNS matrix pmns for diagonal Ye
std::pair<double, double>
calculate_weinberg_angle(UMSSM<Two_scale> model, const softsusy::QedQcd& qedqcd,
                         const Mat3& pmns, const Mat3& rv)
{
   const Eigen::Vector3d mv(1.0e-11, 1.5e-11, 5.0e-11);
   model.set_Yv(std::numbers::sqrt2 / model.get_vu() * pmns * mv.asDiagonal() *
                rv);
   model.calculate_DRbar_masses();

   softsusy::QedQcd qedqcd_mt = qedqcd;
   qedqcd_mt.to(qedqcd.displayPoleMt());

   UMSSM_weinberg_angle::Parameters parameters;
   parameters.fermi_constant = qedqcd.displayFermiConstant();
   parameters.mw_pole = qedqcd.displayPoleMW();
   parameters.mz_pole = qedqcd.displayPoleMZ();
   parameters.mt_pole = qedqcd.displayPoleMt();
   parameters.mh_pole = Electroweak_constants::MH;
   parameters.alpha_s = qedqcd_mt.displayAlpha(softsusy::ALPHAS);
   parameters.alpha_s_mz = qedqcd.displayAlphaSInput();

   UMSSM_weinberg_angle weinberg(&model, parameters);
   weinberg.set_number_of_loops(2);
   weinberg.set_precision_goal(1e-12);
   weinberg.set_number_of_iterations(100);

   return weinberg.calculate();
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_pmns_lepton_basis)
{
   const Mat3 one = Mat3::Identity();
   const CMat3 expected = make_pmns().cast<std::complex<double>>();
   const CMat3 pmns = calculate_slha_pmns(make_pmns(), one, one, one);

   BOOST_CHECK_LT(max_diff(pmns, expected), 1e-12);
}

BOOST_AUTO_TEST_CASE(test_pmns_rotated_basis)
{
   const CMat3 expected = make_pmns().cast<std::complex<double>>();

   // flip signs of the PMNS columns: these are not physical for Dirac
   // neutrinos, nor are the signs of the charged leptons
   const Mat3 pmns_input = make_pmns() * signs(-1., 1., -1.);

   const CMat3 pmns =
      calculate_slha_pmns(pmns_input, signs(1., -1., -1.), signs(-1., -1., 1.),
                          rotation(0.7, Eigen::Vector3d(1., 2., -0.5)));

   BOOST_CHECK_LT(max_diff(pmns, expected), 1e-12);
   BOOST_CHECK_LT(max_diff(pmns * pmns.adjoint(), CMat3::Identity()), 1e-12);
}

BOOST_AUTO_TEST_CASE(test_pmns_from_input)
{
   const double pi = std::numbers::pi;
   const auto model = solve(make_qedqcd(make_pmns_parameters(0., 0., 0.)));

   // the PMNS matrix of a real model has delta = 0 or pi
   const CMat3 pmns_0 = make_pmns_parameters(0., 0., 0.).get_complex_pmns();
   const CMat3 pmns_pi = make_pmns_parameters(pi, 0., 0.).get_complex_pmns();

   // input phases and the expected PMNS matrix of the output
   const struct {
      double delta, alpha_1, alpha_2;
      CMat3 expected;
   } cases[] = {
      {0., 0., 0., pmns_0},
      {pi, 0., 0., pmns_pi},
      // Majorana phases aren't physical for Dirac neutrinos
      {0., 0.4, -0.7, pmns_0},
      // delta is replaced by 0 or pi, with a warning
      {1.2, 0., 0., pmns_0},
      {2.5, 0.4, -0.7, pmns_pi},
      {-1.2, 0., 0., pmns_0},
   };

   for (const auto& c : cases) {
      BOOST_TEST_MESSAGE("delta = " << c.delta << ", alpha_1 = " << c.alpha_1
                                    << ", alpha_2 = " << c.alpha_2);
      const CMat3 pmns = calculate_slha_pmns_from_input(
         model, make_pmns_parameters(c.delta, c.alpha_1, c.alpha_2));
      BOOST_CHECK_LT(max_diff(pmns, c.expected), 1e-10);
   }
}

// SLHA[ZVL], SLHA[ZVR] and SLHA[ZEL] in the constraints of a model file are the
// mixing matrices of the super-PMNS basis of the current parameters
// (calculate_fermion_mixings_slha()), not of the last calculation of
// the DR-bar masses, which can be at another scale.
BOOST_AUTO_TEST_CASE(test_super_pmns_basis_of_current_parameters)
{
   const Mat3 one = Mat3::Identity();
   const Mat3 rl =
      signs(1., -1., -1.) * rotation(0.3, Eigen::Vector3d(0., 1., 1.));
   const Mat3 re = signs(-1., -1., 1.);
   const Mat3 rv = rotation(0.7, Eigen::Vector3d(1., 2., -0.5));

   // DR-bar masses of other Yukawa couplings (lepton basis, no mixing)
   auto model = make_model();
   set_lepton_yukawas(model, one, one, one, one);
   model.calculate_DRbar_masses();
   set_lepton_yukawas(model, make_pmns() * signs(-1., 1., -1.), rl, re, rv);

   const bool convert_masses_to_slha = false;
   UMSSM_slha slha(model, convert_masses_to_slha);
   slha.calculate_fermion_mixings_slha();

   const CMat3 expected = make_pmns().cast<std::complex<double>>();
   const CMat3 ZEL = slha.get_ZEL_slha();
   const CMat3 ZVL = slha.get_ZVL_slha();

   BOOST_CHECK_LT(max_diff(slha.get_pmns_matrix(), expected), 1e-12);
   BOOST_CHECK_LT(max_diff(ZEL * ZVL.adjoint(), expected), 1e-12);

   // ZVL diagonalizes the current neutrino mass matrix (M M^+, with
   // M = ZVL^T diag ZVR), and ZEL the current charged-lepton Yukawa
   // couplings (Ye^+ Ye, with Ye = ZER^T diag ZEL)
   const CMat3 Mv =
      (vu / std::numbers::sqrt2 * model.get_Yv()).cast<std::complex<double>>();
   const CMat3 mv2 = ZVL.conjugate() * Mv * Mv.adjoint() * ZVL.transpose();
   const CMat3 Ye = model.get_Ye().cast<std::complex<double>>();
   const CMat3 ye2 = ZEL * Ye.adjoint() * Ye * ZEL.adjoint();

   // ZVR has the phases of ZVL: ZVL^* M ZVR^+ = diag(m) with m >= 0
   const CMat3 ZVR = slha.get_ZVR_slha();
   const CMat3 mv = ZVL.conjugate() * Mv * ZVR.adjoint();
   const CMat3 mv_diag =
      mv.diagonal().real().cast<std::complex<double>>().asDiagonal();
   BOOST_CHECK_LT(max_diff(mv, mv_diag), 1e-12 * mv.cwiseAbs().maxCoeff());
   BOOST_CHECK_GE(mv.diagonal().real().minCoeff(), 0.);
   BOOST_CHECK_LT(max_diff(ZVR * ZVR.adjoint(), CMat3::Identity()), 1e-12);

   const CMat3 mv2_diag = mv2.diagonal().asDiagonal();
   const CMat3 ye2_diag = ye2.diagonal().asDiagonal();
   BOOST_CHECK_LT(max_diff(mv2, mv2_diag), 1e-12 * mv2.cwiseAbs().maxCoeff());
   BOOST_CHECK_LT(max_diff(ye2, ye2_diag), 1e-12 * ye2.cwiseAbs().maxCoeff());
}

// The BSM box, vertex and wave-function corrections of muon decay
// (delta_VB) are those of the neutrino flavour states: for negligible
// neutrino masses sin(theta_W) and M_W don't depend on the PMNS matrix or
// on the basis of the right-handed neutrinos.  Before the fix of bug 309
// they used one neutrino mass eigenstate per charged lepton, and the
// PMNS matrix changed sin(theta_W) by about 1e-5 at this point (tan(beta)
// = 10; more at large tan(beta)).
BOOST_AUTO_TEST_CASE(test_weinberg_angle_independent_of_pmns)
{
   const Mat3 one = Mat3::Identity();
   const auto qedqcd = make_qedqcd(make_pmns_parameters(0., 0., 0.));
   auto model = solve(qedqcd);
   model.run_to(qedqcd.displayPoleMZ());

   const auto [sw_0, mw_0] = calculate_weinberg_angle(model, qedqcd, one, one);

   const struct {
      Mat3 pmns, rv;
   } cases[] = {
      {make_pmns(), one},
      {make_pmns() * signs(-1., 1., -1.),
       rotation(0.7, Eigen::Vector3d(1., 2., -0.5))},
      {rotation(1.1, Eigen::Vector3d(0.3, -1., 2.)), one},
   };

   for (const auto& c : cases) {
      const auto [sw, mw] =
         calculate_weinberg_angle(model, qedqcd, c.pmns, c.rv);
      BOOST_CHECK_CLOSE_FRACTION(sw, sw_0, 1e-11);
      BOOST_CHECK_CLOSE_FRACTION(mw, mw_0, 1e-11);
   }
}
