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

// The SLHA output writes the neutrino Yukawa couplings of UMSSM (and
// their trilinear couplings) in the super-PMNS basis, with the index of
// the lepton doublet in the basis of the charged-lepton mass
// eigenstates (as m_L^2) and the index of the right-handed (Dirac)
// neutrinos in the basis of the neutrino mass eigenstates, as the soft
// mass mvR2.  The output must not depend on the interaction basis of
// the leptons, and reading it back with UMSSM_slha_io::fill() must give
// the same masses and PMNS matrix.

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_UMSSM_slha_flavour_basis

#include <boost/test/unit_test.hpp>

#include "UMSSM_input_parameters.hpp"
#include "UMSSM_mass_eigenstates.hpp"
#include "UMSSM_model_slha.hpp"
#include "UMSSM_slha_io.hpp"
#include "UMSSM_two_scale_model.hpp"
#include "UMSSM_two_scale_spectrum_generator.hpp"
#include "lowe.h"
#include "pmns.hpp"
#include "slha_io.hpp"
#include "spectrum_generator_settings.hpp"

#include <Eigen/Core>
#include <Eigen/Geometry>

#include <cmath>
#include <numbers>
#include <sstream>

using namespace flexiblesusy;

namespace
{

using Mat3 = Eigen::Matrix<double, 3, 3>;

/// rotation by the angle a around the given axis
Mat3 rotation(double a, const Eigen::Vector3d& axis)
{
   return Eigen::AngleAxisd(a, axis.normalized()).toRotationMatrix();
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

/// solution of the spectrum generator with neutrino masses (normal
/// ordering) and PMNS mixing
UMSSM_mass_eigenstates solve()
{
   PMNS_parameters pars;
   pars.theta_12 = 0.5764;
   pars.theta_13 = 0.1472;
   pars.theta_23 = 0.7101;

   softsusy::QedQcd qedqcd;
   qedqcd.setNeutrinoPoleMass(1, 1.0e-11);
   qedqcd.setNeutrinoPoleMass(2, 1.5e-11);
   qedqcd.setNeutrinoPoleMass(3, 5.0e-11);
   qedqcd.setPMNS(pars);

   const Spectrum_generator_settings settings;
   UMSSM_spectrum_generator<Two_scale> spectrum_generator;
   spectrum_generator.set_settings(settings);
   spectrum_generator.run(qedqcd, make_input());

   BOOST_REQUIRE(!spectrum_generator.get_problems().have_problem());

   UMSSM_mass_eigenstates model = std::get<0>(spectrum_generator.get_models());

   // flavour mixing of the right-handed sneutrinos
   Mat3 mvR2;
   mvR2 << 1.2e8, 2.0e7, -1.0e7, 2.0e7, 0.9e8, 3.0e7, -1.0e7, 3.0e7, 1.5e8;
   model.set_mvR2(mvR2);
   model.calculate_DRbar_masses();

   return model;
}

/// the same model with the lepton doublets L -> rl L, the right-handed
/// charged leptons e -> re e and neutrinos vR -> rv vR rotated
UMSSM_mass_eigenstates rotate_leptons(UMSSM_mass_eigenstates model,
                                      const Mat3& rl, const Mat3& re,
                                      const Mat3& rv)
{
   // Ye_{ij} e_i L_j -> (re^T Ye rl)_{ij} e_i L_j,
   // Yv_{ij} L_i vR_j -> (rl^T Yv rv)_{ij} L_i vR_j
   model.set_Ye(re.transpose() * model.get_Ye() * rl);
   model.set_TYe(re.transpose() * model.get_TYe() * rl);
   model.set_Yv(rl.transpose() * model.get_Yv() * rv);
   model.set_TYv(rl.transpose() * model.get_TYv() * rv);
   model.set_ml2(rl.transpose() * model.get_ml2() * rl);
   model.set_me2(re.transpose() * model.get_me2() * re);
   model.set_mvR2(rv.transpose() * model.get_mvR2() * rv);
   model.calculate_DRbar_masses();
   return model;
}

/// writes the model in SLHA convention and reads it back
UMSSM_mass_eigenstates write_and_read(const UMSSM_slha& slha)
{
   SLHA_io::Modsel modsel;
   modsel.quark_flavour_violated = true;
   modsel.lepton_flavour_violated = true;

   UMSSM_slha_io slha_io;
   slha_io.set_modsel(modsel);
   // input parameters, as the U(1)' charges enter the masses
   slha_io.set_input(slha.get_input());
   slha_io.set_spectrum(slha);

   std::stringstream ss;
   slha_io.write_to_stream(ss);

   UMSSM_slha_io slha_io_read;
   slha_io_read.read_from_stream(ss);

   UMSSM_input_parameters input;
   slha_io_read.fill(input);

   UMSSM_mass_eigenstates model;
   model.set_input_parameters(input);
   slha_io_read.fill(model);
   // UMSSM writes g1, g2, g3 to block "gauge" and gp to block "GAUGE":
   // block names are case-insensitive, so g1, g2, g3 aren't read back
   // (separate bug)
   model.set_g1(slha.get_g1());
   model.set_g2(slha.get_g2());
   model.set_g3(slha.get_g3());
   model.calculate_DRbar_masses();

   return model;
}

/// largest absolute difference relative to the largest element of b
template <class A, class B>
double max_rel_diff(const A& a, const B& b)
{
   return (a - b).cwiseAbs().maxCoeff() / b.cwiseAbs().maxCoeff();
}

/// generic rotation of the lepton doublets
Mat3 rl() { return rotation(0.7, {1., 2., 3.}); }

/// generic rotation of the right-handed charged leptons
Mat3 re() { return rotation(-1.1, {3., -1., 2.}); }

/// generic rotation of the right-handed neutrinos
Mat3 rv() { return rotation(0.4, {-2., 1., 1.}); }

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_output_independent_of_lepton_basis)
{
   const auto model = solve();
   const auto rotated = rotate_leptons(model, rl(), re(), rv());

   const UMSSM_slha slha(model, false);
   const UMSSM_slha slha_rotated(rotated, false);

   // the same up to the signs of the fields
   BOOST_CHECK_LT(max_rel_diff(slha_rotated.get_Yv_slha().cwiseAbs(),
                               slha.get_Yv_slha().cwiseAbs()),
                  1e-10);
   BOOST_CHECK_LT(max_rel_diff(slha_rotated.get_TYv_slha().cwiseAbs(),
                               slha.get_TYv_slha().cwiseAbs()),
                  1e-10);
   BOOST_CHECK_LT(max_rel_diff(slha_rotated.get_mvR2_slha().cwiseAbs(),
                               slha.get_mvR2_slha().cwiseAbs()),
                  1e-10);
   BOOST_CHECK_LT(max_rel_diff(slha_rotated.get_pmns_matrix().cwiseAbs(),
                               slha.get_pmns_matrix().cwiseAbs()),
                  1e-10);

   // |Yv_slha(i,j)| = sqrt(2)/vu |U_PMNS(i,j)| m_nu(j)
   const Mat3 expected = std::numbers::sqrt2 / model.get_vu() *
                         slha.get_pmns_matrix().cwiseAbs() *
                         model.get_MFv().matrix().asDiagonal();
   BOOST_CHECK_LT(max_rel_diff(slha.get_Yv_slha().cwiseAbs(), expected), 1e-10);
}

BOOST_AUTO_TEST_CASE(test_fill_restores_lepton_sector)
{
   const auto rotated = rotate_leptons(solve(), rl(), re(), rv());
   const UMSSM_slha slha(rotated, false);

   const auto read = write_and_read(slha);

   // the output has 9 significant digits
   const double eps = 1e-7;

   BOOST_CHECK_LT(max_rel_diff(read.get_MFv(), rotated.get_MFv()), eps);
   BOOST_CHECK_LT(max_rel_diff(read.get_MFe(), rotated.get_MFe()), eps);
   BOOST_CHECK_LT(max_rel_diff(read.get_MSv(), rotated.get_MSv()), eps);
   BOOST_CHECK_LT(max_rel_diff(read.get_MSe(), rotated.get_MSe()), eps);

   const UMSSM_slha slha_read(read, false);

   BOOST_CHECK_LT(
      max_rel_diff(slha_read.get_pmns_matrix(), slha.get_pmns_matrix()), eps);
   BOOST_CHECK_LT(max_rel_diff(slha_read.get_Yv_slha(), slha.get_Yv_slha()),
                  eps);
   BOOST_CHECK_LT(max_rel_diff(slha_read.get_TYv_slha(), slha.get_TYv_slha()),
                  eps);
   BOOST_CHECK_LT(max_rel_diff(slha_read.get_mvR2_slha(), slha.get_mvR2_slha()),
                  eps);
}
