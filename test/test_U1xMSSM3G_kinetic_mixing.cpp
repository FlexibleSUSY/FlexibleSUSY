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

// Checks the normalization of the off-diagonal gauge couplings of
// U(1) kinetic mixing (g1X, gX1) with the one-loop identity between
// the RGEs and the self-energies: the scale dependence of a tree-level
// mass through the one-loop RG running cancels the explicit scale
// dependence of its one-loop self-energy,
//
//    d m / d ln Q |RGE = - d (pole shift) / d ln Q |explicit .
//
// SARAH's RGEs normalize g1X like g1 (factor sqrt(3/5)); vertices and
// mass matrices without this factor break the identity by 1e-3 - 0.15
// for the fermions, W, Z and Z' at g1X = -0.1.

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_U1xMSSM3G_kinetic_mixing

#include <boost/test/unit_test.hpp>

#include "U1xMSSM3G_input_parameters.hpp"
#include "U1xMSSM3G_mass_eigenstates.hpp"
#include "U1xMSSM3G_slha_io.hpp"
#include "U1xMSSM3G_two_scale_spectrum_generator.hpp"
#include "linalg2.hpp"
#include "loop_libraries/loop_library.hpp"
#include "lowe.h"
#include "physical_input.hpp"
#include "spectrum_generator_settings.hpp"
#include "wrappers.hpp"

#include <Eigen/Core>
#include <cmath>
#include <complex>

using namespace flexiblesusy;

namespace
{

using U1x_model = U1xMSSM3G_mass_eigenstates;
using C = std::complex<double>;

constexpr double h = 1e-3; // step in t = ln Q

// parameters moved along the 1-loop RG flow by dt, scale unchanged
U1x_model rg_shift(const U1x_model& m0, double dt)
{
   U1x_model m(m0);
   m.set(m0.get() + dt * m0.calc_beta(1).get());
   return m;
}

// only the renormalization scale changed, parameters unchanged
U1x_model scale_shift(const U1x_model& m0, double dt)
{
   U1x_model m(m0);
   m.set_scale(m0.get_scale() * std::exp(dt));
   return m;
}

U1x_model make_model()
{
   U1xMSSM3G_slha_io slha_io;
   slha_io.read_from_file("test/data/U1xMSSM3G/kinetic_mixing.in.spc");

   Spectrum_generator_settings settings;
   softsusy::QedQcd qedqcd;
   U1xMSSM3G_input_parameters input;
   Physical_input physical_input;
   slha_io.fill(settings);
   slha_io.fill(qedqcd);
   slha_io.fill(input);
   slha_io.fill(physical_input);
   settings.set(Spectrum_generator_settings::calculate_observables, 0);
   Loop_library::set(0);

   U1xMSSM3G_spectrum_generator<Two_scale> spectrum_generator;
   spectrum_generator.set_settings(settings);
   spectrum_generator.run(qedqcd, input);
   BOOST_REQUIRE(!spectrum_generator.get_problems().have_problem());

   U1x_model model = std::get<0>(spectrum_generator.get_models_slha());
   BOOST_REQUIRE(std::abs(model.get_g1X()) > 0.05);

   // tree-level EWSB, so that the tree-level potential is at its minimum
   model.set_ewsb_loop_order(0);
   BOOST_REQUIRE(model.solve_ewsb() == 0);
   model.calculate_DRbar_masses();

   return model;
}

/// checks the identity for a vector boson with a mass from a mixed
/// mass matrix: d m^2/dt = d Re Sigma(m)/dt
template <class Mass, class SelfEnergy>
void check_vector(const U1x_model& m0, Mass mass, SelfEnergy self_energy)
{
   const auto mass2 = [&](U1x_model m) {
      m.calculate_DRbar_masses();
      return Sqr(mass(m));
   };
   const double p = mass(m0);
   const double rge =
      (mass2(rg_shift(m0, h)) - mass2(rg_shift(m0, -h))) / (2 * h);
   const double se = std::real(self_energy(scale_shift(m0, h), p) -
                               self_energy(scale_shift(m0, -h), p)) /
                     (2 * h);
   BOOST_TEST_MESSAGE("m = " << p << ", RGE: " << rge << ", SE: " << se);
   BOOST_CHECK_CLOSE_FRACTION(rge, se, 1e-5);
}

/// checks the identity for the three lightest (SM) states of a Dirac
/// fermion: d m_i/dt = -d delta_ii/dt with the pole shift
/// delta = -(Sigma_R^* M + M Sigma_L^* + Sigma_1^*) of calculate_M*_pole()
template <int N, class MassMatrix, class SelfEnergies>
void check_dirac_fermion(const U1x_model& m0, MassMatrix mass_matrix,
                         SelfEnergies self_energies)
{
   using Mat = Eigen::Matrix<C, N, N>;
   const Mat M0 = mass_matrix(m0).template cast<C>();
   Eigen::Array<double, N, 1> s;
   Mat U, V;
   fs_svd(M0, s, U, V);
   U = U.conjugate().eval();
   V = V.adjoint().eval();

   const Mat dM = (mass_matrix(rg_shift(m0, h)).template cast<C>() -
                   mass_matrix(rg_shift(m0, -h)).template cast<C>()) /
                  (2 * h);
   const Mat A = U * dM * V;

   const U1x_model sp = scale_shift(m0, h);
   const U1x_model sm = scale_shift(m0, -h);

   const auto delta = [&](const U1x_model& m, double p) -> Mat {
      Mat S1, SL, SR;
      self_energies(m, p, S1, SL, SR);
      return -(SR.conjugate() * M0) - M0 * SL.conjugate() - S1.conjugate();
   };

   for (int i = 0; i < 3; i++) {
      const double p = std::abs(s(i));
      const Mat B = -(U * ((delta(sp, p) - delta(sm, p)) / (2 * h)) * V);
      const double rge = std::real(A(i, i));
      const double se = std::real(B(i, i));
      BOOST_TEST_MESSAGE("m(" << i << ") = " << p << ", RGE: " << rge
                              << ", SE: " << se);
      BOOST_CHECK_CLOSE_FRACTION(rge, se, 1e-5);
   }
}

#define SELF_ENERGIES(F)                                                       \
   [](const U1x_model& m, double p, auto& S1, auto& SL, auto& SR) {            \
      S1 = m.self_energy_##F##_1loop_1(p).template cast<C>();                  \
      SL = m.self_energy_##F##_1loop_PL(p).template cast<C>();                 \
      SR = m.self_energy_##F##_1loop_PR(p).template cast<C>();                 \
   }

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_rge_self_energy_identity)
{
   const U1x_model model = make_model();

   BOOST_TEST_MESSAGE("W");
   check_vector(
      model, [](const U1x_model& m) { return m.get_MVWm(); },
      [](const U1x_model& m, double p) { return m.self_energy_VWm_1loop(p); });
   BOOST_TEST_MESSAGE("Z");
   check_vector(
      model, [](const U1x_model& m) { return m.get_MVZ(); },
      [](const U1x_model& m, double p) { return m.self_energy_VZ_1loop(p); });
   BOOST_TEST_MESSAGE("Z'");
   check_vector(
      model, [](const U1x_model& m) { return m.get_MVZp(); },
      [](const U1x_model& m, double p) { return m.self_energy_VZp_1loop(p); });

   BOOST_TEST_MESSAGE("Fe");
   check_dirac_fermion<6>(
      model, [](const U1x_model& m) { return m.get_mass_matrix_Fe(); },
      SELF_ENERGIES(Fe));
   BOOST_TEST_MESSAGE("Fd");
   check_dirac_fermion<3>(
      model, [](const U1x_model& m) { return m.get_mass_matrix_Fd(); },
      SELF_ENERGIES(Fd));
   BOOST_TEST_MESSAGE("Fu");
   check_dirac_fermion<6>(
      model, [](const U1x_model& m) { return m.get_mass_matrix_Fu(); },
      SELF_ENERGIES(Fu));
}
