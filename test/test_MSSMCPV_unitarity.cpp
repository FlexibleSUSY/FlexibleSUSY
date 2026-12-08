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
 * The s -> infinity scattering matrix with complex couplings: it must
 * be hermitian, and its eigenvalues must not change under an R rotation
 * of the phases (M_i, T_f -> exp(-i phi), mu -> exp(i phi)), which
 * changes the complex mixing matrices but not the physics.
 */

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_MSSMCPV_unitarity

#include <boost/test/unit_test.hpp>

#include "MSSMCPV_input_parameters.hpp"
#include "MSSMCPV_two_scale_spectrum_generator.hpp"
#include "MSSMCPV_unitarity.hpp"

#include "loop_libraries/loop_library.hpp"
#include "lowe.h"
#include "spectrum_generator_settings.hpp"

#include <Eigen/Eigenvalues>

#include <complex>
#include <numbers>

using namespace flexiblesusy;

namespace
{

MSSMCPV_input_parameters make_input(double phi)
{
   const std::complex<double> e = std::polar(1., phi);
   const std::complex<double> M1 = 300. * e, M2 = 400. * e, M3 = 2000. * e;
   const std::complex<double> A = 1500. * e;
   const double msf2 = 1500. * 1500.;

   MSSMCPV_input_parameters input;
   input.TanBeta = 10.;
   input.MSUSY = 1500.;
   input.ReM1Input = M1.real();
   input.ImM1Input = M1.imag();
   input.ReM2Input = M2.real();
   input.ImM2Input = M2.imag();
   input.ReM3Input = M3.real();
   input.ImM3Input = M3.imag();
   input.ReMuInput = 450.;
   input.ImMuInput = 0.;
   input.mA2Input = 1000. * 1000.;
   input.etaInput = 0.;
   input.mq2Input.setIdentity();
   input.mq2Input *= msf2;
   input.mu2Input = input.mq2Input;
   input.md2Input = input.mq2Input;
   input.ml2Input = input.mq2Input;
   input.me2Input = input.mq2Input;
   input.ReAuInput.setIdentity();
   input.ReAuInput *= A.real();
   input.ReAdInput = input.ReAuInput;
   input.ReAeInput = input.ReAuInput;
   input.ImAuInput.setIdentity();
   input.ImAuInput *= A.imag();
   input.ImAdInput = input.ImAuInput;
   input.ImAeInput = input.ImAuInput;

   return input;
}

template <class Model>
void rotate(Model& m, double phi)
{
   const std::complex<double> e = std::polar(1., phi);
   m.set_MassB(m.get_MassB() / e);
   m.set_MassWB(m.get_MassWB() / e);
   m.set_MassG(m.get_MassG() / e);
   m.set_TYu(m.get_TYu() / e);
   m.set_TYd(m.get_TYd() / e);
   m.set_TYe(m.get_TYe() / e);
   m.set_Mu(m.get_Mu() * e);
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_hermitian_and_rephasing_invariant)
{
   Loop_library::set(0);

   const double phi = std::numbers::pi / 3.;

   const softsusy::QedQcd qedqcd;
   Spectrum_generator_settings settings;
   settings.set(Spectrum_generator_settings::precision, 1e-5);
   settings.set(Spectrum_generator_settings::pole_mass_loop_order, 1);
   settings.set(Spectrum_generator_settings::ewsb_loop_order, 1);

   MSSMCPV_spectrum_generator<Two_scale> spectrum_generator;
   spectrum_generator.set_settings(settings);
   spectrum_generator.run(qedqcd, make_input(phi));

   BOOST_REQUIRE(!spectrum_generator.get_problems().have_problem());

   auto mA = spectrum_generator.get_model();
   auto mB = mA;
   rotate(mB, phi);
   mA.calculate_DRbar_masses();
   mB.calculate_DRbar_masses();

   const auto rA = MSSMCPV_unitarity::max_scattering_eigenvalue_infinite_s(mA);
   const auto rB = MSSMCPV_unitarity::max_scattering_eigenvalue_infinite_s(mB);

   const auto& m = rA.scatteringMatrix;

   // the test is only meaningful with complex elements
   BOOST_CHECK_GT(m.imag().norm(), 1e-6 * m.norm());
   BOOST_CHECK_SMALL((m - m.adjoint()).norm(), 1e-14 * m.norm());

   BOOST_TEST_MESSAGE("max |Re(eigenvalue)| = " << rA.maxAbsReEigenval
                                                << ", rotated "
                                                << rB.maxAbsReEigenval);
   BOOST_CHECK_CLOSE_FRACTION(rA.maxAbsReEigenval, rB.maxAbsReEigenval, 1e-10);

   // all eigenvalues, not only the largest one
   const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXcd> esA(rA.scatteringMatrix);
   const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXcd> esB(rB.scatteringMatrix);
   BOOST_CHECK_SMALL(
      (esA.eigenvalues() - esB.eigenvalues()).cwiseAbs().maxCoeff(),
      1e-10 * rA.maxAbsReEigenval);
}
