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
#define BOOST_TEST_MODULE test_S3_d_l_to_d_l_coefficients

#include <boost/test/unit_test.hpp>

#include "S3_slha_io.hpp"
#include "S3_two_scale_spectrum_generator.hpp"
#include "observables/S3_d_l_to_d_l_coefficients.hpp"
#include "observables/S3_delta_f2.hpp"

#include "loop_libraries/loop_library.hpp"
#include "lowe.h"
#include "physical_input.hpp"
#include "spectrum_generator_settings.hpp"
#include "wcxf.hpp"

#include <cmath>
#include <complex>
#include <sstream>

using namespace flexiblesusy;

namespace
{

// default input of S3 (m_S3 = 1 TeV) with couplings of the leptoquark to
// s tau, b tau, b mu and d tau
char const* const slha_input = R"(
Block MODSEL                 # Select model
    6   1                    # flavour violation
Block FlexibleSUSY
    0   1.000000000e-04      # precision goal
    1   0                    # max. iterations (0 = automatic)
    2   0                    # algorithm (0 = all, 1 = two_scale, 2 = semi_analytic)
    3   0                    # calculate SM pole masses
    4   1                    # pole mass loop order
    5   1                    # EWSB loop order
    6   2                    # beta-functions loop order
    7   1                    # threshold corrections loop order
   15   0                    # calculate all observables
   31   1                    # loop library (1 = Collier)
Block SMINPUTS               # Standard Model inputs
    1   1.279340000e+02      # alpha^(-1) SM MSbar(MZ)
    2   1.166378700e-05      # G_Fermi
    3   1.176000000e-01      # alpha_s(MZ) SM MSbar
    4   9.118760000e+01      # MZ(pole)
    5   4.200000000e+00      # mb(mb) SM MSbar
    6   1.733000000e+02      # mtop(pole)
    7   1.777000000e+00      # mtau(pole)
Block VCKMIN                 # CKM matrix input (Wolfenstein parameters)
    1   2.272000000e-01      # lambda(MZ) SM DR-bar
    2   8.180000000e-01      # A(MZ) SM DR-bar
    3   2.210000000e-01      # rhobar(MZ) SM DR-bar
    4   3.400000000e-01      # etabar(MZ) SM DR-bar
Block MINPAR
   1   0.192   # LambdaIN
Block EXTPAR
   0   1000    # Qin
   1   173     # QEWSB
   2   1e+6    # mS3Input
   3   0.1     # lambdaS3Input
   4   0.1     # lambdaHS3Input
Block YS3LIN
   1   1   0     # YS3LInput(1,1)
   1   2   0     # YS3LInput(1,2)
   1   3   0.01  # YS3LInput(1,3)
   2   1   0     # YS3LInput(2,1)
   2   2   0     # YS3LInput(2,2)
   2   3   0.1   # YS3LInput(2,3)
   3   1   0     # YS3LInput(3,1)
   3   2   0.1   # YS3LInput(3,2)
   3   3   0.1   # YS3LInput(3,3)
)";

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_tree_level_leptoquark)
{
   std::stringstream istr(slha_input);

   S3_slha_io slha_io;
   slha_io.read_from_stream(istr);

   softsusy::QedQcd qedqcd;
   S3_input_parameters input;
   Spectrum_generator_settings settings;

   slha_io.fill(settings);
   slha_io.fill(qedqcd);
   slha_io.fill(input);

   settings.set(Spectrum_generator_settings::calculate_observables, 0);
   Loop_library::set(1);

   S3_spectrum_generator<Two_scale> spectrum_generator;
   spectrum_generator.set_settings(settings);
   spectrum_generator.run(qedqcd, input);

   BOOST_REQUIRE(!spectrum_generator.get_problems().have_problem());

   const auto& model = spectrum_generator.get_model();

   wcxf::Coefficients wet;

   // b -> s tau tau and b -> s nu_tau nu_tau at tree level (S3 exchange)
   // plus one loop
   const auto tautau = S3_d_l_to_d_l_coefficients::
      calculate_FdFe_FdFe_ListVectorsScalarsBoxes_List01(
         2, 1, 2, 2, model, qedqcd, Physical_input(), &wet);
   const auto nunu = S3_d_l_to_d_l_coefficients::
      calculate_FdFv_FdFv_ListVectorsScalarsBoxes_List01(
         2, 1, 2, 2, model, qedqcd, Physical_input(), &wet);

   const auto C9 = tautau[5];
   const auto C10 = tautau[7];
   const auto CL = nunu[11];

   BOOST_CHECK_GT(std::abs(C9), 1e-2);

   // The leptoquark couples to left-handed quarks and leptons only: at tree
   // level C9 = -C10, no primed or scalar coefficients, and C_L = C9/2 (the
   // S3 triplet gives C_lq^(1) = 3 C_lq^(3), so that d d nu nu ~ C^(1) -
   // C^(3) is half of d d l l ~ C^(1) + C^(3); with (1 - gamma_5) = 2 P_L
   // in the operator of C_L and gamma_mu = P_L + P_R in that of C9). The
   // one-loop parts are of relative order g^2/(16 Pi^2).
   BOOST_CHECK_CLOSE(C10.real(), -C9.real(), 1.);
   BOOST_CHECK_CLOSE(CL.real(), 0.5 * C9.real(), 1.);
   BOOST_CHECK_SMALL(std::abs(tautau[6]), 1e-2 * std::abs(C9)); // C9'
   BOOST_CHECK_SMALL(std::abs(tautau[9]), 1e-2 * std::abs(C9)); // CS

   // b -> s mu tau at tree level: y(b mu) y(s tau) is non-zero, y(b tau)
   // y(s mu) is zero, so one of the two lepton orderings vanishes
   const auto taumu = S3_d_l_to_d_l_coefficients::
      calculate_FdFe_FdFe_ListVectorsScalarsBoxes_List01(
         2, 1, 2, 1, model, qedqcd, Physical_input(), &wet);
   const auto mutau = S3_d_l_to_d_l_coefficients::
      calculate_FdFe_FdFe_ListVectorsScalarsBoxes_List01(
         2, 1, 1, 2, model, qedqcd, Physical_input(), &wet);
   const auto& lfv = std::abs(taumu[5]) > std::abs(mutau[5]) ? taumu : mutau;
   const auto& other = std::abs(taumu[5]) > std::abs(mutau[5]) ? mutau : taumu;
   BOOST_CHECK_GT(std::abs(lfv[5]), 1e-3);
   BOOST_CHECK_CLOSE(lfv[7].real(), -lfv[5].real(), 1.);
   BOOST_CHECK_SMALL(std::abs(other[5]), 1e-2 * std::abs(lfv[5]));
}

BOOST_AUTO_TEST_CASE(test_leptoquark_boxes_meson_mixing)
{
   std::stringstream istr(slha_input);

   S3_slha_io slha_io;
   slha_io.read_from_stream(istr);

   softsusy::QedQcd qedqcd;
   S3_input_parameters input;
   Spectrum_generator_settings settings;

   slha_io.fill(settings);
   slha_io.fill(qedqcd);
   slha_io.fill(input);

   settings.set(Spectrum_generator_settings::calculate_observables, 0);
   Loop_library::set(1);

   S3_spectrum_generator<Two_scale> spectrum_generator;
   spectrum_generator.set_settings(settings);
   spectrum_generator.run(qedqcd, input);

   BOOST_REQUIRE(!spectrum_generator.get_problems().have_problem());

   const auto& model = spectrum_generator.get_model();

   wcxf::Coefficients wet;

   // B_s mixing (b -> s) from the boxes with two leptoquarks and two
   // leptons, whose Dirac chains contain charge-conjugation matrices (the
   // leptoquark couples q l): with massless leptons
   //    C_VLL = -(sum_j Y_bj Y_sj^*)^2/(128 Pi^2) (4/m_phi43^2 + 1/m_phi13^2)
   // (charged leptons with phi43, whose coupling is sqrt(2) times that of
   // the neutrinos with phi13; 5/(128 Pi^2 m^2) for degenerate masses)
   const auto res =
      S3_delta_f2::calculate_Fd_DeltaF2_ListVectorsScalarsBoxes_List01(
         2, 1, model, qedqcd, Physical_input(), &wet);

   std::complex<double> lambda = 0.;
   for (int j = 0; j < 3; j++) {
      lambda += model.get_YS3L(2, j) * std::conj(model.get_YS3L(1, j));
   }
   const double expected =
      std::norm(lambda) / (128. * Sqr(Pi)) *
      (4. / Sqr(model.get_Mphi43()) + 1. / Sqr(model.get_Mphi13()));

   BOOST_CHECK_GT(expected, 0.);
   BOOST_CHECK_CLOSE(std::abs(res[0]), expected, 1.);
   BOOST_CHECK_LT(res[0].real(), 0.);
   // only left-handed currents
   for (int i = 1; i < 8; i++) {
      BOOST_CHECK_SMALL(std::abs(res[i]), 1e-3 * std::abs(res[0]));
   }
}
