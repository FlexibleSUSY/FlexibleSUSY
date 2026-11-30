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
#define BOOST_TEST_MODULE test_CMSSMCKM_super_ckm_input

#include <boost/test/unit_test.hpp>

#include "test_CMSSMCKM.hpp"

#include "CMSSMCKM_slha_io.hpp"
#include "CMSSMCKM_two_scale_spectrum_generator.hpp"
#include "ckm.hpp"
#include "lowe.h"
#include "two_scale_solver.hpp"

#include <complex>
#include <sstream>

using namespace flexiblesusy;

namespace
{

// CMSSM-like point with off-diagonal squark soft-breaking parameters at
// the GUT scale, given in the super-CKM basis (SLHA2)
char const* const slha_input = R"(
Block MODSEL                 # Select model
    6   1                    # flavour violation
Block FlexibleSUSY
    0   1.000000000e-04      # precision goal
    1   0                    # max. iterations (0 = automatic)
    2   0                    # algorithm (0 = all, 1 = two_scale, 2 = semi_analytic)
    3   0                    # calculate SM pole masses
    4   2                    # pole mass loop order
    5   2                    # EWSB loop order
    6   3                    # beta-functions loop order
    7   2                    # threshold corrections loop order
    8   1                    # Higgs 2-loop corrections O(alpha_t alpha_s)
    9   1                    # Higgs 2-loop corrections O(alpha_b alpha_s)
   10   1                    # Higgs 2-loop corrections O((alpha_t + alpha_b)^2)
   11   1                    # Higgs 2-loop corrections O(alpha_tau^2)
   12   0                    # force output
   13   1                    # Top pole mass QCD corrections (0 = 1L, 1 = 2L, 2 = 3L)
   14   1.000000000e-11      # beta-function zero threshold
   15   1                    # calculate all observables
   16   0                    # force positive majorana masses
   17   0                    # pole mass renormalization scale (0 = SUSY scale)
   18   0                    # pole mass renormalization scale in the EFT (0 = min(SUSY scale, Mt))
   19   0                    # EFT matching scale (0 = SUSY scale)
   20   2                    # EFT loop order for upwards matching
   21   1                    # EFT loop order for downwards matching
   22   0                    # EFT index of SM-like Higgs in the BSM model
   23   1                    # calculate BSM pole masses
   24   123111321            # individual threshold correction loop orders
   25   0                    # ren. scheme for Higgs 3L corrections (0 = DR, 1 = MDR)
   26   1                    # Higgs 3-loop corrections O(alpha_t alpha_s^2)
   27   1                    # Higgs 3-loop corrections O(alpha_b alpha_s^2)
   28   1                    # Higgs 3-loop corrections O(alpha_t^2 alpha_s)
   29   1                    # Higgs 3-loop corrections O(alpha_t^3)
   30   1                    # Higgs 4-loop corrections O(alpha_t alpha_s^3)
Block SMINPUTS               # Standard Model inputs
    1   1.279340000e+02      # alpha^(-1) SM MSbar(MZ)
    2   1.166378700e-05      # G_Fermi
    3   1.176000000e-01      # alpha_s(MZ) SM MSbar
    4   9.118760000e+01      # MZ(pole)
    5   4.200000000e+00      # mb(mb) SM MSbar
    6   1.733000000e+02      # mtop(pole)
    7   1.777000000e+00      # mtau(pole)
    8   0.000000000e+00      # mnu3(pole)
   11   5.109989020e-04      # melectron(pole)
   12   0.000000000e+00      # mnu1(pole)
   13   1.056583570e-01      # mmuon(pole)
   14   0.000000000e+00      # mnu2(pole)
   21   4.750000000e-03      # md(2 GeV) MS-bar
   22   2.400000000e-03      # mu(2 GeV) MS-bar
   23   1.040000000e-01      # ms(2 GeV) MS-bar
   24   1.270000000e+00      # mc(mc) MS-bar
Block VCKMIN                 # CKM matrix input (Wolfenstein parameters)
    1   2.272000000e-01      # lambda(MZ) SM DR-bar
    2   8.180000000e-01      # A(MZ) SM DR-bar
    3   2.210000000e-01      # rhobar(MZ) SM DR-bar
    4   3.400000000e-01      # etabar(MZ) SM DR-bar
Block MINPAR                 # Input parameters
    3   10.                  # TanBeta
    4   1                    # SignMu
Block EXTPAR
   21   15625                # mHd2
   22   15625                # mHu2
Block TEIN
    1   1   0                # T[Ye][1,1]
    2   2   0                # T[Ye][2,2]
    3   3   0                # T[Ye][3,3]
Block TDIN
    1   1   0                # T[Yd][1,1]
    2   2   0                # T[Yd][2,2]
    3   3   0                # T[Yd][3,3]
  2  3     20.0
  3  2     20.0
Block TUIN
    1   1   0                # T[Yu][1,1]
    2   2   0                # T[Yu][2,2]
  1  2     20.0
  2  1     20.0
  3  3     -300.0
Block MSQ2IN
  1  1     15625.0          # mq2(1,1)
  1  3     0.00000000E+00   # mq2(1,3)
  2  2     15625.0          # mq2(2,2)
  3  1     0.00000000E+00   # mq2(3,1)
  3  3     15625.0          # mq2(3,3)
  2  3     2000.0
  3  2     2000.0
  1  2     1000.0
  2  1     1000.0
Block MSE2IN
  1  1     15625.0          # me2(1,1)
  1  2     0.00000000E+00   # me2(1,2)
  1  3     0.00000000E+00   # me2(1,3)
  2  1     0.00000000E+00   # me2(2,1)
  2  2     15625.0          # me2(2,2)
  2  3     0.00000000E+00   # me2(2,3)
  3  1     0.00000000E+00   # me2(3,1)
  3  2     0.00000000E+00   # me2(3,2)
  3  3     15625.0          # me2(3,3)
Block MSL2IN
  1  1     15625.0          # ml2(1,1)
  1  2     0.00000000E+00   # ml2(1,2)
  1  3     0.00000000E+00   # ml2(1,3)
  2  1     0.00000000E+00   # ml2(2,1)
  2  2     15625.0          # ml2(2,2)
  2  3     0.00000000E+00   # ml2(2,3)
  3  1     0.00000000E+00   # ml2(3,1)
  3  2     0.00000000E+00   # ml2(3,2)
  3  3     15625.0          # ml2(3,3)
Block MSU2IN
  1  1     15625.0          # mu2(1,1)
  1  3     0.00000000E+00   # mu2(1,3)
  2  2     15625.0          # mu2(2,2)
  2  3     0.00000000E+00   # mu2(2,3)
  3  1     0.00000000E+00   # mu2(3,1)
  3  2     0.00000000E+00   # mu2(3,2)
  3  3     15625.0          # mu2(3,3)
  1  2     1000.0
  2  1     1000.0
Block MSD2IN
  1  1     15625.0          # md2(1,1)
  1  2     0.00000000E+00   # md2(1,2)
  1  3     0.00000000E+00   # md2(1,3)
  2  1     0.00000000E+00   # md2(2,1)
  2  2     15625.0          # md2(2,2)
  3  1     0.00000000E+00   # md2(3,1)
  3  3     15625.0          # md2(3,3)
  2  3     2000.0
  3  2     2000.0
Block MSOFTIN
     1     500.0   # MassB
     2     500.0   # MassWB
     3     500.0   # MassG
)";

using CM = Eigen::Matrix<std::complex<double>, 3, 3>;

struct Result {
   CMSSMCKM_slha model;
   double high_scale;
};

Result run(double precision)
{
   std::stringstream istr(slha_input);

   CMSSMCKM_slha_io slha_io;
   slha_io.read_from_stream(istr);

   softsusy::QedQcd qedqcd;
   CMSSMCKM_input_parameters input;
   Spectrum_generator_settings settings;

   slha_io.fill(settings);
   slha_io.fill(qedqcd);
   slha_io.fill(input);

   settings.set(Spectrum_generator_settings::precision, precision);
   settings.set(Spectrum_generator_settings::calculate_sm_masses, 0);
   settings.set(Spectrum_generator_settings::calculate_bsm_masses, 0);

   CMSSMCKM_spectrum_generator<Two_scale> spectrum_generator;
   spectrum_generator.set_settings(settings);
   spectrum_generator.run(qedqcd, input);

   BOOST_REQUIRE(!spectrum_generator.get_problems().have_problem());

   return {
      .model = std::get<0>(spectrum_generator.get_models_slha()),
      .high_scale = spectrum_generator.get_high_scale(),
   };
}

/// largest element of |a - b|, relative to the largest element of |b|
double max_rel_diff(const CM& a, const CM& b)
{
   return (a - b).cwiseAbs().maxCoeff() / b.cwiseAbs().maxCoeff();
}

} // anonymous namespace

/*
 * The soft-breaking parameters given in the super-CKM basis are rotated
 * to the model basis with the super-CKM rotations (SuperCKM[...]).  With
 * the model's own mixing matrices, whose phases are arbitrary, each run
 * gave a different physical point (the low-scale mq2(2,3) changed by up
 * to 30% with the precision goal).
 */
BOOST_AUTO_TEST_CASE(test_precision_goal_independence)
{
   const auto r1 = run(1e-4);
   const auto r2 = run(1e-5);

   BOOST_CHECK_LT(max_rel_diff(r1.model.get_mq2(), r2.model.get_mq2()), 1e-3);
   BOOST_CHECK_LT(max_rel_diff(r1.model.get_md2(), r2.model.get_md2()), 1e-3);
   BOOST_CHECK_LT(max_rel_diff(r1.model.get_mu2(), r2.model.get_mu2()), 1e-3);
   BOOST_CHECK_LT(max_rel_diff(r1.model.get_TYd(), r2.model.get_TYd()), 1e-3);
   BOOST_CHECK_LT(max_rel_diff(r1.model.get_TYu(), r2.model.get_TYu()), 1e-3);
}

/*
 * Round trip: the model run back to the input scale and converted to the
 * SLHA convention, as in the SLHA output, gives back the input.
 */
BOOST_AUTO_TEST_CASE(test_round_trip)
{
   // the remaining difference is the convergence of the iteration
   // (mostly the diagonal, through the high scale): 3e-5 with 1e-6
   const auto r = run(1e-6);
   std::stringstream istr(slha_input);
   CMSSMCKM_slha_io slha_io;
   slha_io.read_from_stream(istr);
   CMSSMCKM_input_parameters input;
   slha_io.fill(input);

   auto model = r.model;
   model.run_to(r.high_scale);

   CM ZUL, ZDL, ZUR, ZDR;
   CKM_parameters::calculate_super_ckm_rotations(model.get_Yu(), model.get_Yd(),
                                                 ZUL, ZDL, ZUR, ZDR);

   const CM mq2_slha = ZDL * model.get_mq2() * ZDL.adjoint();
   const CM md2_slha = ZDR.conjugate() * model.get_md2() * ZDR.transpose();
   const CM mu2_slha = ZUR.conjugate() * model.get_mu2() * ZUR.transpose();
   const CM TYd_slha = ZDR.conjugate() * model.get_TYd() * ZDL.adjoint();
   const CM TYu_slha = ZUR.conjugate() * model.get_TYu() * ZUL.adjoint();

   BOOST_CHECK_LT(
      max_rel_diff(mq2_slha, input.mq2Input.cast<std::complex<double>>()),
      1e-4);
   BOOST_CHECK_LT(
      max_rel_diff(md2_slha, input.md2Input.cast<std::complex<double>>()),
      1e-4);
   BOOST_CHECK_LT(
      max_rel_diff(mu2_slha, input.mu2Input.cast<std::complex<double>>()),
      1e-4);
   BOOST_CHECK_LT(
      max_rel_diff(TYd_slha, input.TYdInput.cast<std::complex<double>>()),
      1e-4);
   BOOST_CHECK_LT(
      max_rel_diff(TYu_slha, input.TYuInput.cast<std::complex<double>>()),
      1e-4);
}
