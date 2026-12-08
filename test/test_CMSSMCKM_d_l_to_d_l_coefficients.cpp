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
#define BOOST_TEST_MODULE test_CMSSMCKM_d_l_to_d_l_coefficients

#include <boost/test/unit_test.hpp>

#include "CMSSMCKM_FFV_form_factors.hpp"
#include "CMSSMCKM_b_to_s_gamma.hpp"
#include "CMSSMCKM_slha_io.hpp"
#include "observables/CMSSMCKM_d_l_to_d_l_coefficients.hpp"
#include "observables/CMSSMCKM_br_l_to_l_p.hpp"
#include "observables/CMSSMCKM_br_p_to_l_nu.hpp"
#include "observables/CMSSMCKM_delta_f2.hpp"
#include "test_CMSSMCKM.hpp"

#include "json.hpp"
#include "loop_libraries/loop_library.hpp"
#include "lowe.h"
#include "physical_input.hpp"
#include "wcxf.hpp"
#include "wrappers.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <fstream>
#include <sstream>
#include <string>

using namespace flexiblesusy;

namespace
{

// CMSSM-like point with m0 = 500 GeV, m1/2 = 1 TeV, A0 = 0, tan(beta) = 40,
// mu > 0, where the Higgs penguins enhance BR(B_s -> mu mu)
char const* const slha_input = R"(
Block MODSEL                 # Select model
    6   1                    # flavour violation
#   12    1000                # DRbar parameter output scale (GeV)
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
   13   1                    # Top pole mass QCD corrections (0 = 1L, 1 = 2L, 2 = 3L, 3 = 4L)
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
   31   1                    # loop library (0 = softsusy)
   32   2                    # loop level to calculate AMM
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
# Block UPMNSIN                # PMNS matrix input
#     1   5.837630000e-01      # theta_12
#     2   7.695840000e-01      # theta_23
#     3   1.549480000e-01      # theta_13
#     4   0.000000000e+00      # delta
#     5   0.000000000e+00      # alpha_1
#     6   0.000000000e+00      # alpha_2
Block MINPAR                 # Input parameters
    3   40                  # TanBeta
    4   1                    # SignMu
Block EXTPAR
   21   2.500000e+05                # mHd2
   22   2.500000e+05                # mHu2
Block TEIN
    1   1   0                # T[Ye][1,1]
    2   2   0                # T[Ye][2,2]
    3   3   0                # T[Ye][3,3]
Block TDIN
    1   1   0                # T[Yd][1,1]
    2   2   0                # T[Yd][2,2]
    3   3   0                # T[Yd][3,3]
Block TUIN
    1   1   0                # T[Yu][1,1]
    2   2   0                # T[Yu][2,2]
    3   3   0                # T[Yu][3,3]
Block MSQ2IN
  1  1     2.500000e+05          # mq2(1,1)
  1  2     0.00000000E+00   # mq2(1,2)
  1  3     0.00000000E+00   # mq2(1,3)
  2  1     0.00000000E+00   # mq2(2,1)
  2  2     2.500000e+05          # mq2(2,2)
  2  3     0.00000000E+00   # mq2(2,3)
  3  1     0.00000000E+00   # mq2(3,1)
  3  2     0.00000000E+00   # mq2(3,2)
  3  3     2.500000e+05          # mq2(3,3)
Block MSE2IN
  1  1     2.500000e+05          # me2(1,1)
  1  2     0.00000000E+00   # me2(1,2)
  1  3     0.00000000E+00   # me2(1,3)
  2  1     0.00000000E+00   # me2(2,1)
  2  2     2.500000e+05          # me2(2,2)
  2  3     0.00000000E+00   # me2(2,3)
  3  1     0.00000000E+00   # me2(3,1)
  3  2     0.00000000E+00   # me2(3,2)
  3  3     2.500000e+05          # me2(3,3)
Block MSL2IN
  1  1     2.500000e+05          # ml2(1,1)
  1  2     0.00000000E+00   # ml2(1,2)
  1  3     0.00000000E+00   # ml2(1,3)
  2  1     0.00000000E+00   # ml2(2,1)
  2  2     2.500000e+05          # ml2(2,2)
  2  3     0.00000000E+00   # ml2(2,3)
  3  1     0.00000000E+00   # ml2(3,1)
  3  2     0.00000000E+00   # ml2(3,2)
  3  3     2.500000e+05          # ml2(3,3)
Block MSU2IN
  1  1     2.500000e+05          # mu2(1,1)
  1  2     0.00000000E+00   # mu2(1,2)
  1  3     0.00000000E+00   # mu2(1,3)
  2  1     0.00000000E+00   # mu2(2,1)
  2  2     2.500000e+05          # mu2(2,2)
  2  3     0.00000000E+00   # mu2(2,3)
  3  1     0.00000000E+00   # mu2(3,1)
  3  2     0.00000000E+00   # mu2(3,2)
  3  3     2.500000e+05          # mu2(3,3)
Block MSD2IN
  1  1     2.500000e+05          # md2(1,1)
  1  2     0.00000000E+00   # md2(1,2)
  1  3     0.00000000E+00   # md2(1,3)
  2  1     0.00000000E+00   # md2(2,1)
  2  2     2.500000e+05          # md2(2,2)
  2  3     0.00000000E+00   # md2(2,3)
  3  1     0.00000000E+00   # md2(3,1)
  3  2     0.00000000E+00   # md2(3,2)
  3  3     2.500000e+05          # md2(3,3)
Block MSOFTIN
     1     1000   # MassB
     2     1000   # MassWB
     3     1000   # MassG
)";

std::complex<double> read_wc(const nlohmann::json& j, const std::string& name)
{
   const auto& v = j.at("values").at(name);
   return {v.at("Re").get<double>(), v.at("Im").get<double>()};
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_b_to_s_mu_mu)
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

   settings.set(Spectrum_generator_settings::calculate_observables, 0);
   Loop_library::set(1);

   const CMSSMCKM_slha model = setup_CMSSMCKM(input, qedqcd, settings);

   wcxf::reset_json_flavio("WC_CMSSMCKM.json");

   // b -> s mu mu: indices of b, s, mu
   const auto res = CMSSMCKM_d_l_to_d_l_coefficients::
      calculate_FdFe_FdFe_ListVectorsScalarsBoxes_List01(2, 1, 1, 1, model,
                                                         qedqcd);

   // regression test of the Wilson coefficients in the flavio basis
   // (C7, C7', C8, C8', C9, C9', C10, C10', CS, CS', CP, CP'),
   // values of the SLHA output of run_CMSSMCKM.x (9 digits)
   const std::array<std::complex<double>, 12> expected = {
      std::complex<double>{1.77840234E-02, 9.79845536E-09},   // C7
      std::complex<double>{4.41391667E-04, 2.49174921E-10},   // C7'
      std::complex<double>{-2.19250996E-03, 2.22901506E-08},  // C8
      std::complex<double>{-6.42397052E-05, 5.63948455E-10},  // C8'
      std::complex<double>{1.35509283E-03, -3.25678920E-10},  // C9
      std::complex<double>{2.75138098E-04, -5.78592438E-06},  // C9'
      std::complex<double>{3.05129046E-03, -9.13915613E-10},  // C10
      std::complex<double>{7.04410187E-04, -8.19654950E-10},  // C10'
      std::complex<double>{4.10353012E-03, 5.20276584E-11},   // CS
      std::complex<double>{1.06990153E-04, 5.30590584E-13},   // CS'
      std::complex<double>{-4.07912284E-03, -5.59862880E-11}, // CP
      std::complex<double>{1.06373922E-04, 6.31344265E-13},   // CP'
   };
   // The imaginary parts (from the CKM phase, 1e-8 of the real parts here)
   // are compared relative to the modulus: they are sensitive to the
   // numerical precision of the spectrum and the loop functions.
   for (int i = 0; i < 12; i++) {
      BOOST_CHECK_CLOSE(res[i + 1].real(), expected[i].real(), 1e-5);
      BOOST_CHECK_SMALL(std::abs(res[i + 1].imag() - expected[i].imag()),
                        1e-7 * std::abs(expected[i]));
   }

   // the json file contains the same semi-leptonic coefficients
   std::ifstream ifs("WC_CMSSMCKM.json");
   const auto j = nlohmann::json::parse(ifs);
   BOOST_CHECK_EQUAL(j.at("eft"), "WET");
   BOOST_CHECK_EQUAL(j.at("basis"), "flavio");
   BOOST_CHECK_CLOSE(j.at("scale").get<double>(), model.get_scale(), 1e-10);

   const std::array<const char*, 8> names = {
      "C9_bsmumu", "C9p_bsmumu", "C10_bsmumu", "C10p_bsmumu",
      "CS_bsmumu", "CSp_bsmumu", "CP_bsmumu",  "CPp_bsmumu"};
   for (int i = 0; i < 8; i++) {
      const auto c = read_wc(j, names[i]);
      BOOST_CHECK_CLOSE(c.real(), res[i + 5].real(), 1e-10);
      BOOST_CHECK_CLOSE(c.imag(), res[i + 5].imag(), 1e-10);
   }
   const auto CP = read_wc(j, "CP_bsmumu");

   // C7 and C8 agree with the b -> s gamma observable, which normalizes
   // with g2^2/(8 MW^2) instead of G_F/sqrt(2)
   const auto bsg =
      CMSSMCKM_b_to_s_gamma::calculate_b_to_s_gamma(model, qedqcd);
   BOOST_CHECK_CLOSE(res[1].real(), bsg[0].real(), 5.);
   BOOST_CHECK_CLOSE(res[3].real(), bsg[2].real(), 5.);

   // The Higgs penguins interfere constructively with the Standard Model
   // (C10_SM ~ -4.2 in flavio), which enhances BR(B_s -> mu mu) by about
   // 30% (also SARAH/SPheno's FlavorKit gives an enhancement here).
   BOOST_CHECK_LT(CP.real(), -1e-3);

   // The CP-even Higgs boson with the pole mass closest to
   // FlexibleSUSYInput[1] counts as SM Higgs: diagrams with it and only SM
   // fields are removed. With the default (125.09 GeV) that is h, so the
   // pseudoscalar coefficient CP (no h exchange) and CS stay as above.
   // Declaring the heavy H as SM-like removes its diagrams with SM loops
   // (H exchange with W/top loops), which changes CS, but not CP.
   const Physical_input pi_h;
   const auto res_h = CMSSMCKM_d_l_to_d_l_coefficients::
      calculate_FdFe_FdFe_ListVectorsScalarsBoxes_List01(2, 1, 1, 1, model,
                                                         qedqcd, pi_h);
   BOOST_CHECK_EQUAL(res_h[9], res[9]);
   BOOST_CHECK_EQUAL(res_h[11], res[11]);

   Physical_input pi_H;
   pi_H.set(Physical_input::mh_pole, model.get_physical().Mhh(1));
   const auto res_H = CMSSMCKM_d_l_to_d_l_coefficients::
      calculate_FdFe_FdFe_ListVectorsScalarsBoxes_List01(2, 1, 1, 1, model,
                                                         qedqcd, pi_H);
   BOOST_CHECK_GT(std::abs(res_H[9] - res[9]), 1e-2 * std::abs(res[9]));
   BOOST_CHECK_CLOSE(res_H[11].real(), res[11].real(), 1e-10);

   wcxf::reset_json_flavio("WC_CMSSMCKM.json");
}

BOOST_AUTO_TEST_CASE(test_b_to_s_nu_nu)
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

   settings.set(Spectrum_generator_settings::calculate_observables, 0);
   Loop_library::set(1);

   const CMSSMCKM_slha model = setup_CMSSMCKM(input, qedqcd, settings);

   wcxf::reset_json_flavio("WC_CMSSMCKM.json");

   const auto mumu = CMSSMCKM_d_l_to_d_l_coefficients::
      calculate_FdFe_FdFe_ListVectorsScalarsBoxes_List01(2, 1, 1, 1, model,
                                                         qedqcd);
   // b -> s nu_mu nu_mu: C_L and C_R in the last two entries
   const auto nunu = CMSSMCKM_d_l_to_d_l_coefficients::
      calculate_FdFv_FdFv_ListVectorsScalarsBoxes_List01(2, 1, 1, 1, model,
                                                         qedqcd);

   // The Z penguin contributes equally to C_L and C10 (and to C_R and C10'),
   // as the Z couples to nu_L and to the axial current of the charged
   // leptons with the same strength (1/2 and 1/4, with (1 - gamma_5) = 2 P_L
   // in the operator of C_L). The two differ by the box diagrams (charged
   // sleptons vs. sneutrinos), which are small at this point.
   BOOST_CHECK_CLOSE(nunu[11].real(), mumu[7].real(), 2.);
   BOOST_CHECK_CLOSE(nunu[12].real(), mumu[8].real(), 2.);

   // no other coefficients for neutrinos
   for (int i = 5; i <= 10; i++) {
      BOOST_CHECK_EQUAL(nunu[i], std::complex<double>(0., 0.));
   }

   // the json file contains C_L and C_R of b -> s nu_mu nu_mu
   std::ifstream ifs("WC_CMSSMCKM.json");
   const auto j = nlohmann::json::parse(ifs);
   const auto CL = read_wc(j, "CL_bsnumunumu");
   const auto CR = read_wc(j, "CR_bsnumunumu");
   BOOST_CHECK_CLOSE(CL.real(), nunu[11].real(), 1e-10);
   BOOST_CHECK_CLOSE(CR.real(), nunu[12].real(), 1e-10);

   wcxf::reset_json_flavio("WC_CMSSMCKM.json");
}

BOOST_AUTO_TEST_CASE(test_s_to_d_nu_nu)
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

   settings.set(Spectrum_generator_settings::calculate_observables, 0);
   Loop_library::set(1);

   const CMSSMCKM_slha model = setup_CMSSMCKM(input, qedqcd, settings);

   wcxf::reset_json_flavio("WC_CMSSMCKM.json");

   // s -> d nu_mu nu_mu (K -> pi nu nu)
   const auto sd = CMSSMCKM_d_l_to_d_l_coefficients::
      calculate_FdFv_FdFv_ListVectorsScalarsBoxes_List01(1, 0, 1, 1, model,
                                                         qedqcd);

   BOOST_CHECK_GT(std::abs(sd[11]), 0.);

   // flavio's operators of sdnunu are those of d -> s, (sbar_L gamma^mu d_L)
   // with V_td V_ts^*, the hermitian conjugates of the operators and
   // normalization of s -> d: the json file contains the complex conjugates
   {
      std::ifstream ifs("WC_CMSSMCKM.json");
      const auto j = nlohmann::json::parse(ifs);
      const auto CL = read_wc(j, "CL_sdnumunumu");
      const auto CR = read_wc(j, "CR_sdnumunumu");
      BOOST_CHECK_CLOSE(CL.real(), sd[11].real(), 1e-10);
      BOOST_CHECK_CLOSE(CL.imag(), -sd[11].imag(), 1e-10);
      BOOST_CHECK_CLOSE(CR.real(), sd[12].real(), 1e-10);
      BOOST_CHECK_CLOSE(CR.imag(), -sd[12].imag(), 1e-10);
   }

   // The coefficients of d -> s, calculated from the amplitude of the
   // opposite transition (with its own quark phase convention), are the
   // complex conjugates, and the json file gets the same values.
   const auto ds = CMSSMCKM_d_l_to_d_l_coefficients::
      calculate_FdFv_FdFv_ListVectorsScalarsBoxes_List01(0, 1, 1, 1, model,
                                                         qedqcd);

   // (up to the precision of the loop functions, ~1e-8)
   BOOST_CHECK_CLOSE(ds[11].real(), sd[11].real(), 1e-5);
   BOOST_CHECK_CLOSE(ds[11].imag(), -sd[11].imag(), 1e-5);
   // C_R is suppressed by m_s/m_b (and cancellations), so it has a larger
   // relative rounding error
   BOOST_CHECK_CLOSE(ds[12].real(), sd[12].real(), 1e-5);
   BOOST_CHECK_CLOSE(ds[12].imag(), -sd[12].imag(), 1e-5);

   {
      std::ifstream ifs("WC_CMSSMCKM.json");
      const auto j = nlohmann::json::parse(ifs);
      const auto CL = read_wc(j, "CL_sdnumunumu");
      BOOST_CHECK_CLOSE(CL.real(), ds[11].real(), 1e-10);
      BOOST_CHECK_CLOSE(CL.imag(), ds[11].imag(), 1e-10);
   }

   wcxf::reset_json_flavio("WC_CMSSMCKM.json");
}

BOOST_AUTO_TEST_CASE(test_lepton_flavour_violation)
{
   // the point above with e-mu mixing of the left-handed sleptons
   std::string input(slha_input);
   for (const std::string entry : {"  1  2     0.00000000E+00   # ml2(1,2)",
                                   "  2  1     0.00000000E+00   # ml2(2,1)"}) {
      const auto pos = input.find(entry);
      BOOST_REQUIRE(pos != std::string::npos);
      input.replace(pos, entry.size(),
                    entry.substr(0, 6) + "     5.0E+04          # ml2");
   }
   std::stringstream istr(input);

   CMSSMCKM_slha_io slha_io;
   slha_io.read_from_stream(istr);

   softsusy::QedQcd qedqcd;
   CMSSMCKM_input_parameters input_parameters;
   Spectrum_generator_settings settings;

   slha_io.fill(settings);
   slha_io.fill(qedqcd);
   slha_io.fill(input_parameters);

   settings.set(Spectrum_generator_settings::calculate_observables, 0);
   Loop_library::set(1);

   const CMSSMCKM_slha model =
      setup_CMSSMCKM(input_parameters, qedqcd, settings);

   wcxf::reset_json_flavio("WC_CMSSMCKM.json");

   // b -> s e+ mu-: (sbar ... b)(mubar ... e), only from boxes
   const auto emu = CMSSMCKM_d_l_to_d_l_coefficients::
      calculate_FdFe_FdFe_ListVectorsScalarsBoxes_List01(2, 1, 0, 1, model,
                                                         qedqcd);
   const auto mumu = CMSSMCKM_d_l_to_d_l_coefficients::
      calculate_FdFe_FdFe_ListVectorsScalarsBoxes_List01(2, 1, 1, 1, model,
                                                         qedqcd);
   BOOST_CHECK_GT(std::abs(emu[5]), 1e-6 * std::abs(mumu[5]));

   // s -> d nu_e -> nu_mu and the opposite transitions of quarks and
   // neutrinos (hermitian conjugate operator)
   const auto sd = CMSSMCKM_d_l_to_d_l_coefficients::
      calculate_FdFv_FdFv_ListVectorsScalarsBoxes_List01(1, 0, 0, 1, model,
                                                         qedqcd);
   BOOST_CHECK_GT(std::abs(sd[11]), 0.);

   std::ifstream ifs("WC_CMSSMCKM.json");
   const auto j = nlohmann::json::parse(ifs);
   ifs.close();

   // flavio's names: unbarred lepton first
   const auto C9 = read_wc(j, "C9_bsemu");
   BOOST_CHECK_CLOSE(C9.real(), emu[5].real(), 1e-10);
   BOOST_CHECK_CLOSE(C9.imag(), emu[5].imag(), 1e-10);
   // sdnunu has the operators of d -> s: the complex conjugate, with the
   // neutrinos exchanged
   const auto CL = read_wc(j, "CL_sdnumunue");
   BOOST_CHECK_CLOSE(CL.real(), sd[11].real(), 1e-10);
   BOOST_CHECK_CLOSE(CL.imag(), -sd[11].imag(), 1e-10);
   BOOST_CHECK(!j.at("values").contains("CL_sdnuenumu"));

   const auto ds = CMSSMCKM_d_l_to_d_l_coefficients::
      calculate_FdFv_FdFv_ListVectorsScalarsBoxes_List01(0, 1, 1, 0, model,
                                                         qedqcd);
   BOOST_CHECK_CLOSE(ds[11].real(), sd[11].real(), 1e-6);
   BOOST_CHECK_CLOSE(ds[11].imag(), -sd[11].imag(), 1e-6);

   wcxf::reset_json_flavio("WC_CMSSMCKM.json");
}

BOOST_AUTO_TEST_CASE(test_dipoles_b_to_d)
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

   settings.set(Spectrum_generator_settings::calculate_observables, 0);
   Loop_library::set(1);

   const CMSSMCKM_slha model = setup_CMSSMCKM(input, qedqcd, settings);

   wcxf::reset_json_flavio("WC_CMSSMCKM.json");

   const auto bs = CMSSMCKM_d_l_to_d_l_coefficients::
      calculate_FdFe_FdFe_ListVectorsScalarsBoxes_List01(2, 1, 1, 1, model,
                                                         qedqcd);
   const auto bd = CMSSMCKM_d_l_to_d_l_coefficients::
      calculate_FdFe_FdFe_ListVectorsScalarsBoxes_List01(2, 0, 1, 1, model,
                                                         qedqcd);

   // minimal flavour violation: the same C7 for b -> d as for b -> s
   BOOST_CHECK_CLOSE(bd[1].real(), bs[1].real(), 2.);

   std::ifstream ifs("WC_CMSSMCKM.json");
   const auto j = nlohmann::json::parse(ifs);
   const auto C7 = read_wc(j, "C7_bd");
   BOOST_CHECK_CLOSE(C7.real(), bd[1].real(), 1e-10);
   BOOST_CHECK_CLOSE(C7.imag(), bd[1].imag(), 1e-10);
   const auto C7bs = read_wc(j, "C7_bs");
   BOOST_CHECK_CLOSE(C7bs.real(), bs[1].real(), 1e-10);
   BOOST_CHECK_CLOSE(C7bs.imag(), bs[1].imag(), 1e-10);

   wcxf::reset_json_flavio("WC_CMSSMCKM.json");
}

BOOST_AUTO_TEST_CASE(test_B_to_tau_nu)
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

   settings.set(Spectrum_generator_settings::calculate_observables, 0);
   Loop_library::set(1);

   const CMSSMCKM_slha model = setup_CMSSMCKM(input, qedqcd, settings);

   wcxf::reset_json_flavio("WC_CMSSMCKM.json");

   // B -> tau nu: indices of b, u, tau
   const auto res =
      CMSSMCKM_br_p_to_l_nu::calculate_FdFu_to_Fe_nu_ListVectorsScalars(
         2, 0, 2, model, qedqcd);

   // charged Higgs exchange in the type-II two-Higgs doublet sector at tree
   // level: C_SR = -m_b m_tau tan^2(beta)/M_H+^2 times 2/v^2 V_ub of the model
   // over 4 G_F/sqrt(2) |V_ub| of the flavio normalization, only for nu_tau,
   // with C_SL ~ m_u cot(beta) and no vector or tensor coefficients
   const double tb = model.get_vu() / model.get_vd();
   const double v2 = Sqr(model.get_vu()) + Sqr(model.get_vd());
   const double GF = qedqcd.displayFermiConstant();
   const double mb = model.get_MFd(2);
   const double mtau = model.get_MFe(2);
   const double mH = model.get_MHpm(1);
   // The amplitude contains V_ub of the model at its scale, the
   // normalization |V_ub| of the low-energy input.
   const Eigen::Matrix<std::complex<double>, 3, 3> ckm_model =
      model.get_ZUL() * model.get_ZDL().adjoint();
   const double V_ratio =
      std::abs(ckm_model(0, 2)) / std::abs(qedqcd.get_complex_ckm()(0, 2));
   const double CSR_expected = -mb * mtau * Sqr(tb) / Sqr(mH) * (2. / v2) /
                               (4. * GF / std::sqrt(2.)) * V_ratio;

   constexpr int nutau = 2 + 5 * 2; // C_VL, C_VR, C_SL, C_SR, C_T for nu_tau
   BOOST_CHECK_CLOSE(res[nutau + 3].real(), CSR_expected, 1.);
   BOOST_CHECK_SMALL(std::abs(res[nutau + 0]), 1e-10);
   BOOST_CHECK_SMALL(std::abs(res[nutau + 1]), 1e-10);
   BOOST_CHECK_SMALL(std::abs(res[nutau + 2]), 1e-3 * std::abs(res[nutau + 3]));
   BOOST_CHECK_SMALL(std::abs(res[nutau + 4]), 1e-10);
   // no lepton flavour violation in the CMSSM
   BOOST_CHECK_SMALL(std::abs(res[2 + 3]), 1e-10);

   // BR/BR_SM = |1 + m_B^2/(m_tau (m_b + m_u)) C_SR|^2 (destructive)
   BOOST_CHECK_LT(res[1].real(), 1.);
   BOOST_CHECK_CLOSE(res[0].real() / res[1].real(), 9.8e-5, 10.);

   // the json file contains the coefficients
   std::ifstream ifs("WC_CMSSMCKM.json");
   const auto j = nlohmann::json::parse(ifs);
   const auto CSR = read_wc(j, "CSR_butaunutau");
   BOOST_CHECK_CLOSE(CSR.real(), res[nutau + 3].real(), 1e-10);

   wcxf::reset_json_flavio("WC_CMSSMCKM.json");
}

BOOST_AUTO_TEST_CASE(test_meson_mixing)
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

   settings.set(Spectrum_generator_settings::calculate_observables, 0);
   Loop_library::set(1);

   const CMSSMCKM_slha model = setup_CMSSMCKM(input, qedqcd, settings);

   wcxf::reset_json_flavio("WC_CMSSMCKM.json");

   const auto ckm = qedqcd.get_complex_ckm();

   // B_s (b -> s) and B_d (b -> d) mixing
   for (const int qo : {1, 0}) {
      const auto res =
         CMSSMCKM_delta_f2::calculate_Fd_DeltaF2_ListVectorsScalarsBoxes_List01(
            2, qo, model, qedqcd);
      const auto CVLL = res[0];

      // In the CMSSM the flavour violation comes from the CKM matrix only
      // (minimal flavour violation): the boxes (charginos with up-type
      // squarks, charged Higgs bosons with top quarks) give C_VLL
      // proportional to (V_tb V_tq^*)^2, in the phase convention of the
      // CKM matrix of the input, and the right-handed operators are
      // suppressed by the down-type quark masses.
      const std::complex<double> lambda = ckm(2, 2) * std::conj(ckm(2, qo));
      const auto ratio = CVLL / Sqr(lambda);
      BOOST_CHECK_GT(std::abs(CVLL), 0.);
      // phase of C_VLL relative to lambda^2: 0 or Pi
      const double phase = std::abs(std::arg(ratio));
      BOOST_CHECK_SMALL(std::min(phase, Pi - phase), 1e-3);
      BOOST_CHECK_SMALL(std::abs(res[1]), 1e-3 * std::abs(CVLL)); // C_VRR
      BOOST_CHECK_SMALL(std::abs(res[2]), 1e-2 * std::abs(CVLL)); // C_VLR

      // the json file contains the coefficients
      std::ifstream ifs("WC_CMSSMCKM.json");
      const auto j = nlohmann::json::parse(ifs);
      const auto CVLL_json = read_wc(j, qo == 1 ? "CVLL_bsbs" : "CVLL_bdbd");
      BOOST_CHECK_CLOSE(CVLL_json.real(), CVLL.real(), 1e-10);
      BOOST_CHECK_CLOSE(CVLL_json.imag(), CVLL.imag(), 1e-10);
   }

   wcxf::reset_json_flavio("WC_CMSSMCKM.json");
}

BOOST_AUTO_TEST_CASE(test_tau_to_mu_pi0)
{
   // the same point with mu-tau slepton mixing
   std::string input(slha_input);
   const auto replace = [&input](const std::string& from,
                                 const std::string& to) {
      const auto pos = input.find(from);
      BOOST_REQUIRE(pos != std::string::npos);
      input.replace(pos, from.size(), to);
   };
   replace("  2  3     0.00000000E+00   # ml2(2,3)",
           "  2  3     2.50000000E+04   # ml2(2,3)");
   replace("  3  2     0.00000000E+00   # ml2(3,2)",
           "  3  2     2.50000000E+04   # ml2(3,2)");
   std::stringstream istr(input);

   CMSSMCKM_slha_io slha_io;
   slha_io.read_from_stream(istr);

   softsusy::QedQcd qedqcd;
   CMSSMCKM_input_parameters input_parameters;
   Spectrum_generator_settings settings;

   slha_io.fill(settings);
   slha_io.fill(qedqcd);
   slha_io.fill(input_parameters);

   settings.set(Spectrum_generator_settings::calculate_observables, 0);
   Loop_library::set(1);

   const CMSSMCKM_slha model =
      setup_CMSSMCKM(input_parameters, qedqcd, settings);

   wcxf::reset_json_flavio("WC_CMSSMCKM.json");

   const auto mu =
      CMSSMCKM_br_l_to_l_p::calculate_Fe_to_Fe_P_ListVectorsScalarsBoxes_List01(
         2, 1, model, qedqcd);
   const auto e =
      CMSSMCKM_br_l_to_l_p::calculate_Fe_to_Fe_P_ListVectorsScalarsBoxes_List01(
         2, 0, model, qedqcd);

   // entries: 0 BR, then S_LL, S_LR, S_RL, S_RR, V_LL, V_LR, V_RL, V_RR,
   // T_LL, T_RR for u (1-10), d (11-20), s (21-30)
   constexpr int u = 1, d = 11, s = 21;
   constexpr int SLR = 1, SRL = 2, VLL = 4;

   BOOST_CHECK_GT(mu[0].real(), 0.);
   // no tau-e mixing
   BOOST_CHECK_SMALL(e[0].real(), 1e-30);

   // The vector coefficients come from flavour-universal penguins and boxes
   // with degenerate squarks: equal for d and s.
   BOOST_CHECK_CLOSE(mu[d + VLL].real(), mu[s + VLL].real(), 0.1);
   // The scalar coefficients come from the Higgs penguins: proportional to
   // the quark masses.
   const double ratio = model.get_MFd(1) / model.get_MFd(0);
   BOOST_CHECK_CLOSE(mu[s + SRL].real() / mu[d + SRL].real(), ratio, 5.);

   // the json file contains the coefficients in flavio's names
   std::ifstream ifs("WC_CMSSMCKM.json");
   const auto j = nlohmann::json::parse(ifs);
   const auto CVLL = read_wc(j, "CVLL_taumuuu");
   BOOST_CHECK_CLOSE(CVLL.real(), mu[u + VLL].real(), 1e-10);
   BOOST_CHECK_CLOSE(CVLL.imag(), mu[u + VLL].imag(), 1e-10);
   // (taubar_L mu_R)(dbar_R d_L) is the conjugate of (mubar P_L tau)(dbar P_R
   // d)
   // the dipole coefficients: L contains -A2_X/2 m_tau (mubar sigma^munu
   // P_X tau) F_munu with the form factors A2_L, A2_R of tau -> mu gamma;
   // Cgamma_mutau belongs to the hermitian conjugate of the operator with P_L
   const auto ff = CMSSMCKM_FFV_form_factors::calculate_Fe_Fe_VP_form_factors(
      2, 1, model, false);
   const double mtau = model.get_MFe(2);
   const auto Cgamma_taumu = read_wc(j, "Cgamma_taumu");
   const auto Cgamma_mutau = read_wc(j, "Cgamma_mutau");
   BOOST_CHECK_GT(std::abs(Cgamma_taumu) + std::abs(Cgamma_mutau), 0.);
   BOOST_CHECK_CLOSE(Cgamma_taumu.real(), (-0.5 * ff[3] * mtau).real(), 1e-10);
   BOOST_CHECK_CLOSE(Cgamma_mutau.real(), std::conj(-0.5 * ff[2] * mtau).real(),
                     1e-10);

   const auto CSRL = read_wc(j, "CSRL_mutaudd");
   BOOST_CHECK_CLOSE(CSRL.real(), mu[d + SLR].real(), 1e-10);
   BOOST_CHECK_CLOSE(CSRL.imag(), -mu[d + SLR].imag(), 1e-10);

   wcxf::reset_json_flavio("WC_CMSSMCKM.json");
}
