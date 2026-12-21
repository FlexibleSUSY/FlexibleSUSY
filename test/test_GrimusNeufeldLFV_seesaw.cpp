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
 * Lepton flavour violation of a type-I seesaw (GrimusNeufeldLFV with
 * Yn2 = 0: the SM with one heavy Majorana neutrino of 200 GeV or 1 TeV,
 * the second with complex Yukawa couplings), where it comes only from
 * W and Z loops: photon dipole and monopole, Z penguins and W boxes.
 *
 * The reference values were calculated from the analytic results of
 * Alonso, Dhen, Gavela, Hambye [1209.2679] (BR(l -> l' gamma),
 * BR(l -> 3l'), CR(mu -> e)) and Ilakovac, Pilaftsis [hep-ph/9403398]
 * (tau -> mu e e, tau -> e mu mu), with the tree-level DR-bar masses and
 * mixings of FlexibleSUSY.  Two signs of 1209.2679 are corrected: the
 * Majorana (mass insertion) box G_Box enters F_Box with a minus sign
 * (as in the scotogenic box of Toma, Vicente [1312.2840], which
 * FlexibleSUSY reproduces), and the dipole term of the conversion rate
 * (eq. (3.4)) has the opposite sign relative to the four-fermion terms
 * (the photon is spacelike; FlexibleSUSY agrees with Kitano, Koike,
 * Okada [hep-ph/0203110] and FlavorKit there, test_MSSMCPV_mu_e_conversion).
 *
 * Until 2026 the Z penguins and W boxes were missing from BrLTo3L and
 * LToLConversion, and the photon monopole of the W loops was wrong:
 * BR(mu -> 3e) was 6-8 times too small and CR(mu -> e) 50-150 times.
 */

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_GrimusNeufeldLFV_seesaw

#include <boost/test/unit_test.hpp>

#include "GrimusNeufeldLFV_input_parameters.hpp"
#include "GrimusNeufeldLFV_mass_eigenstates.hpp"
#include "GrimusNeufeldLFV_observables.hpp"
#include "GrimusNeufeldLFV_slha_io.hpp"
#include "GrimusNeufeldLFV_spectrum_generator.hpp"
#include "GrimusNeufeldLFV_two_scale_spectrum_generator.hpp"

#include "cxx_qft/GrimusNeufeldLFV_context_base.hpp"
#include "cxx_qft/GrimusNeufeldLFV_vertices.hpp"
#include "loop_libraries/loop_library.hpp"
#include "lowe.h"
#include "observables/l_to_l_conversion/settings.hpp"
#include "physical_input.hpp"
#include "spectrum_generator_settings.hpp"
#include "two_scale_solver.hpp"
#include "wrappers.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <string>
#include <tuple>

using namespace flexiblesusy;

namespace
{

/// BR(mu -> e gamma), BR(tau -> e gamma), BR(tau -> mu gamma),
/// BR(mu -> 3e), BR(tau -> 3mu), BR(tau -> 3e), BR(tau -> mu e e),
/// BR(tau -> e mu mu), CR(mu -> e) in Al, Au, Ti
using Observables = std::array<double, 11>;

const char* const names[] = {
   "BR(mu -> e gamma)", "BR(tau -> e gamma)", "BR(tau -> mu gamma)",
   "BR(mu -> 3e)",      "BR(tau -> 3mu)",     "BR(tau -> 3e)",
   "BR(tau -> mu e e)", "BR(tau -> e mu mu)", "CR(mu -> e, Al)",
   "CR(mu -> e, Au)",   "CR(mu -> e, Ti)"};

/**
 * Leading-logarithmic QED correction to BR(l -> l' gamma) that
 * BrLToLGamma includes, [1 - 4 alpha/pi ln(M/m_l)]^2, with M the mass of
 * the lightest electrically charged BSM particle (the charged Higgs boson) and
 * m_l the mass of the decaying lepton.  The analytic references are one-loop
 * results without it, so the BRs of FlexibleSUSY are divided by it.  alpha and
 * M are taken at the output scale (BrLToLGamma uses them at M): the difference
 * is below 0.1% of the BR.
 */
double qed_log_factor(const GrimusNeufeldLFV_mass_eigenstates& model,
                      double m_lepton)
{
   const GrimusNeufeldLFV_cxx_diagrams::context_base context{model};
   const double alpha =
      Sqr(GrimusNeufeldLFV_cxx_diagrams::unit_charge(context)) / (4 * Pi);
   const double M = model.get_MHm(1);
   const double f = 1 - 4 * alpha / Pi * std::log(M / m_lepton);
   return f * f;
}

Observables calculate(const std::string& file)
{
   GrimusNeufeldLFV_slha_io slha_io;
   slha_io.read_from_file(file);

   Spectrum_generator_settings settings;
   Physical_input physical_input;
   softsusy::QedQcd qedqcd;
   GrimusNeufeldLFV_input_parameters input;
   LToLConversion_settings lto;
   slha_io.fill(settings);
   slha_io.fill(qedqcd);
   slha_io.fill(input);
   slha_io.fill(physical_input);
   slha_io.fill(lto);
   settings.set(Spectrum_generator_settings::calculate_observables, 0);
   settings.set(Spectrum_generator_settings::loop_library, 1);
   Loop_library::set(1);

   GrimusNeufeldLFV_spectrum_generator<Two_scale> spectrum_generator;
   spectrum_generator.set_settings(settings);
   spectrum_generator.run(qedqcd, input);
   BOOST_REQUIRE(!spectrum_generator.get_problems().have_problem());

   const auto model = std::get<0>(spectrum_generator.get_models_slha());
   const auto obs =
      calculate_observables(model, qedqcd, lto, physical_input, settings);

   const double m_mu = qedqcd.displayPoleMmuon();
   const double m_tau = qedqcd.displayPoleMtau();

   return {obs.Fe1_to_Fe0_VP / qed_log_factor(model, m_mu),
           obs.Fe2_to_Fe0_VP / qed_log_factor(model, m_tau),
           obs.Fe2_to_Fe1_VP / qed_log_factor(model, m_tau),
           obs.Fe2to11bar1_All_1loop(0).real(),
           obs.Fe3to22bar2_All_1loop(0).real(),
           obs.Fe3to11bar1_All_1loop(0).real(),
           obs.Fe3to21bar1_All_1loop(0).real(),
           obs.Fe3to12bar2_All_1loop(0).real(),
           obs.Fe2Fe1inAl_All_1loop(0).real(),
           obs.Fe2Fe1inAu_All_1loop(0).real(),
           obs.Fe2Fe1inTi_All_1loop(0).real()};
}

void check(const Observables& fs, const Observables& ref)
{
   // the analytic results neglect the external lepton masses (except in
   // the phase space) and higher orders in m_l^2/M_W^2: up to 0.4%
   const double tolerance = 0.01;
   for (std::size_t i = 0; i < fs.size(); i++) {
      BOOST_TEST_MESSAGE(names[i] << ": FS = " << fs[i]
                                  << ", ref = " << ref[i]);
      BOOST_CHECK_CLOSE_FRACTION(fs[i], ref[i], tolerance);
   }
}

} // anonymous namespace

// The BRs of l -> 3l and the CRs are those of FlexibleSUSY with the
// coefficients run from the matching scale to the mass of the decaying
// lepton or to 1 GeV (#984); the analytic one-loop results, without the
// running, are given in the comments.  The running lowers the BRs of
// l -> 3l by 8-14%, and by another 4-7% through the mixing of the
// semileptonic coefficients (Z penguins and W boxes with quarks) into the
// four-lepton ones, which the small vector coupling of the Z to leptons
// makes large; it raises the CRs by 6-9% (-2% from the mixing of the
// four-lepton coefficients).  flavio 2.6.1 agrees on the running of the
// conversion to 1.6e-4.
BOOST_AUTO_TEST_CASE(test_seesaw_M200)
{
   // l -> 3l at one loop: 1.0184e-11, 7.6463e-13, 5.0500e-13, 5.9048e-13,
   // 2.5856e-13; CR at one loop: 7.9571e-10, 1.2865e-09, 1.4050e-09
   const Observables ref = {2.5144e-10, 1.1176e-11, 1.9869e-11, 8.1681e-12,
                            6.5179e-13, 4.3272e-13, 5.1671e-13, 2.2530e-13,
                            8.3209e-10, 1.3552e-09, 1.4785e-09};
   check(calculate("test/data/GrimusNeufeldLFV/seesaw_M200.in.spc"), ref);
}

BOOST_AUTO_TEST_CASE(test_seesaw_M1000_complex)
{
   // l -> 3l at one loop: 8.8569e-12, 5.3729e-13, 7.5651e-13, 4.4415e-13,
   // 4.3942e-13; CR at one loop: 3.3037e-10, 5.2086e-10, 5.6974e-10
   const Observables ref = {8.1285e-11, 6.6569e-12, 5.4357e-12, 7.2687e-12,
                            4.6639e-13, 6.5836e-13, 3.9473e-13, 3.9037e-13,
                            3.5037e-10, 5.5784e-10, 6.0944e-10};
   check(calculate("test/data/GrimusNeufeldLFV/seesaw_M1000.in.spc"), ref);
}
