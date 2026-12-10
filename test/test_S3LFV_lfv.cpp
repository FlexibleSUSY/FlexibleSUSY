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
 * Lepton flavour violation of the S3 leptoquark (S3LFV: the S3 model
 * with BrLTo3L and LToLConversion) at M_S3 = 1 TeV, with couplings of
 * e and mu to the third-generation quarks (top Z penguin) or to the
 * first generation (photon penguins, boxes, tree-level mu -> e
 * conversion; the last point with ten times larger couplings, where
 * the boxes ~ y^4 matter).
 *
 * The reference values were calculated with the tree-level DR-bar
 * masses, couplings and quark rotations of FlexibleSUSY at the
 * leptoquark mass, from
 * - Dorsner et al. [1603.04993], eqs. (71)-(73): mu -> e gamma; the
 *   dipoles of the S3^{4/3} and S3^{1/3} components have opposite
 *   signs (proportional to 2 Q_F - Q_S = 2 and -1 for light quarks, as
 *   in Mandal, Pich [1908.11155], eq. (31)), unlike the rule for
 *   |F| = 2 leptoquarks after eq. (73);
 * - Mandal, Pich [1908.11155], eqs. (37)-(44): mu -> 3e, with the
 *   boxes (eq. (42)) divided by e^2 and with the opposite sign relative
 *   to the photon penguin, the top Z penguin (eq. (41)) proportional to
 *   T3 of the quark (g_L - g_R) instead of g_R, with the full mass
 *   dependence x (1 - x + ln x)/(1 - x)^2, and the exact photon
 *   monopole for the top instead of the small-mass expansion (39);
 * - the Fierz-transformed tree-level leptoquark exchange,
 *   C_d = y_{d mu} y_{d e}^* / M^2, C_u = (U^* y)_{u mu} (U^* y)_{u e}^* / (2
 * M^2) for (qbar_L gamma q_L)(ebar_L gamma mu_L), with the conversion rate of
 * Kitano, Koike, Okada [hep-ph/0203110].
 *
 * The tree-level conversion of the point with third-generation
 * couplings goes only through the 1-3 element of the up-quark rotation
 * (to the 4th power) and isn't checked.
 */

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_S3LFV_lfv

#include <boost/test/unit_test.hpp>

#include "S3LFV_input_parameters.hpp"
#include "S3LFV_mass_eigenstates.hpp"
#include "S3LFV_observables.hpp"
#include "S3LFV_slha_io.hpp"
#include "S3LFV_spectrum_generator.hpp"
#include "S3LFV_two_scale_spectrum_generator.hpp"
#include "observables/S3LFV_l_to_l_conversion.hpp"

#include "cxx_qft/S3LFV_context_base.hpp"
#include "cxx_qft/S3LFV_vertices.hpp"
#include "loop_libraries/loop_library.hpp"
#include "lowe.h"
#include "observables/l_to_l_conversion/settings.hpp"
#include "physical_input.hpp"
#include "spectrum_generator_settings.hpp"
#include "two_scale_solver.hpp"
#include "wrappers.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <numbers>
#include <string>
#include <tuple>

using namespace flexiblesusy;

namespace
{

/// BR(mu -> e gamma), BR(mu -> 3e), CR(mu -> e) at tree level in Al, Au
using Observables = std::array<double, 4>;

const char* const names[] = {"BR(mu -> e gamma)", "BR(mu -> 3e)",
                             "CR(mu -> e, Al), tree level",
                             "CR(mu -> e, Au), tree level"};

/**
 * Leading-logarithmic QED correction to BR(l -> l' gamma) that
 * BrLToLGamma includes, [1 - 4 alpha/pi ln(M/m_l)]^2, with M the mass of
 * the lightest electrically charged BSM particle (the leptoquark) and m_l the
 * mass of the decaying lepton.  The analytic references are one-loop results
 * without it, so the BRs of FlexibleSUSY are divided by it.  alpha and M
 * are taken at the output scale (BrLToLGamma uses them at M): the
 * difference is below 0.1% of the BR.
 */
double qed_log_factor(const S3LFV_mass_eigenstates& model, double m_lepton)
{
   const S3LFV_cxx_diagrams::context_base context{model};
   const double alpha =
      Sqr(S3LFV_cxx_diagrams::unit_charge(context)) / (4 * Pi);
   const double M =
      std::min({model.get_Mphi13(), model.get_Mphi23(), model.get_Mphi43()});
   const double f = 1 - 4 * alpha / Pi * std::log(M / m_lepton);
   return f * f;
}

Observables calculate(const std::string& file)
{
   S3LFV_slha_io slha_io;
   slha_io.read_from_file(file);

   Spectrum_generator_settings settings;
   Physical_input physical_input;
   softsusy::QedQcd qedqcd;
   S3LFV_input_parameters input;
   LToLConversion_settings lto;
   slha_io.fill(settings);
   slha_io.fill(qedqcd);
   slha_io.fill(input);
   slha_io.fill(physical_input);
   slha_io.fill(lto);
   settings.set(Spectrum_generator_settings::calculate_observables, 0);
   settings.set(Spectrum_generator_settings::loop_library, 1);
   Loop_library::set(1);

   S3LFV_spectrum_generator<Two_scale> spectrum_generator;
   spectrum_generator.set_settings(settings);
   spectrum_generator.run(qedqcd, input);
   BOOST_REQUIRE(!spectrum_generator.get_problems().have_problem());

   const auto model = std::get<0>(spectrum_generator.get_models_slha());
   const auto obs =
      calculate_observables(model, qedqcd, lto, physical_input, settings);

   const double m_mu = qedqcd.displayPoleMmuon();

   return {obs.Fe1_to_Fe0_VP / qed_log_factor(model, m_mu),
           obs.Fe2to11bar1_All_1loop(0).real(),
           obs.Fe2Fe1inAl_All_0loop(0).real(),
           obs.Fe2Fe1inAu_All_0loop(0).real()};
}

void check(const Observables& fs, const Observables& ref, std::size_t n)
{
   // the analytic results neglect the lepton masses (except in the
   // phase space); FlexibleSUSY runs the parameters from the output
   // scale (969 GeV) to the leptoquark mass (1 TeV) first: up to 0.7%
   const double tolerance = 0.01;
   for (std::size_t i = 0; i < n; i++) {
      BOOST_TEST_MESSAGE(names[i] << ": FS = " << fs[i]
                                  << ", ref = " << ref[i]);
      BOOST_CHECK_CLOSE_FRACTION(fs[i], ref[i], tolerance);
   }
}

} // anonymous namespace

// BR(mu -> 3e) is that of FlexibleSUSY with the coefficients run from the
// matching scale to the muon mass (#984); the analytic one-loop result,
// without the running, is given in the comments.  Where the dipole
// dominates (first generation), the running lowers the BR by 23%: the
// leading QED logarithm of the dipole, [1 - 4 alpha/pi ln(M/m_mu)]^2 =
// 0.84, and alpha(m_mu)/alpha(M) = 0.93.
BOOST_AUTO_TEST_CASE(test_third_generation)
{
   // BR(mu -> 3e) at one loop: 2.7392e-13
   const Observables ref = {2.1993e-12, 2.8141e-13, 0., 0.};
   check(calculate("test/data/S3LFV/b_t.in"), ref, 2);
}

BOOST_AUTO_TEST_CASE(test_first_generation)
{
   // BR(mu -> 3e) at one loop: 4.3140e-16
   const Observables ref = {7.8129e-14, 3.3454e-16, 5.9932e-09, 1.1529e-08};
   check(calculate("test/data/S3LFV/d_u.in"), ref, 4);
}

BOOST_AUTO_TEST_CASE(test_first_generation_boxes)
{
   // BR(mu -> 3e) at one loop: 4.4652e-12
   const Observables ref = {7.8129e-10, 3.4398e-12, 5.9927e-05, 1.1528e-04};
   check(calculate("test/data/S3LFV/d_u_large.in"), ref, 4);
}

/**
 * mu -> e conversion at one loop, u quark: the leptoquark box with an
 * internal up-type quark on the lepton line and an internal charged
 * lepton on the quark line.  With the couplings y_{1e}, y_{1mu} of
 * d_u_large.in and an extra y_{1tau}, it is the only one-loop diagram
 * that depends on y_{1tau}.  In the limit of massless internal
 * fermions it changes the vector coefficient by
 * Delta C / C_tree = -|y_{1tau}|^2 / (32 pi^2), where C_tree is the
 * tree-level leptoquark exchange (independent of the CKM matrix).
 */
BOOST_AUTO_TEST_CASE(test_conversion_leptoquark_box)
{
   S3LFV_slha_io slha_io;
   slha_io.read_from_file("test/data/S3LFV/d_u_large.in");

   Spectrum_generator_settings settings;
   softsusy::QedQcd qedqcd;
   S3LFV_input_parameters input;
   LToLConversion_settings lto;
   slha_io.fill(settings);
   slha_io.fill(qedqcd);
   slha_io.fill(input);
   slha_io.fill(lto);
   settings.set(Spectrum_generator_settings::calculate_observables, 0);
   settings.set(Spectrum_generator_settings::loop_library, 1);
   Loop_library::set(1);

   S3LFV_spectrum_generator<Two_scale> spectrum_generator;
   spectrum_generator.set_settings(settings);
   spectrum_generator.run(qedqcd, input);
   BOOST_REQUIRE(!spectrum_generator.get_problems().have_problem());

   using S3LFV_l_to_l_conversion::Nucleus;
   const auto coefficients = [&](double y1tau, bool one_loop) {
      auto model = spectrum_generator.get_model();
      model.set_YS3L(0, 2, y1tau);
      model.calculate_DRbar_masses();
      return one_loop ? S3LFV_l_to_l_conversion::calculate_FeFe_forAll_1loop(
                           1, 0, Nucleus::Al, model, lto, qedqcd, false)
                      : S3LFV_l_to_l_conversion::calculate_FeFe_forAll_0loop(
                           1, 0, Nucleus::Al, model, lto, qedqcd, false);
   };

   const double y1tau = 1.;
   // coefficients of (ebar gamma P_L mu)(ubar gamma P_L u) and
   // (ebar gamma P_L mu)(ubar gamma P_R u)
   const int VLL = 3 + 4, VLR = 3 + 5;
   const auto tree = coefficients(0., false);
   const auto loop0 = coefficients(0., true);
   const auto loop1 = coefficients(y1tau, true);

   const double ratio = std::real((loop1(VLL) - loop0(VLL)) / tree(VLL));
   const double expected =
      -y1tau * y1tau / (32 * std::numbers::pi * std::numbers::pi);
   BOOST_TEST_MESSAGE("Delta C_VLL / C_tree = " << ratio << ", expected "
                                                << expected);
   BOOST_CHECK_CLOSE_FRACTION(ratio, expected, 1e-3);
   BOOST_CHECK_SMALL(std::abs(loop1(VLR) - loop0(VLR)),
                     1e-6 * std::abs(tree(VLL)));
}
