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
 * FlexibleEFTHiggs with complex parameters: the SM-like Higgs mass
 * from the EFT, the SM parameters obtained from the matching, and the
 * BSM pole masses must not depend on unphysical phases.  Each test
 * runs the full spectrum generator twice, with two sets of inputs that
 * describe the same physics:
 *
 * 1. R rotation (Higgs superfields with R charge 0, matter superfields
 *    with R charge 1): M_i -> M_i exp(-i phi), A_f -> A_f exp(-i phi),
 *    mu -> mu exp(i phi); B mu is unchanged.
 *
 * 2. Rephasing of the scalar up-type Higgs doublet: SARAH's MSSM/CPV
 *    writes it as exp(i eta) H_u.  With eta = alpha, the up-type
 *    Yukawa couplings from the matching become complex (the quark mass
 *    matrix stays real), and the point is equivalent to eta = 0 with
 *    mu -> mu exp(i alpha) and B mu -> B mu exp(i alpha).
 *
 *    This case solves the EWSB at tree level and gives tree-level BSM
 *    pole masses (the matching is still at 1 loop).  With the EWSB at 1
 *    loop the two runs differ at 2-loop order: calculate_DRbar_masses()
 *    re-solves the tree-level EWSB for Im(B mu) at fixed Re(B mu), which
 *    moves B mu exp(i eta) along a different direction for each eta, so
 *    the tree-level masses in the loops differ by O(1 loop) (a 1.6e-4
 *    relative difference of the heavy Higgs masses at this point).
 */

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_MSSMCPVEFTHiggs_rephasing_invariance

#include <boost/test/unit_test.hpp>

#include "MSSMCPVEFTHiggs_input_parameters.hpp"
#include "MSSMCPVEFTHiggs_two_scale_spectrum_generator.hpp"

#include "loop_libraries/loop_library.hpp"
#include "lowe.h"
#include "spectrum_generator_settings.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <numbers>
#include <string>
#include <utility>
#include <vector>

using namespace flexiblesusy;

namespace
{

constexpr double tan_beta = 10.;

/// index of the SM-like Higgs boson in hh: at tree level hh is ordered
/// (h, G0, H, A) here, as m_h < M_Z, and in the 1-loop mass matrix of the
/// matching the Goldstone eigenvalue is larger in magnitude than m_h^2
/// at this point (see BUGS.md: the index is ambiguous with Goldstones in hh)
constexpr int higgs_index = 0;

struct Point {
   std::complex<double> M1{300.}, M2{400.}, M3{2000.}, A{1500.}, mu{450.};
   double mA2{1000. * 1000.};
   double eta{0.};
};

MSSMCPVEFTHiggs_input_parameters make_input(const Point& p)
{
   const double msf2 = 1500. * 1500.;

   MSSMCPVEFTHiggs_input_parameters input;
   input.TanBeta = tan_beta;
   input.MSUSY = 1500.;
   input.ReM1Input = p.M1.real();
   input.ImM1Input = p.M1.imag();
   input.ReM2Input = p.M2.real();
   input.ImM2Input = p.M2.imag();
   input.ReM3Input = p.M3.real();
   input.ImM3Input = p.M3.imag();
   input.ReMuInput = p.mu.real();
   input.ImMuInput = p.mu.imag();
   input.mA2Input = p.mA2;
   input.etaInput = p.eta;
   input.mq2Input.setIdentity();
   input.mq2Input *= msf2;
   input.mu2Input = input.mq2Input;
   input.md2Input = input.mq2Input;
   input.ml2Input = input.mq2Input;
   input.me2Input = input.mq2Input;
   input.ReAuInput.setIdentity();
   input.ReAuInput *= p.A.real();
   input.ReAdInput = input.ReAuInput;
   input.ReAeInput = input.ReAuInput;
   input.ImAuInput.setIdentity();
   input.ImAuInput *= p.A.imag();
   input.ImAdInput = input.ImAuInput;
   input.ImAeInput = input.ImAuInput;

   return input;
}

struct Result {
   std::vector<std::pair<std::string, double>> values; ///< physical quantities
   std::complex<double> BMu; ///< B mu at the SUSY scale
   std::complex<double> Yt;  ///< Yu(2,2) at the SUSY scale
};

Result run(const Point& p, int loop_order = 1)
{
   Spectrum_generator_settings settings;
   settings.set(Spectrum_generator_settings::precision, 1e-8);
   settings.set(Spectrum_generator_settings::max_iterations, 100);
   settings.set(Spectrum_generator_settings::pole_mass_loop_order, loop_order);
   settings.set(Spectrum_generator_settings::ewsb_loop_order, loop_order);
   settings.set(Spectrum_generator_settings::beta_loop_order, 2);
   settings.set(Spectrum_generator_settings::threshold_corrections_loop_order,
                1);
   settings.set(Spectrum_generator_settings::eft_matching_loop_order_up, 1);
   settings.set(Spectrum_generator_settings::eft_matching_loop_order_down, 1);
   settings.set(Spectrum_generator_settings::eft_higgs_index, higgs_index);
   settings.set(Spectrum_generator_settings::calculate_sm_masses, 1);
   settings.set(Spectrum_generator_settings::calculate_bsm_masses, 1);
   settings.set(Spectrum_generator_settings::loop_library, 0);

   const softsusy::QedQcd qedqcd;

   MSSMCPVEFTHiggs_spectrum_generator<Two_scale> spectrum_generator;
   spectrum_generator.set_settings(settings);
   spectrum_generator.run(qedqcd, make_input(p));

   const auto& problems = spectrum_generator.get_problems();
   BOOST_REQUIRE_MESSAGE(!problems.have_problem(),
                         problems.get_problem_string());

   const auto& sm = spectrum_generator.get_sm();
   const auto& model = spectrum_generator.get_model();
   const auto& sp = sm.get_physical();
   const auto& mp = model.get_physical();

   Result r;
   const auto add = [&r](const std::string& name, double value) {
      r.values.emplace_back(name, value);
   };

   add("Mh (EFT)", sp.Mhh);
   add("MFt (EFT)", sp.MFu(2));
   add("MFb (EFT)", sp.MFd(2));
   add("MVWp (EFT)", sp.MVWp);
   add("lambda (EFT, Q = MSUSY)", sm.get_Lambdax());
   add("|Yt| (EFT, Q = MSUSY)", std::abs(sm.get_Yu(2, 2)));
   add("|Yb| (EFT, Q = MSUSY)", std::abs(sm.get_Yd(2, 2)));
   add("g1 (BSM)", model.get_g1());
   add("g2 (BSM)", model.get_g2());
   add("g3 (BSM)", model.get_g3());
   add("|Yt| (BSM)", std::abs(model.get_Yu(2, 2)));
   add("|Yb| (BSM)", std::abs(model.get_Yd(2, 2)));
   add("|Ytau| (BSM)", std::abs(model.get_Ye(2, 2)));
   add("MGlu", mp.MGlu);
   for (int i = 0; i < 2; i++) {
      add("MCha(" + std::to_string(i) + ")", mp.MCha(i));
   }
   for (int i = 0; i < 4; i++) {
      add("MChi(" + std::to_string(i) + ")", mp.MChi(i));
   }
   for (int i = 1; i < 4; i++) {
      add("Mhh(" + std::to_string(i) + ")", mp.Mhh(i));
   }
   add("MHpm(1)", mp.MHpm(1));
   for (int i = 0; i < 6; i++) {
      add("MSu(" + std::to_string(i) + ")", mp.MSu(i));
      add("MSd(" + std::to_string(i) + ")", mp.MSd(i));
      add("MSe(" + std::to_string(i) + ")", mp.MSe(i));
   }

   r.BMu = model.get_BMu();
   r.Yt = model.get_Yu(2, 2);

   return r;
}

double rel_diff(double a, double b)
{
   return std::abs(a - b) / std::max(std::abs(a), std::abs(b));
}

/// checks that all quantities agree within the relative tolerance eps
void compare(const Result& a, const Result& b, double eps)
{
   BOOST_REQUIRE_EQUAL(a.values.size(), b.values.size());

   for (std::size_t i = 0; i < a.values.size(); i++) {
      const auto& [name, va] = a.values[i];
      const double vb = b.values[i].second;
      const double diff = rel_diff(va, vb);
      BOOST_TEST_MESSAGE(name << ": " << va << " vs " << vb << " (rel. diff. "
                              << diff << ")");
      BOOST_CHECK_MESSAGE(diff <= eps, name << ": " << va << " vs " << vb
                                            << " (rel. diff. " << diff << ")");
   }
}

/// largest relative difference of all quantities
double max_rel_diff(const Result& a, const Result& b)
{
   double max_diff = 0.;
   for (std::size_t i = 0; i < a.values.size(); i++) {
      max_diff =
         std::max(max_diff, rel_diff(a.values[i].second, b.values[i].second));
   }
   return max_diff;
}

constexpr double eps = 1e-6;

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_MSSMCPVEFTHiggs_R_rotation)
{
   Loop_library::set(0);

   const double phi = std::numbers::pi / 3.;
   const std::complex<double> e = std::polar(1., phi);

   Point pA; // phases on M_i and A, real mu
   pA.M1 *= e;
   pA.M2 *= e;
   pA.M3 *= e;
   pA.A *= e;

   Point pB; // R-rotated: real M_i and A, complex mu
   pB.mu *= e;

   const auto rA = run(pA);
   const auto rB = run(pB);
   const auto r0 = run(Point{}); // no phases

   // the phases must matter, otherwise the test is void
   BOOST_CHECK_GT(max_rel_diff(rA, r0), 1e-3);

   // B mu is invariant under the R rotation
   BOOST_CHECK_SMALL(std::abs(rA.BMu - rB.BMu), 1e-6 * std::abs(rA.BMu));

   compare(rA, rB, eps);
}

BOOST_AUTO_TEST_CASE(test_MSSMCPVEFTHiggs_Hu_rephasing)
{
   Loop_library::set(0);

   const double alpha = 0.7;
   const std::complex<double> e = std::polar(1., alpha);
   const std::complex<double> eM = std::polar(1., 0.4);

   Point pA; // eta = alpha
   pA.M1 *= eM;
   pA.M2 *= eM;
   pA.M3 *= eM;
   pA.A *= eM;
   pA.eta = alpha;

   const auto rA = run(pA, 0);

   // eta = 0, mu -> mu e^{i alpha}, B mu -> B mu e^{i alpha}: the real
   // part of B mu is given by mA2Input, its imaginary part by the EWSB
   Point pB = pA;
   pB.eta = 0.;
   pB.mu *= e;
   pB.mA2 = (rA.BMu * e).real() * (tan_beta + 1. / tan_beta);

   const auto rB = run(pB, 0);

   BOOST_TEST_MESSAGE("B mu: " << rA.BMu << " (eta = " << alpha << "), "
                               << rB.BMu << " (eta = 0)");
   BOOST_CHECK_SMALL(std::abs(rA.BMu * e - rB.BMu), 1e-6 * std::abs(rB.BMu));

   // the matching gives a real up-quark mass matrix, Yu exp(i eta) vu,
   // so Yu is complex for eta != 0, otherwise the test is void
   BOOST_TEST_MESSAGE("Yt: " << rA.Yt << " (eta = " << alpha << "), " << rB.Yt
                             << " (eta = 0)");
   BOOST_CHECK_SMALL(std::arg(rA.Yt) + alpha, 1e-12);
   BOOST_CHECK_SMALL(std::arg(rB.Yt), 1e-12);

   compare(rA, rB, eps);
}
