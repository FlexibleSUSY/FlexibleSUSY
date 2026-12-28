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
 * Tree-level mu -> 3e (BrLTo3L at loop level 0) in InertLFV, where the
 * inert doublet Hu = (Hu+, (H0 + i A0)/sqrt(2)) couples to the leptons
 * through -L = Xe_ij conj[Hu].l_i.e_j + h.c.  With
 * K = Xe^T, the neutral scalars give
 *
 *   -L = H0/sqrt(2) ebar (K P_L + K^+ P_R) e
 *        + i A0/sqrt(2) ebar (-K P_L + K^+ P_R) e,
 *
 * and their exchange the four-lepton operators
 * L = sum_XY C_XY (ebar P_X mu)(ebar P_Y e) with
 *
 *   C_LL = K_emu K_ee (1/M_H0^2 - 1/M_A0^2) / 2,
 *   C_LR = K_emu K^+_ee (1/M_H0^2 + 1/M_A0^2) / 2,
 *
 * and C_RR, C_RL with K <-> K^+.  These are the coefficients of the
 * t-channel diagram: the u-channel diagram is the second contraction of
 * the same operators.  With the Fierz identity
 * (ebar P_L mu)(ebar P_R e) = -1/2 (ebar gamma P_R e)(ebar gamma P_L mu),
 * Kuno and Okada [hep-ph/9909265], eq. (86), give
 *
 *   Gamma = m_mu^5 / (1536 pi^3)
 *           [ (|C_LL|^2 + |C_RR|^2)/8 + (|C_LR|^2 + |C_RL|^2)/4 ],
 *
 * neglecting the electron mass.  Before the fix, BrLTo3L added the
 * u-channel a second time (it is already contained in the tree-level
 * n-point functions), which gave twice these coefficients and 4 times
 * this width.
 *
 * Since BrLTo3L runs the coefficients from the scale of the model (here
 * M_Z) down to m_mu (#984), this formula holds for the coefficients at the
 * matching scale, which are compared with the analytic ones, while the BR
 * is larger by the QED running of the scalar operators.
 */

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_InertLFV_br_l_to_3l_tree

#include <boost/test/unit_test.hpp>

#include "InertLFV_input_parameters.hpp"
#include "InertLFV_slha_io.hpp"
#include "InertLFV_spectrum_generator.hpp"
#include "InertLFV_two_scale_spectrum_generator.hpp"
#include "observables/InertLFV_br_l_to_3l.hpp"

#include "lowe.h"
#include "spectrum_generator_settings.hpp"
#include "two_scale_solver.hpp"
#include "wrappers.hpp"

#include <cmath>
#include <complex>

using namespace flexiblesusy;

BOOST_AUTO_TEST_CASE(test_mu_to_3e_tree_level_scalar_exchange)
{
   InertLFV_slha_io slha_io;
   slha_io.read_from_file("test/data/InertLFV/mu_to_3e_tree.in");

   Spectrum_generator_settings settings;
   softsusy::QedQcd qedqcd;
   InertLFV_input_parameters input;
   slha_io.fill(settings);
   slha_io.fill(qedqcd);
   slha_io.fill(input);

   InertLFV_spectrum_generator<Two_scale> spectrum_generator;
   spectrum_generator.set_settings(settings);
   spectrum_generator.run(qedqcd, input);
   BOOST_REQUIRE(!spectrum_generator.get_problems().have_problem());

   // tree-level DR-bar masses, as BrLTo3L uses them (the model has no RG
   // running, FSRGELoopOrder = 0, so the scale doesn't matter)
   auto model = std::get<0>(spectrum_generator.get_models_slha());
   model.calculate_DRbar_masses();

   const auto res =
      InertLFV_br_l_to_3l::calculate_Fe_to_FeFebarFe_for_All_0loop(
         1, 0, 0, model, qedqcd, false);

   // lepton generations: e = 0, mu = 1; K = Xe^T, Kd = K^+
   const double K_emu = model.get_Xe(1, 0);
   const double K_ee = model.get_Xe(0, 0);
   const double Kd_emu = model.get_Xe(0, 1);
   const double Kd_ee = model.get_Xe(0, 0);
   const double iH = 1 / Sqr(model.get_MH0());
   const double iA = 1 / Sqr(model.get_MA0());

   const double C_LL = 0.5 * K_emu * K_ee * (iH - iA);
   const double C_RR = 0.5 * Kd_emu * Kd_ee * (iH - iA);
   const double C_LR = 0.5 * K_emu * Kd_ee * (iH + iA);
   const double C_RL = 0.5 * Kd_emu * K_ee * (iH + iA);

   // the point must test both kinds of operators
   BOOST_REQUIRE(std::abs(C_LL) > 1e-3 * std::abs(C_LR));

   const double m_mu = qedqcd.displayPoleMmuon();
   const double width =
      std::pow(m_mu, 5) / (1536 * std::pow(Pi, 3)) *
      ((Sqr(C_LL) + Sqr(C_RR)) / 8 + (Sqr(C_LR) + Sqr(C_RL)) / 4);
   // muon width of BrLTo3L (PDG lifetime)
   const double muon_width = 6.582119569e-25 / 2.1969811e-6;
   const double br = width / muon_width;

   BOOST_TEST_MESSAGE("BR(mu -> 3e): FS = " << res(0).real()
                                            << ", without running = " << br);
   // The running from M_Z to m_mu raises the BR by 9.3%: flavio 2.6.1 gives
   // +6.7% from M_Z to 1 GeV with the same coefficients, the rest is the QED
   // running below 1 GeV, which flavio doesn't do.
   BOOST_CHECK_CLOSE_FRACTION(res(0).real() / br, 1.0931946335, 1e-8);

   // Wilson coefficients after the Fierz rearrangement of BrLTo3L:
   // res(3 + i) = C[i], i = SLL, SLR, SRL, SRR, VLL, VLR, VRL, VRR, TLL, TRR;
   // the scalar LR operators appear as vector operators with -C/2
   const double S2 = std::norm(res(3)) + std::norm(res(6));
   const double V2 = std::norm(res(8)) + std::norm(res(9));
   BOOST_CHECK_CLOSE_FRACTION(S2, Sqr(C_LL) + Sqr(C_RR), 1e-10);
   BOOST_CHECK_CLOSE_FRACTION(V2, (Sqr(C_LR) + Sqr(C_RL)) / 4, 1e-10);
   // no other operators
   for (const int i : {4, 5, 7, 10, 11, 12}) {
      BOOST_CHECK_SMALL(std::abs(res(i)), 1e-12 * std::abs(C_LR));
   }
}
