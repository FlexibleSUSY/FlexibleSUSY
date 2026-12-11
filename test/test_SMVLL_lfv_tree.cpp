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
 * Tree-level lepton flavour violation in SMVLL (SM + vector-like lepton
 * doublet L4 and singlet E4): mu -> 3e, tau -> 3mu and mu -> e conversion
 * in Al through Z exchange, against an independent calculation.
 *
 * The test builds the 5x5 charged-lepton mass matrix from the DR-bar
 * parameters (rows eL1..3, eL4, eL5 = E4b; columns eR1..3, eR4 from the
 * doublet L4b, eR5 = E4), diagonalizes it itself, M = U diag(m) V^T,
 * and obtains the Z couplings (in units of g/cos(theta_W)) in the mass
 * basis,
 *
 *   gL = U^T T3_L U + s_W^2,  T3_L = diag(-1/2, -1/2, -1/2, -1/2, 0),
 *   gR = V^T T3_R V + s_W^2,  T3_R = diag(0, 0, 0, -1/2, 0),
 *
 * whose off-diagonal elements come from the mixing of the SM leptons with
 * E4 (left-handed) and L4 (right-handed).  With (g/c_W)^2/M_Z^2 = 4/v^2,
 * Z exchange gives L = -C_XY (ebar gamma P_X mu)(ebar gamma P_Y e) with
 * C_XY = 4/v^2 gX(e,mu) gY(e,e), and
 *
 *   Gamma(mu -> 3e) = m_mu^5/(1536 pi^3) [2 (|C_LL|^2 + |C_RR|^2)
 *                                         + |C_LR|^2 + |C_RL|^2]
 *
 * (Kuno, Okada [hep-ph/9909265], eq. (86)), and for mu -> e conversion
 * (Kitano, Koike, Okada [hep-ph/0203110]) the vector couplings
 * C_X(q) = 2/v^2 gX(e,mu) (T3_q - 2 Q_q s_W^2) to quarks,
 *
 *   omega = 4 |(2 C_X(u) + C_X(d)) V_p + (C_X(u) + 2 C_X(d)) V_n|^2,
 *
 * summed over X = L, R.  With lamVL = lamVLb = 0 the LFV Higgs couplings
 * are suppressed by the light lepton masses, so Higgs exchange is
 * negligible.  The lepton masses are neglected except in the prefactor.
 *
 * The model also has a field named FN (the vector-like neutrino), which
 * clashed with an FFV loop function before 2.9.1.
 */

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_SMVLL_lfv_tree

#include <boost/test/unit_test.hpp>

#include "SMVLL_input_parameters.hpp"
#include "SMVLL_slha_io.hpp"
#include "SMVLL_spectrum_generator.hpp"
#include "SMVLL_two_scale_spectrum_generator.hpp"
#include "observables/SMVLL_br_l_to_3l.hpp"
#include "observables/SMVLL_l_to_l_conversion.hpp"

#include "lowe.h"
#include "observables/l_to_l_conversion/settings.hpp"
#include "spectrum_generator_settings.hpp"
#include "two_scale_solver.hpp"
#include "wrappers.hpp"

#include <Eigen/Core>
#include <Eigen/SVD>

#include <cmath>
#include <numbers>

using namespace flexiblesusy;

namespace
{

// constants used by BrLTo3L and LToLConversion
constexpr double hbar = 6.582119569e-25; // GeV s
constexpr double muon_width = hbar / 2.1969811e-6;
constexpr double tau_width = hbar / 290.3e-15;
constexpr double capture_rate_Al = 0.7054e6 * hbar;

/// Z couplings of the charged leptons in the mass basis (light leptons
/// first), in units of g/cos(theta_W)
struct Z_couplings {
   Eigen::Matrix<double, 5, 5> gL, gR;
   double sw2 = 0;
};

template <class Model>
Z_couplings calculate_Z_couplings(const Model& model)
{
   const double r = model.get_v() / std::numbers::sqrt2;
   Eigen::Matrix<double, 5, 5> M = Eigen::Matrix<double, 5, 5>::Zero();
   M.topLeftCorner<3, 3>() = r * model.get_Ye().transpose();
   M.block<3, 1>(0, 4) = r * model.get_YVL();
   M.block<1, 3>(3, 0) = r * model.get_YVE().transpose();
   M(3, 3) = model.get_MVL();
   M(3, 4) = r * model.get_lamVL();
   M(4, 3) = r * model.get_lamVLb();
   M(4, 4) = model.get_MVE();

   const Eigen::JacobiSVD<Eigen::Matrix<double, 5, 5>> svd(
      M, Eigen::ComputeFullU | Eigen::ComputeFullV);
   // singular values in decreasing order: reverse, light leptons first
   const Eigen::Matrix<double, 5, 5> U = svd.matrixU().rowwise().reverse();
   const Eigen::Matrix<double, 5, 5> V = svd.matrixV().rowwise().reverse();

   const double gY2 = 0.6 * Sqr(model.get_g1()); // g1 is GUT-normalized
   const double sw2 = gY2 / (gY2 + Sqr(model.get_g2()));

   Eigen::Matrix<double, 5, 5> T3L = Eigen::Matrix<double, 5, 5>::Zero();
   T3L.diagonal() << -0.5, -0.5, -0.5, -0.5, 0.;
   Eigen::Matrix<double, 5, 5> T3R = Eigen::Matrix<double, 5, 5>::Zero();
   T3R(3, 3) = -0.5;

   const Eigen::Matrix<double, 5, 5> one =
      Eigen::Matrix<double, 5, 5>::Identity();

   return {.gL = U.transpose() * T3L * U + sw2 * one,
           .gR = V.transpose() * T3R * V + sw2 * one,
           .sw2 = sw2};
}

/// decay l_i -> l_j l_j lbar_j of a lepton with mass m
struct Lepton_decay {
   int i = 0, j = 0;
   double m = 0;
};

/// width of l_i -> l_j l_j lbar_j by Z exchange
double width_l_to_3l(const Z_couplings& z, double v, const Lepton_decay& d)
{
   const int i = d.i, j = d.j;
   const double n = 4 / Sqr(v);
   const double C_LL = n * z.gL(j, i) * z.gL(j, j);
   const double C_RR = n * z.gR(j, i) * z.gR(j, j);
   const double C_LR = n * z.gL(j, i) * z.gR(j, j);
   const double C_RL = n * z.gR(j, i) * z.gL(j, j);
   return std::pow(d.m, 5) / (1536 * std::pow(Pi, 3)) *
          (2 * (Sqr(C_LL) + Sqr(C_RR)) + Sqr(C_LR) + Sqr(C_RL));
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_lfv_tree_level_Z_exchange)
{
   SMVLL_slha_io slha_io;
   slha_io.read_from_file("test/data/SMVLL/lfv_tree.in");

   Spectrum_generator_settings settings;
   softsusy::QedQcd qedqcd;
   SMVLL_input_parameters input;
   LToLConversion_settings lto;
   slha_io.fill(settings);
   slha_io.fill(qedqcd);
   slha_io.fill(input);
   slha_io.fill(lto);

   SMVLL_spectrum_generator<Two_scale> spectrum_generator;
   spectrum_generator.set_settings(settings);
   spectrum_generator.run(qedqcd, input);
   BOOST_REQUIRE(!spectrum_generator.get_problems().have_problem());

   // the observables at the output scale, with tree-level DR-bar masses
   auto model = std::get<0>(spectrum_generator.get_models_slha());
   model.calculate_DRbar_masses();

   const auto z = calculate_Z_couplings(model);
   const double v = model.get_v();

   // mu -> 3e, tau -> 3mu
   const double br_mu =
      width_l_to_3l(z, v, {.i = 1, .j = 0, .m = qedqcd.displayPoleMmuon()}) /
      muon_width;
   const double br_tau =
      width_l_to_3l(z, v, {.i = 2, .j = 1, .m = qedqcd.displayPoleMtau()}) /
      tau_width;
   const double fs_mu =
      SMVLL_br_l_to_3l::calculate_Fe_to_FeFebarFe_for_All_0loop(
         1, 0, 0, model, qedqcd, false)(0)
         .real();
   const double fs_tau =
      SMVLL_br_l_to_3l::calculate_Fe_to_FeFebarFe_for_All_0loop(
         2, 1, 1, model, qedqcd, false)(0)
         .real();

   // mu -> e conversion in Al
   const double m_mu = qedqcd.displayPoleMmuon();
   const double m5o2 = std::pow(m_mu, 2.5);
   const double Vp = 0.0159 * m5o2, Vn = 0.0169 * m5o2;
   const double gV_u = 0.5 - 4. / 3 * z.sw2;
   const double gV_d = -0.5 + 2. / 3 * z.sw2;
   double omega = 0;
   for (const double g_emu : {z.gL(0, 1), z.gR(0, 1)}) {
      const double C_u = 2 / Sqr(v) * g_emu * gV_u;
      const double C_d = 2 / Sqr(v) * g_emu * gV_d;
      omega += 4 * Sqr((2 * C_u + C_d) * Vp + (C_u + 2 * C_d) * Vn);
   }
   const double cr = omega / capture_rate_Al;
   const double fs_cr = SMVLL_l_to_l_conversion::calculate_FeFe_forAll_0loop(
                           1, 0, SMVLL_l_to_l_conversion::Nucleus::Al, model,
                           lto, qedqcd, false)(0)
                           .real();

   BOOST_TEST_MESSAGE("BR(mu -> 3e):    FS = " << fs_mu << ", ref = " << br_mu);
   BOOST_TEST_MESSAGE("BR(tau -> 3mu):  FS = " << fs_tau
                                               << ", ref = " << br_tau);
   BOOST_TEST_MESSAGE("CR(mu -> e, Al): FS = " << fs_cr << ", ref = " << cr);

   BOOST_REQUIRE(br_mu > 1e-16);

   // agreement to < 3e-5: the rest is Higgs exchange and the lepton masses
   // neglected in the amplitudes
   BOOST_CHECK_CLOSE_FRACTION(fs_mu, br_mu, 1e-4);
   BOOST_CHECK_CLOSE_FRACTION(fs_tau, br_tau, 1e-4);
   BOOST_CHECK_CLOSE_FRACTION(fs_cr, cr, 1e-4);
}
