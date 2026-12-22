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

// Leptoquark vertex and wave-function corrections to muon decay in the
// weak mixing angle calculation (delta_VB of Delta r): with only a
// top-muon coupling y of the S3 leptoquark (mass M), the BSM part of
// delta_VB is the q^2 = 0 limit of the correction to the W-muon-neutrino
// coupling of Arnan, Becirevic, Mescia, Sumensari, JHEP 02 (2019) 109
// [arXiv:1901.06315], Eq. (36):
//
//    delta h = N_c |y|^2 x_t (x_t - 1 + (x_t - 2) log x_t)
//              / (64 pi^2 (x_t - 1)^2),
//
// x_t = m_t^2/M^2, m_b = 0 (a finite m_b adds O(m_b^2/m_t^2)). The colour
// factor N_c = 3 was missing before.

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_S3_delta_vb

#include <boost/test/unit_test.hpp>

#include "S3_mass_eigenstates.hpp"
#include "ew_input.hpp"
#include "wrappers.hpp"

#include <Eigen/Core>

#include <cmath>
#include <numbers>

#define private public

#include "S3_weinberg_angle.hpp"

using namespace flexiblesusy;

namespace
{

/// leptoquark mass M and top-muon coupling y
struct Leptoquark {
   double M{};
   double y{};
};

/// S3 at Q = M_Z with diagonal Yukawas and the leptoquark coupling y
/// between the third quark doublet and the second lepton doublet
S3_mass_eigenstates make_model(const Leptoquark& lq)
{
   S3_mass_eigenstates m;
   m.set_scale(Electroweak_constants::MZ);
   m.set_loops(1);
   m.set_g1(0.4626);
   m.set_g2(0.6511);
   m.set_g3(1.2149);
   m.set_Lambdax(0.26);
   m.set_v(246.2);
   m.set_mu2(-7800.);

   const double s2 = std::numbers::sqrt2 / 246.2;
   Eigen::Matrix<double, 3, 3> Yu = Eigen::Matrix<double, 3, 3>::Zero();
   Eigen::Matrix<double, 3, 3> Yd = Eigen::Matrix<double, 3, 3>::Zero();
   Eigen::Matrix<double, 3, 3> Ye = Eigen::Matrix<double, 3, 3>::Zero();
   Yu.diagonal() << 0.0013 * s2, 0.62 * s2, 165. * s2;
   Yd.diagonal() << 0.0028 * s2, 0.055 * s2,
      1e-3 * s2; // m_b ~ 0, as in Eq. (36)
   Ye.diagonal() << 0.000487 * s2, 0.1027 * s2, 1.746 * s2;
   m.set_Yu(Yu);
   m.set_Yd(Yd);
   m.set_Ye(Ye);

   Eigen::Matrix<double, 3, 3> YS3L = Eigen::Matrix<double, 3, 3>::Zero();
   YS3L(2, 1) = lq.y;
   m.set_YS3L(YS3L);
   m.set_mS3(lq.M * lq.M);
   m.set_lambdaS3(0.);
   m.set_lambdaHS3(0.); // degenerate leptoquark components

   m.calculate_DRbar_masses();

   return m;
}

/// BSM part of delta_VB
double delta_vb_bsm(const S3_mass_eigenstates& m)
{
   S3_weinberg_angle::Parameters pars;
   pars.fermi_constant = Electroweak_constants::gfermi;
   pars.mw_pole = Electroweak_constants::MW;
   pars.mz_pole = Electroweak_constants::MZ;
   pars.mt_pole = Electroweak_constants::PMTOP;
   pars.alpha_s = 0.1080;

   const S3_weinberg_angle wa(&m, pars);
   const double sin_theta_w = 0.48;

   return wa.calculate_delta_vb_bsm(sin_theta_w,
                                    wa.calculate_delta_vb_bsm_terms());
}

/// q^2 = 0 limit of Eq. (36) of arXiv:1901.06315
double delta_h(double mt, const Leptoquark& lq)
{
   const double x = Sqr(mt / lq.M);
   const double nc = 3.;
   return nc * Sqr(lq.y) * x * (x - 1. + (x - 2.) * std::log(x)) /
          (64. * Sqr(std::numbers::pi) * Sqr(x - 1.));
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_leptoquark_top_muon_vertex)
{
   for (const double M : {300., 1000., 3000.}) {
      for (const double y : {0.5, 1.0}) {
         const auto m0 = make_model({.M = M, .y = 0.});
         const auto m = make_model({.M = M, .y = y});
         const double mt = m.get_MFu(2);

         BOOST_TEST_MESSAGE("M = " << M << ", y = " << y << ", m_t = " << mt
                                   << ": delta_VB = " << delta_vb_bsm(m)
                                   << ", delta h = "
                                   << delta_h(mt, {.M = M, .y = y}));

         BOOST_CHECK_SMALL(delta_vb_bsm(m0), 1e-16);
         BOOST_CHECK_CLOSE_FRACTION(delta_vb_bsm(m),
                                    delta_h(mt, {.M = M, .y = y}), 1e-9);
      }
   }
}
