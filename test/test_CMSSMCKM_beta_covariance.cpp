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

// Checks that the 1-, 2- and 3-loop beta functions of the complex MSSM
// (CMSSMCKM) are covariant under flavour rotations of the quark and
// lepton superfields, at a point with complex flavour-violating Yukawa
// couplings, trilinears and soft masses (mu, B mu and the gaugino masses
// are real in CMSSMCKM):
//
//    Y  -> V_R^T Y V_L,   T  -> V_R^T T V_L,
//    mq2 -> V_q^dagger mq2 V_q,   ml2 -> V_l^dagger ml2 V_l,
//    mu2 -> V_u^T mu2 V_u^*,   md2, me2 alike,
//
// (the conventions of the high-scale constraint of CMSSMCKM), under
// which the scalar parameters must not change.  The 2-loop trace that
// SARAH writes for the soft masses (Tr3[1]) used to contain the
// conjugated soft masses, which broke the covariance at 2 loops.

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_CMSSMCKM_beta_covariance

#include <boost/test/unit_test.hpp>

#include "CMSSMCKM_soft_parameters.hpp"

#include <Eigen/Core>
#include <Eigen/QR>

#include <algorithm>
#include <cmath>
#include <complex>
#include <random>

using namespace flexiblesusy;

namespace
{

using CM = Eigen::Matrix<std::complex<double>, 3, 3>;
using Params = CMSSMCKM_soft_parameters;

/// random matrices
class Random
{
public:
   CM matrix(double scale)
   {
      CM m;
      for (int i = 0; i < 3; i++) {
         for (int k = 0; k < 3; k++) {
            m(i, k) = scale * std::complex<double>(normal(rng), normal(rng));
         }
      }
      return m;
   }

   CM hermitian(double scale)
   {
      const CM a = matrix(scale);
      return a + a.adjoint();
   }

   CM unitary() { return Eigen::HouseholderQR<CM>(matrix(1.)).householderQ(); }

   CM phases()
   {
      CM m = CM::Zero();
      for (int i = 0; i < 3; i++) {
         m(i, i) = std::polar(1., 3. * normal(rng));
      }
      return m;
   }

private:
   // fixed seed, so that the test is reproducible
   // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
   std::mt19937 rng{42};
   std::normal_distribution<double> normal;
};

struct Rotation {
   CM Vq, Vu, Vd, Vl, Ve;
};

CM rot_yukawa(const CM& vR, const CM& y, const CM& vL)
{
   return vR.transpose() * y * vL;
}
CM rot_left(const CM& v, const CM& m2) { return v.adjoint() * m2 * v; }
CM rot_right(const CM& v, const CM& m2)
{
   return v.transpose() * m2 * v.conjugate();
}

Params rotate(const Params& p, const Rotation& r)
{
   Params q = p;
   q.set_Yu(rot_yukawa(r.Vu, p.get_Yu(), r.Vq));
   q.set_Yd(rot_yukawa(r.Vd, p.get_Yd(), r.Vq));
   q.set_Ye(rot_yukawa(r.Ve, p.get_Ye(), r.Vl));
   q.set_TYu(rot_yukawa(r.Vu, p.get_TYu(), r.Vq));
   q.set_TYd(rot_yukawa(r.Vd, p.get_TYd(), r.Vq));
   q.set_TYe(rot_yukawa(r.Ve, p.get_TYe(), r.Vl));
   q.set_mq2(rot_left(r.Vq, p.get_mq2()));
   q.set_ml2(rot_left(r.Vl, p.get_ml2()));
   q.set_mu2(rot_right(r.Vu, p.get_mu2()));
   q.set_md2(rot_right(r.Vd, p.get_md2()));
   q.set_me2(rot_right(r.Ve, p.get_me2()));
   return q;
}

/// beta function contribution of exactly the given loop order
Params beta_at_loop(Params p, int loops)
{
   p.set_loops(loops);
   const Eigen::ArrayXd b = p.calc_beta().get();
   p.set_loops(loops - 1);
   const Eigen::ArrayXd b_lower =
      loops > 1 ? p.calc_beta().get() : Eigen::ArrayXd::Zero(b.size());
   Params result;
   result.set(b - b_lower);
   return result;
}

double rel_diff(const CM& a, const CM& b)
{
   return (a - b).norm() / std::max(a.norm(), 1e-300);
}

double rel_diff(double a, double b)
{
   return std::abs(a - b) / std::max(std::abs(a), 1e-300);
}

void check_covariance(const Params& p, const Rotation& r, int loops)
{
   const double eps = 1e-12;
   const Params b = beta_at_loop(p, loops);
   const Params b_rot = beta_at_loop(rotate(p, r), loops);
   const Params b_expected = rotate(b, r);

   BOOST_TEST_CONTEXT(loops << "-loop beta functions")
   {
      BOOST_CHECK_LT(rel_diff(b_expected.get_Yu(), b_rot.get_Yu()), eps);
      BOOST_CHECK_LT(rel_diff(b_expected.get_Yd(), b_rot.get_Yd()), eps);
      BOOST_CHECK_LT(rel_diff(b_expected.get_Ye(), b_rot.get_Ye()), eps);
      BOOST_CHECK_LT(rel_diff(b_expected.get_TYu(), b_rot.get_TYu()), eps);
      BOOST_CHECK_LT(rel_diff(b_expected.get_TYd(), b_rot.get_TYd()), eps);
      BOOST_CHECK_LT(rel_diff(b_expected.get_TYe(), b_rot.get_TYe()), eps);
      BOOST_CHECK_LT(rel_diff(b_expected.get_mq2(), b_rot.get_mq2()), eps);
      BOOST_CHECK_LT(rel_diff(b_expected.get_ml2(), b_rot.get_ml2()), eps);
      BOOST_CHECK_LT(rel_diff(b_expected.get_mu2(), b_rot.get_mu2()), eps);
      BOOST_CHECK_LT(rel_diff(b_expected.get_md2(), b_rot.get_md2()), eps);
      BOOST_CHECK_LT(rel_diff(b_expected.get_me2(), b_rot.get_me2()), eps);
      BOOST_CHECK_LT(rel_diff(b.get_mHd2(), b_rot.get_mHd2()), eps);
      BOOST_CHECK_LT(rel_diff(b.get_mHu2(), b_rot.get_mHu2()), eps);
      BOOST_CHECK_LT(rel_diff(b.get_BMu(), b_rot.get_BMu()), eps);
      BOOST_CHECK_LT(rel_diff(b.get_Mu(), b_rot.get_Mu()), eps);
      BOOST_CHECK_LT(rel_diff(b.get_MassB(), b_rot.get_MassB()), eps);
      BOOST_CHECK_LT(rel_diff(b.get_MassG(), b_rot.get_MassG()), eps);
      BOOST_CHECK_LT(rel_diff(b.get_g1(), b_rot.get_g1()), eps);
      BOOST_CHECK_LT(rel_diff(b.get_g3(), b_rot.get_g3()), eps);
   }
}

Params make_point(Random& rnd)
{
   Params p;
   p.set_scale(1000.);
   p.set_thresholds(3);
   p.set_g1(0.6);
   p.set_g2(0.64);
   p.set_g3(1.0);
   p.set_vd(24.);
   p.set_vu(240.);
   p.set_Mu(700.);
   p.set_BMu(5e4);
   p.set_mHd2(4e5);
   p.set_mHu2(-5e5);
   p.set_MassB(210.);
   p.set_MassWB(400.);
   p.set_MassG(1100.);
   p.set_Yu(rnd.matrix(0.3));
   p.set_Yd(rnd.matrix(0.1));
   p.set_Ye(rnd.matrix(0.1));
   p.set_TYu(rnd.matrix(300.));
   p.set_TYd(rnd.matrix(100.));
   p.set_TYe(rnd.matrix(50.));
   p.set_mq2(rnd.hermitian(3e5));
   p.set_ml2(rnd.hermitian(1e5));
   p.set_md2(rnd.hermitian(3e5));
   p.set_mu2(rnd.hermitian(3e5));
   p.set_me2(rnd.hermitian(1e5));
   return p;
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_rephasing_covariance)
{
   Random rnd;
   const Params p = make_point(rnd);
   const Rotation r{
      .Vq = rnd.phases(),
      .Vu = rnd.phases(),
      .Vd = rnd.phases(),
      .Vl = rnd.phases(),
      .Ve = rnd.phases(),
   };

   for (int loops = 1; loops <= 3; loops++) {
      check_covariance(p, r, loops);
   }
}

BOOST_AUTO_TEST_CASE(test_flavour_rotation_covariance)
{
   Random rnd;
   const Params p = make_point(rnd);
   const Rotation r{
      .Vq = rnd.unitary(),
      .Vu = rnd.unitary(),
      .Vd = rnd.unitary(),
      .Vl = rnd.unitary(),
      .Ve = rnd.unitary(),
   };

   for (int loops = 1; loops <= 3; loops++) {
      check_covariance(p, r, loops);
   }
}
