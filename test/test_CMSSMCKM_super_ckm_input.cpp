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

// The soft-breaking inputs of CMSSMCKM are given in the super-CKM
// basis of SLHA2 (CKM matrix in the PDG convention), which is the
// basis of the SLHA output: converting the model to SLHA right after
// the high-scale constraint must give back the input (issue #940).
// The quark and lepton fields of the Yukawa couplings are rephased
// arbitrarily, which must change neither the CKM matrix nor the
// result.  The inputs are complex, with the imaginary parts read from
// the SLHA2 blocks IMMSQ2IN, IMTUIN, ... (bug: they were ignored).

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_CMSSMCKM_super_ckm_input

#include <boost/test/unit_test.hpp>

#include "CMSSMCKM_input_parameters.hpp"
#include "CMSSMCKM_model_slha.hpp"
#include "CMSSMCKM_slha_io.hpp"
#include "CMSSMCKM_two_scale_high_scale_constraint.hpp"
#include "CMSSMCKM_two_scale_model.hpp"
#include "ckm.hpp"

#include <Eigen/Core>

#include <cmath>
#include <complex>
#include <numbers>
#include <sstream>

using namespace flexiblesusy;

namespace
{

using Mat3 = Eigen::Matrix<double, 3, 3>;
using CMat3 = Eigen::Matrix<std::complex<double>, 3, 3>;

/// diagonal matrix of phases exp(i a_k)
CMat3 phases(double a1, double a2, double a3)
{
   CMat3 p(CMat3::Zero());
   p(0, 0) = std::polar(1.0, a1);
   p(1, 1) = std::polar(1.0, a2);
   p(2, 2) = std::polar(1.0, a3);
   return p;
}

CMSSMCKM_input_parameters make_input()
{
   CMSSMCKM_input_parameters input;

   // hermitian soft squared masses (real part symmetric, imaginary
   // part antisymmetric) with off-diagonal elements of both signs
   Mat3 m2;
   m2 << 4.0e6, 8.0e5, -3.0e5, 8.0e5, 3.0e6, 6.0e5, -3.0e5, 6.0e5, 2.0e6;
   Mat3 im2;
   im2 << 0., 2.0e5, -4.0e5, -2.0e5, 0., 1.0e5, 4.0e5, -1.0e5, 0.;

   input.mq2Input = m2;
   input.mu2Input = 0.9 * m2;
   input.md2Input = 1.1 * m2;
   input.ml2Input = 0.8 * m2;
   input.me2Input = 1.2 * m2;
   input.Immq2Input = im2;
   input.Immu2Input = -0.7 * im2;
   input.Immd2Input = 1.3 * im2;
   input.Imml2Input = 0.6 * im2;
   input.Imme2Input = -1.1 * im2;

   Mat3 t;
   t << 10., -200., 30., 40., 500., -60., -70., 80., 900.;
   Mat3 it;
   it << -50., 20., 300., 60., -400., 10., 90., -30., 700.;

   input.TYuInput = t;
   input.TYdInput = 0.5 * t;
   input.TYeInput = -0.3 * t;
   input.ImTYuInput = it;
   input.ImTYdInput = -0.4 * it;
   input.ImTYeInput = 0.2 * it;

   input.mHd2IN = 1.0e6;
   input.mHu2IN = 1.5e6;
   input.MassBInput = 500.;
   input.MassWBInput = 1000.;
   input.MassGInput = 2500.;

   return input;
}

CMat3 make_ckm()
{
   CKM_parameters ckm;
   ckm.set_from_wolfenstein(0.2272, 0.818, 0.221, 0.34);
   return ckm.get_complex_ckm();
}

/// Yukawa couplings Yu = diag(yu) V, Yd = diag(yd), Ye = diag(ye) in
/// the convention of the model (Y = ZR^T diag ZL), with the fields
/// rephased by the given phase matrices
void set_yukawas(CMSSMCKM<Two_scale>& model, const CMat3& rq, const CMat3& ru,
                 const CMat3& rd, const CMat3& rl, const CMat3& re)
{
   const Eigen::Vector3d yu(1.0e-5, 3.5e-3, 0.95);
   const Eigen::Vector3d yd(1.4e-4, 2.7e-3, 0.13);
   const Eigen::Vector3d ye(2.9e-5, 6.0e-3, 0.10);

   const CMat3 Yu =
      ru * yu.cast<std::complex<double>>().asDiagonal() * make_ckm() * rq;
   const CMat3 Yd = rd * yd.cast<std::complex<double>>().asDiagonal() * rq;
   const CMat3 Ye = re * ye.cast<std::complex<double>>().asDiagonal() * rl;

   model.set_Yu(Yu);
   model.set_Yd(Yd);
   model.set_Ye(Ye);
}

CMSSMCKM<Two_scale> make_model(const CMat3& rq, const CMat3& ru,
                               const CMat3& rd, const CMat3& rl,
                               const CMat3& re)
{
   const double g1 = 0.70;
   const double g2 = 0.65;
   const double g3 = 0.95;
   const double tan_beta = 10.;
   const double vev = 246.;

   CMSSMCKM<Two_scale> model;
   model.set_input_parameters(make_input());
   model.set_scale(2.0e16);
   model.set_g1(g1);
   model.set_g2(g2);
   model.set_g3(g3);
   model.set_vd(vev * std::cos(std::atan(tan_beta)));
   model.set_vu(vev * std::sin(std::atan(tan_beta)));
   model.set_Mu(800.);
   model.set_BMu(1.0e5);
   set_yukawas(model, rq, ru, rd, rl, re);

   return model;
}

/// complex matrix re + i im
CMat3 cplx(const Mat3& re, const Mat3& im)
{
   return re.cast<std::complex<double>>() +
          std::complex<double>(0., 1.) * im.cast<std::complex<double>>();
}

/// largest absolute difference relative to the largest element of b
double max_rel_diff(const CMat3& a, const CMat3& b)
{
   return (a - b).cwiseAbs().maxCoeff() / b.cwiseAbs().maxCoeff();
}

void check_round_trip(const CMat3& rq, const CMat3& ru, const CMat3& rd,
                      const CMat3& rl, const CMat3& re)
{
   auto model = make_model(rq, ru, rd, rl, re);
   const auto input = make_input();

   CMSSMCKM_high_scale_constraint<Two_scale> constraint(&model);
   constraint.apply();

   const bool convert_masses_to_slha = false;
   const CMSSMCKM_slha slha(model, convert_masses_to_slha);

   const double eps = 1e-12;

   BOOST_CHECK_LT(max_rel_diff(slha.get_ckm_matrix(), make_ckm()), eps);

   BOOST_CHECK_LT(
      max_rel_diff(slha.get_mq2_slha(), cplx(input.mq2Input, input.Immq2Input)),
      eps);
   BOOST_CHECK_LT(
      max_rel_diff(slha.get_mu2_slha(), cplx(input.mu2Input, input.Immu2Input)),
      eps);
   BOOST_CHECK_LT(
      max_rel_diff(slha.get_md2_slha(), cplx(input.md2Input, input.Immd2Input)),
      eps);
   BOOST_CHECK_LT(
      max_rel_diff(slha.get_ml2_slha(), cplx(input.ml2Input, input.Imml2Input)),
      eps);
   BOOST_CHECK_LT(
      max_rel_diff(slha.get_me2_slha(), cplx(input.me2Input, input.Imme2Input)),
      eps);

   BOOST_CHECK_LT(
      max_rel_diff(slha.get_TYu_slha(), cplx(input.TYuInput, input.ImTYuInput)),
      eps);
   BOOST_CHECK_LT(
      max_rel_diff(slha.get_TYd_slha(), cplx(input.TYdInput, input.ImTYdInput)),
      eps);
   BOOST_CHECK_LT(
      max_rel_diff(slha.get_TYe_slha(), cplx(input.TYeInput, input.ImTYeInput)),
      eps);
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_round_trip_unit_phases)
{
   const CMat3 one = phases(0., 0., 0.);
   check_round_trip(one, one, one, one, one);
}

BOOST_AUTO_TEST_CASE(test_round_trip_rephased_fields)
{
   check_round_trip(phases(0.3, -1.2, 2.5),  // q_L
                    phases(-0.7, 1.9, 0.4),  // u_R
                    phases(2.2, -0.1, -2.9), // d_R
                    phases(1.1, 3.0, -0.5),  // l_L
                    phases(-1.6, 0.8, 2.0)); // e_R
}

BOOST_AUTO_TEST_CASE(test_round_trip_sign_flips)
{
   // real rephasings (signs), as an SVD may return them
   check_round_trip(phases(0., std::numbers::pi, 0.),
                    phases(std::numbers::pi, 0., 0.),
                    phases(0., 0., std::numbers::pi),
                    phases(0., std::numbers::pi, std::numbers::pi),
                    phases(std::numbers::pi, 0., std::numbers::pi));
}

BOOST_AUTO_TEST_CASE(test_read_imaginary_input_blocks)
{
   // the imaginary parts of complex inputs are read from the SLHA2
   // blocks IM<block>IN; a missing block means a real input
   std::istringstream slha("Block MSQ2IN\n"
                           "    1  2   8.0e5\n"
                           "Block IMMSQ2IN\n"
                           "    1  2   2.0e5\n"
                           "    2  1  -2.0e5\n"
                           "Block IMTUIN\n"
                           "    3  3   700.\n");

   CMSSMCKM_slha_io slha_io;
   slha_io.read_from_stream(slha);
   CMSSMCKM_input_parameters input;
   slha_io.fill(input);

   BOOST_CHECK_EQUAL(input.mq2Input(0, 1), 8.0e5);
   BOOST_CHECK_EQUAL(input.Immq2Input(0, 1), 2.0e5);
   BOOST_CHECK_EQUAL(input.Immq2Input(1, 0), -2.0e5);
   BOOST_CHECK_EQUAL(input.ImTYuInput(2, 2), 700.);
   BOOST_CHECK_EQUAL(input.ImTYdInput.cwiseAbs().maxCoeff(), 0.);
   BOOST_CHECK_EQUAL(input.Imme2Input.cwiseAbs().maxCoeff(), 0.);
}
