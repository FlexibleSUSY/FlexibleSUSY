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

// The SLHA output of CMSSMCKM gives the Yukawa couplings, trilinear
// couplings, soft-breaking squared masses and sfermion mixings in the
// super-CKM basis, together with the CKM matrix.  Reading the output
// back with CMSSMCKM_slha_io::fill() must give a model with the same
// physics: the same DR-bar masses, CKM matrix and SLHA parameters,
// and sfermion mixings that diagonalize the mass matrices of the read
// parameters.

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_CMSSMCKM_slha_fill

#include <boost/test/unit_test.hpp>

#include "CMSSMCKM_mass_eigenstates.hpp"
#include "CMSSMCKM_model_slha.hpp"
#include "CMSSMCKM_slha_io.hpp"
#include "ckm.hpp"
#include "slha_io.hpp"

#include <Eigen/Core>

#include <cmath>
#include <complex>
#include <sstream>

using namespace flexiblesusy;

namespace
{

using Mat3 = Eigen::Matrix<double, 3, 3>;
using CMat3 = Eigen::Matrix<std::complex<double>, 3, 3>;

CMat3 make_ckm()
{
   CKM_parameters ckm;
   ckm.set_from_wolfenstein(0.2272, 0.818, 0.221, 0.34);
   return ckm.get_complex_ckm();
}

/// unitary matrix from the CKM parametrization with large angles and phases
CMat3 make_rotation(const CKM_parameters& p) { return p.get_complex_ckm(); }

/// model at the SUSY scale in a generic interaction basis: neither Yu
/// nor Yd is diagonal, all soft-breaking parameters mix flavours
CMSSMCKM_mass_eigenstates make_model()
{
   const double tan_beta = 10.;
   const double vev = 246.;

   CMSSMCKM_mass_eigenstates model;
   model.set_scale(1000.);
   model.set_g1(0.47);
   model.set_g2(0.64);
   model.set_g3(1.03);
   model.set_vd(vev * std::cos(std::atan(tan_beta)));
   model.set_vu(vev * std::sin(std::atan(tan_beta)));
   model.set_Mu(800.);
   model.set_BMu(5.0e4);
   model.set_MassB(300.);
   model.set_MassWB(600.);
   model.set_MassG(1800.);
   model.set_mHd2(4.0e5);
   model.set_mHu2(-5.0e5);

   // rotations of the fields from the super-CKM basis
   const CMat3 wq = make_rotation(
      {.theta_12 = 0.3, .theta_13 = 0.2, .theta_23 = 0.5, .delta = 1.0});
   const CMat3 wu = make_rotation(
      {.theta_12 = 0.4, .theta_13 = 0.1, .theta_23 = 0.2, .delta = -0.7});
   const CMat3 wd = make_rotation(
      {.theta_12 = 0.2, .theta_13 = 0.3, .theta_23 = 0.1, .delta = 2.1});
   const CMat3 wl = make_rotation(
      {.theta_12 = 0.5, .theta_13 = 0.2, .theta_23 = 0.3, .delta = 0.4});
   const CMat3 we = make_rotation(
      {.theta_12 = 0.1, .theta_13 = 0.4, .theta_23 = 0.6, .delta = -1.3});

   const Eigen::Vector3d yu(7.0e-6, 3.5e-3, 0.85);
   const Eigen::Vector3d yd(1.4e-4, 2.7e-3, 0.13);
   const Eigen::Vector3d ye(2.9e-5, 6.0e-3, 0.10);

   // Y = vR^T diag(y) vL
   model.set_Yu(wu.transpose() * yu.cast<std::complex<double>>().asDiagonal() *
                make_ckm() * wq);
   model.set_Yd(wd.transpose() * yd.cast<std::complex<double>>().asDiagonal() *
                wq);
   model.set_Ye(we.transpose() * ye.cast<std::complex<double>>().asDiagonal() *
                wl);

   Mat3 m2;
   m2 << 1.6e6, 2.0e5, -1.0e5, 2.0e5, 1.2e6, 1.5e5, -1.0e5, 1.5e5, 0.8e6;

   model.set_mq2(m2.cast<std::complex<double>>());
   model.set_mu2(0.9 * m2.cast<std::complex<double>>());
   model.set_md2(1.1 * m2.cast<std::complex<double>>());
   model.set_ml2(0.5 * m2.cast<std::complex<double>>());
   model.set_me2(0.4 * m2.cast<std::complex<double>>());

   CMat3 t;
   t << std::complex<double>(10., 5.), -200., 30., 40., 500., -60., -70.,
      std::complex<double>(80., -20.), -900.;

   model.set_TYu(t);
   model.set_TYd(0.5 * t);
   model.set_TYe(-0.3 * t);

   model.solve_ewsb_tree_level();

   return model;
}

/// largest absolute difference relative to the largest element of b
template <class A, class B>
double max_rel_diff(const A& a, const B& b)
{
   return (a - b).cwiseAbs().maxCoeff() / b.cwiseAbs().maxCoeff();
}

/// writes the model in SLHA convention and reads it back
CMSSMCKM_mass_eigenstates write_and_read(const CMSSMCKM_slha& slha)
{
   SLHA_io::Modsel modsel;
   modsel.quark_flavour_violated = true;

   CMSSMCKM_slha_io slha_io;
   slha_io.set_modsel(modsel);
   slha_io.set_spectrum(slha);

   std::stringstream ss;
   slha_io.write_to_stream(ss);

   CMSSMCKM_slha_io slha_io_read;
   slha_io_read.read_from_stream(ss);

   CMSSMCKM_mass_eigenstates model;
   slha_io_read.fill(model);

   return model;
}

/// largest deviation of |z1 z2^dagger| from the unit matrix: zero if
/// the rows of z1 and z2 are the same eigenvectors up to phases
template <class Z>
double max_eigenvector_diff(const Z& z1, const Z& z2)
{
   const Eigen::MatrixXd p = (z1 * z2.adjoint()).cwiseAbs();
   return (p - Eigen::MatrixXd::Identity(p.rows(), p.cols()))
      .cwiseAbs()
      .maxCoeff();
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_fill_restores_ckm_basis)
{
   auto model = make_model();
   model.calculate_DRbar_masses();
   // tree-level sfermion pole masses and mixings
   auto& phys = model.get_physical();
   phys.MSu = model.get_MSu();
   phys.ZU = model.get_ZU();
   phys.MSd = model.get_MSd();
   phys.ZD = model.get_ZD();
   phys.MSe = model.get_MSe();
   phys.ZE = model.get_ZE();
   phys.MSv = model.get_MSv();
   phys.ZV = model.get_ZV();

   const bool convert_masses_to_slha = true;
   const CMSSMCKM_slha slha(model, convert_masses_to_slha);

   auto read = write_and_read(slha);

   // the output has 9 significant digits
   const double eps = 1e-7;

   BOOST_CHECK_CLOSE_FRACTION(read.get_scale(), model.get_scale(), eps);

   // the read pole-mass sfermion mixings (tree-level here) are rotated
   // to the basis of the read parameters
   const auto ZU_read = read.get_physical().ZU;
   const auto ZD_read = read.get_physical().ZD;
   const auto ZE_read = read.get_physical().ZE;

   read.calculate_DRbar_masses();

   BOOST_CHECK_LT(max_rel_diff(read.get_MSu(), model.get_MSu()), eps);
   BOOST_CHECK_LT(max_rel_diff(read.get_MSd(), model.get_MSd()), eps);
   BOOST_CHECK_LT(max_rel_diff(read.get_MSe(), model.get_MSe()), eps);
   BOOST_CHECK_LT(max_rel_diff(read.get_MSv(), model.get_MSv()), eps);
   BOOST_CHECK_LT(max_rel_diff(read.get_MFu(), model.get_MFu()), eps);
   BOOST_CHECK_LT(max_rel_diff(read.get_MFd(), model.get_MFd()), eps);
   BOOST_CHECK_LT(max_rel_diff(read.get_MFe(), model.get_MFe()), eps);
   BOOST_CHECK_LT(max_rel_diff(read.get_MChi(), model.get_MChi()), eps);
   BOOST_CHECK_LT(max_rel_diff(read.get_MCha(), model.get_MCha()), eps);
   BOOST_CHECK_LT(max_rel_diff(read.get_Mhh(), model.get_Mhh()), eps);

   BOOST_CHECK_LT(max_eigenvector_diff(ZU_read, read.get_ZU()), 1e-6);
   BOOST_CHECK_LT(max_eigenvector_diff(ZD_read, read.get_ZD()), 1e-6);
   BOOST_CHECK_LT(max_eigenvector_diff(ZE_read, read.get_ZE()), 1e-6);

   // converting the read model to SLHA gives back the output
   const CMSSMCKM_slha slha_read(read, convert_masses_to_slha);

   BOOST_CHECK_LT(
      max_rel_diff(slha_read.get_ckm_matrix(), slha.get_ckm_matrix()), eps);
   BOOST_CHECK_LT(max_rel_diff(slha_read.get_Yu_slha(), slha.get_Yu_slha()),
                  eps);
   BOOST_CHECK_LT(max_rel_diff(slha_read.get_Yd_slha(), slha.get_Yd_slha()),
                  eps);
   BOOST_CHECK_LT(max_rel_diff(slha_read.get_Ye_slha(), slha.get_Ye_slha()),
                  eps);
   BOOST_CHECK_LT(max_rel_diff(slha_read.get_TYu_slha(), slha.get_TYu_slha()),
                  eps);
   BOOST_CHECK_LT(max_rel_diff(slha_read.get_TYd_slha(), slha.get_TYd_slha()),
                  eps);
   BOOST_CHECK_LT(max_rel_diff(slha_read.get_TYe_slha(), slha.get_TYe_slha()),
                  eps);
   BOOST_CHECK_LT(max_rel_diff(slha_read.get_mq2_slha(), slha.get_mq2_slha()),
                  eps);
   BOOST_CHECK_LT(max_rel_diff(slha_read.get_mu2_slha(), slha.get_mu2_slha()),
                  eps);
   BOOST_CHECK_LT(max_rel_diff(slha_read.get_md2_slha(), slha.get_md2_slha()),
                  eps);
   BOOST_CHECK_LT(max_rel_diff(slha_read.get_ml2_slha(), slha.get_ml2_slha()),
                  eps);
   BOOST_CHECK_LT(max_rel_diff(slha_read.get_me2_slha(), slha.get_me2_slha()),
                  eps);
}
