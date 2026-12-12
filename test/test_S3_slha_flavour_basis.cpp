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

// The SLHA output writes the leptoquark coupling YS3L of S3 in the
// super-CKM/PMNS basis of the Yukawa couplings: YS3L -> vL(d)^* YS3L
// vL(e)^dagger, the coupling of the mass eigenstates d_i e_j to the
// leptoquark.  Reading the output back with S3_slha_io::fill() must
// give a model with the same couplings of the mass eigenstates.

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_S3_slha_flavour_basis

#include <boost/test/unit_test.hpp>

#include "S3_mass_eigenstates.hpp"
#include "S3_model_slha.hpp"
#include "S3_slha_io.hpp"
#include "ckm.hpp"
#include "cxx_qft/S3_context_base.hpp"
#include "cxx_qft/S3_fields.hpp"
#include "cxx_qft/S3_vertices.hpp"
#include "slha_io.hpp"

#include <Eigen/Core>

#include <array>
#include <cmath>
#include <sstream>

using namespace flexiblesusy;

namespace
{

using Mat3 = Eigen::Matrix<double, 3, 3>;

namespace fields = S3_cxx_diagrams::fields;

/// real rotation (S3 has real Yukawa couplings)
Mat3 make_rotation(const CKM_parameters& p) { return p.get_real_ckm(); }

/// model in a generic interaction basis: no Yukawa coupling is
/// diagonal and the leptoquark coupling mixes all flavours
S3_mass_eigenstates make_model()
{
   S3_mass_eigenstates model;
   model.set_scale(1000.);
   model.set_g1(0.47);
   model.set_g2(0.64);
   model.set_g3(1.03);
   model.set_Lambdax(0.26);
   model.set_v(246.);
   model.set_mS3(1.0e6);
   model.set_lambdaS3(0.1);
   model.set_lambdaHS3(0.2);

   // rotations of the fields from the super-CKM basis
   const Mat3 wq =
      make_rotation({.theta_12 = 0.3, .theta_13 = 0.2, .theta_23 = 0.5});
   const Mat3 wu =
      make_rotation({.theta_12 = 0.4, .theta_13 = 0.1, .theta_23 = 0.2});
   const Mat3 wd =
      make_rotation({.theta_12 = 0.2, .theta_13 = 0.3, .theta_23 = 0.1});
   const Mat3 wl =
      make_rotation({.theta_12 = 0.5, .theta_13 = 0.2, .theta_23 = 0.3});
   const Mat3 we =
      make_rotation({.theta_12 = 0.1, .theta_13 = 0.4, .theta_23 = 0.6});
   const Mat3 ckm =
      make_rotation({.theta_12 = 0.227, .theta_13 = 0.0037, .theta_23 = 0.042});

   const Eigen::Vector3d yu(7.0e-6, 3.5e-3, 0.85);
   const Eigen::Vector3d yd(1.4e-4, 2.7e-3, 0.13);
   const Eigen::Vector3d ye(2.9e-5, 6.0e-3, 0.10);

   // Y = vR^T diag(y) vL
   model.set_Yu(wu.transpose() * yu.asDiagonal() * ckm * wq);
   model.set_Yd(wd.transpose() * yd.asDiagonal() * wq);
   model.set_Ye(we.transpose() * ye.asDiagonal() * wl);

   Mat3 y;
   y << 0.1, -0.2, 0.3, 0.4, 0.5, -0.6, -0.7, 0.8, 0.9;
   model.set_YS3L(y);

   model.solve_ewsb_tree_level();
   model.calculate_DRbar_masses();

   return model;
}

/// writes the model in SLHA convention and reads it back
S3_mass_eigenstates write_and_read(const S3_slha& slha)
{
   SLHA_io::Modsel modsel;
   modsel.quark_flavour_violated = true;
   modsel.lepton_flavour_violated = true;

   S3_slha_io slha_io;
   slha_io.set_modsel(modsel);
   slha_io.set_spectrum(slha);

   std::stringstream ss;
   slha_io.write_to_stream(ss);

   S3_slha_io slha_io_read;
   slha_io_read.read_from_stream(ss);

   S3_mass_eigenstates model;
   slha_io_read.fill(model);
   model.calculate_DRbar_masses();

   return model;
}

/// absolute values of the couplings d_i e_j phi43 (left) and
/// u_i e_j phi13 (right) of the mass eigenstates
template <class Model>
std::array<Mat3, 2> lq_couplings(const Model& model)
{
   const S3_cxx_diagrams::context_base context{model};
   std::array<Mat3, 2> c{};

   for (int i = 0; i < 3; i++) {
      for (int j = 0; j < 3; j++) {
         const std::array<int, 2> idx{i, j};
         c[0](i, j) =
            std::abs(S3_cxx_diagrams::Vertex<fields::Fd, fields::phi43,
                                             fields::Fe>::evaluate(idx, context)
                        .left());
         c[1](i, j) =
            std::abs(S3_cxx_diagrams::Vertex<fields::Fu, fields::phi13,
                                             fields::Fe>::evaluate(idx, context)
                        .left());
      }
   }

   return c;
}

double max_rel_diff(const Mat3& a, const Mat3& b)
{
   return (a - b).cwiseAbs().maxCoeff() / b.cwiseAbs().maxCoeff();
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_YS3L_in_super_ckm_basis)
{
   const auto model = make_model();
   const S3_slha slha(model);
   const auto c = lq_couplings(model);

   // the output is the coupling of the mass eigenstates d_i e_j
   BOOST_CHECK_LT(
      max_rel_diff(std::sqrt(2.) * slha.get_YS3L_slha().cwiseAbs(), c[0]),
      1e-12);
}

BOOST_AUTO_TEST_CASE(test_fill_restores_YS3L)
{
   const auto model = make_model();
   const S3_slha slha(model);
   const auto read = write_and_read(slha);

   // the output has 9 significant digits
   const double eps = 1e-7;

   const auto c = lq_couplings(model);
   const auto c_read = lq_couplings(read);

   BOOST_CHECK_LT(max_rel_diff(c_read[0], c[0]), eps);
   BOOST_CHECK_LT(max_rel_diff(c_read[1], c[1]), eps);

   const S3_slha slha_read(read);

   BOOST_CHECK_LT(max_rel_diff(slha_read.get_YS3L_slha(), slha.get_YS3L_slha()),
                  eps);
}
