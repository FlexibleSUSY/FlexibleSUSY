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

// 2-loop shifts of the consistent EWSB solution in the CP-violating
// NMSSM with the EWSB output parameters {mHd2, mHu2, ms2, Im[T[Kappa]],
// Im[T[Lambda]]}: the imaginary parts of the trilinear couplings
// T[Kappa] and T[Lambda], which enter the cubic Higgs couplings, are
// outputs (six EWSB eqs., one of them linearly dependent, for five
// outputs).  The symbolic shifts, which contain the derivatives of
// these couplings, are compared with the numerical derivative at
// random points with CP phases.  The points are drawn directly at the
// scale Q (no RG running), because the 2-loop Higgs pole masses of the
// spectrum generator take long in this model.

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_NMSSMCPV_consistent_ewsb

#include <boost/test/unit_test.hpp>

#include "test_consistent_ewsb.hpp"
#include "wrappers.hpp"
#include "loop_libraries/loop_library.hpp"
#include "models/NMSSMCPV/NMSSMCPV_mass_eigenstates.hpp"
#include "models/NMSSMCPV/NMSSMCPV_mass_eigenstates_landau_gauge.hpp"
#include "models/NMSSMCPV/NMSSMCPV_two_scale_ewsb_solver.hpp"

#include <Eigen/LU>

#include <algorithm>
#include <cmath>
#include <complex>
#include <memory>
#include <random>

using namespace flexiblesusy;
using namespace flexiblesusy::test_consistent_ewsb;

namespace {

constexpr unsigned seed = 598651485u;

/// random point at the scale Q = 1 TeV with the EWSB output parameters
/// at their tree-level solution
NMSSMCPV_mass_eigenstates random_model(std::mt19937& rng)
{
   std::uniform_real_distribution<double> u(0., 1.);
   const auto uni = [&](double a, double b) { return a + (b - a)*u(rng); };
   const auto polar = [&](double rmin, double rmax) { return std::polar(uni(rmin, rmax), uni(-Pi, Pi)); };
   const auto cplx = [&](double a, double b) { return std::complex<double>(uni(a, b), uni(a, b)); };
   using M33 = Eigen::Matrix<std::complex<double>,3,3>;
   const auto diag = [&](double a, double b) {
      M33 m(M33::Zero());
      for (int i = 0; i < 3; i++) {
         m(i,i) = uni(a, b);
      }
      return m;
   };
   const auto third = [](std::complex<double> x) {
      M33 m(M33::Zero());
      m(2,2) = x;
      return m;
   };

   NMSSMCPV_mass_eigenstates model;
   model.set_ewsb_solver(std::make_shared<NMSSMCPV_ewsb_solver<Two_scale> >());
   model.set_scale(1000.);
   model.set_g1(0.47);
   model.set_g2(0.64);
   model.set_g3(1.04);

   const double tb = uni(2., 20.);
   const double v = 246.;
   const double vd = v/std::sqrt(1. + Sqr(tb)), vu = vd*tb;
   model.set_vd(vd);
   model.set_vu(vu);
   model.set_eta(uni(-0.5, 0.5));
   model.set_etaS(uni(-0.5, 0.5));

   const std::complex<double> lambda = polar(0.05, 0.6);
   const std::complex<double> kappa = polar(0.05, 0.6);
   model.set_Lambdax(lambda);
   model.set_Kappa(kappa);
   model.set_vS(std::sqrt(2.)*uni(200., 1000.)/std::abs(lambda));
   // the imaginary parts of T[Lambda] and T[Kappa] are EWSB outputs
   model.set_TLambdax(lambda*cplx(-1000., 2000.));
   model.set_TKappa(kappa*cplx(-1000., 1000.));

   const std::complex<double> yt = std::sqrt(2.)*165./vu;
   const std::complex<double> yb = std::sqrt(2.)*2.8/vd;
   const std::complex<double> ytau = std::sqrt(2.)*1.7/vd;
   model.set_Yu(third(yt));
   model.set_Yd(third(yb));
   model.set_Ye(third(ytau));
   model.set_TYu(third(yt*cplx(-3000., 3000.)));
   model.set_TYd(third(yb*cplx(-3000., 3000.)));
   model.set_TYe(third(ytau*cplx(-3000., 3000.)));
   model.set_mq2(diag(Sqr(500.), Sqr(3000.)));
   model.set_mu2(diag(Sqr(500.), Sqr(3000.)));
   model.set_md2(diag(Sqr(500.), Sqr(3000.)));
   model.set_ml2(diag(Sqr(500.), Sqr(3000.)));
   model.set_me2(diag(Sqr(500.), Sqr(3000.)));
   model.set_MassB(cplx(-2000., 2000.));
   model.set_MassWB(cplx(-2000., 2000.));
   model.set_MassG(cplx(-3000., 3000.));

   return model;
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE( test_consistent_ewsb_NMSSMCPV )
{
   Loop_library::set(0);

   std::mt19937 rng(seed);
   BOOST_TEST_MESSAGE("random seed: " << seed);

   for (int point = 0; point < 3; point++) {
      NMSSMCPV_mass_eigenstates tree;
      int tries = 0;
      bool ok = false;
      do {
         tries++;
         try {
            tree = make_tree_level_model(random_model(rng));
            ok = !tree.get_problems().have_problem();
         } catch (const std::exception&) {
            ok = false;
         }
      } while (!ok && tries < 1000);

      BOOST_REQUIRE(ok);

      // the Jacobian of the linearly independent EWSB eqs. is regular
      const Eigen::FullPivLU<Eigen::Matrix<double,6,6> > lu(tree.ewsb_jacobian());
      BOOST_CHECK(lu.isInvertible());

      // symbolic shifts (exact derivatives) agree with the numerical derivative
      const auto cmp = compare_symbolic_numerical_shifts(tree);
      BOOST_CHECK(cmp.symbolic);
      BOOST_CHECK_GT(cmp.norm, 0.);
      BOOST_CHECK_LE(cmp.deviation, std::max(1e-7, 10*cmp.error_estimate));

      const auto shifts = tree.calculate_consistent_ewsb_shifts();
      BOOST_CHECK(shifts.symbolic);

      std::cout << "NMSSMCPV point " << point << " (tries " << tries << "): lambda = " << tree.get_Lambdax()
                << ", kappa = " << tree.get_Kappa() << ", vS = " << tree.get_vS()
                << ", tb = " << tree.get_vu()/tree.get_vd() << '\n'
                << "   shifts: delta t = " << shifts.tadpoles.transpose()
                << ", |delta Sigma_hh| = " << shifts.self_energy_hh.cwiseAbs().maxCoeff() << '\n';
   }
}
