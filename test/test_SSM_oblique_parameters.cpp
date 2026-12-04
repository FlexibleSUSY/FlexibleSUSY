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

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_SSM_oblique_parameters

#include <boost/test/unit_test.hpp>

#include "SSM_mass_eigenstates.hpp"
#include "observables/SSM_oblique_parameters.hpp"

#include "config.h"
#include "loop_libraries/loop_library.hpp"
#include "lowe.h"
#include "oblique_parameters.hpp"

#include <cmath>
#include <algorithm>
#include <array>

using namespace flexiblesusy;

namespace
{

/// most precise available loop library: the cancellations between the
/// model and the SM reference need precise loop functions
double set_loop_library()
{
#if defined(ENABLE_COLLIER)
   Loop_library::set(1);
   return 1e-8;
#elif defined(ENABLE_LOOPTOOLS)
   Loop_library::set(2);
   return 1e-8;
#else
   Loop_library::set(0);
   return 1e-4;
#endif
}
} // anonymous namespace

namespace
{

double sqr(double x) { return x * x; }

SSM_mass_eigenstates make_model(double lambda, double lambdaS, double kappa,
                                double K1, double K2, double vS)
{
   const double v = 246.;

   SSM_mass_eigenstates m;
   m.set_scale(173.);
   m.set_loops(1);
   m.set_g1(0.358 / std::sqrt(0.6));
   m.set_g2(0.648);
   m.set_g3(1.166);

   Eigen::Matrix<double, 3, 3> Yu = Eigen::Matrix<double, 3, 3>::Zero();
   Eigen::Matrix<double, 3, 3> Yd = Eigen::Matrix<double, 3, 3>::Zero();
   Eigen::Matrix<double, 3, 3> Ye = Eigen::Matrix<double, 3, 3>::Zero();
   const std::array<double, 3> mu{0.0013, 0.62, 163.}, md{0.0028, 0.055, 2.8},
      me{0.000511, 0.105, 1.77};
   for (int i = 0; i < 3; ++i) {
      Yu(i, i) = std::sqrt(2.) * mu[i] / v;
      Yd(i, i) = std::sqrt(2.) * md[i] / v;
      Ye(i, i) = std::sqrt(2.) * me[i] / v;
   }
   m.set_Yu(Yu);
   m.set_Yd(Yd);
   m.set_Ye(Ye);
   m.set_Lambdax(lambda);
   m.set_LambdaS(lambdaS);
   m.set_Kappa(kappa);
   m.set_K1(K1);
   m.set_K2(K2);
   m.set_v(v);
   m.set_vS(vS);
   m.solve_ewsb_tree_level();
   m.calculate_DRbar_masses();

   BOOST_REQUIRE(!m.get_problems().have_problem());

   return m;
}

} // anonymous namespace

// The singlet admixture of the CP-even scalars rescales their couplings
// to gauge bosons, so S, T, U = sin^2(theta) [X_SM(m_H) - X_SM(m_h)],
// where m_h is the mass of the SM-like scalar, see e.g. Lopez-Val, Robens,
// Phys. Rev. D 90 (2014) 114018
BOOST_AUTO_TEST_CASE(test_singlet_mixing)
{
   const double tol = set_loop_library();
   softsusy::QedQcd qedqcd;
   const double mz_ext = qedqcd.displayPoleMZ(),
                mw_ext = qedqcd.displayPoleMW();

   struct Point {
      double lambda, lambdaS, kappa, K1, K2, vS;
   };
   const Point points[] = {
      {0.26, 0.5, 0., -100., 0.5, 300.},
      {0.30, 1.0, 50., 200., 0.2, 500.},
      {0.28, 0.4, 0., -400., 0.3, 400.},
   };

   for (const auto& p : points) {
      const auto m = make_model(p.lambda, p.lambdaS, p.kappa, p.K1, p.K2, p.vS);
      const auto obs =
         SSM_oblique_parameters::calculate_oblique_parameters(m, qedqcd);

      const double k0 = sqr(m.get_ZH(0, 0)), k1 = sqr(m.get_ZH(1, 0));
      const int ih = k0 > k1 ? 0 : 1; // SM-like
      const int is = 1 - ih;
      const double sin2 = std::min(k0, k1);

      auto sm = SSM_oblique_parameters::make_sm_reference(m);
      BOOST_REQUIRE_CLOSE_FRACTION(sm.mh, m.get_Mhh(ih), 1e-14);
      auto heavy = sm;
      heavy.mh = m.get_Mhh(is);
      const auto x = oblique_parameters::calculate_oblique_parameters(
         oblique_parameters::calculate_sm_self_energies(heavy, mz_ext, mw_ext),
         sm, mz_ext, mw_ext);

      BOOST_TEST_MESSAGE("mh = " << m.get_Mhh(ih) << ", ms = " << m.get_Mhh(is)
                                 << ", sin^2 = " << sin2 << ": S = " << obs.S
                                 << ", T = " << obs.T << ", U = " << obs.U);

      BOOST_CHECK_CLOSE_FRACTION(obs.S, sin2 * x.S, 10. * tol);
      BOOST_CHECK_CLOSE_FRACTION(obs.T, sin2 * x.T, 10. * tol);
      BOOST_CHECK_CLOSE_FRACTION(obs.U, sin2 * x.U, 10. * tol);
   }
}
