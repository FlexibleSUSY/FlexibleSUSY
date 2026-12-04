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
#define BOOST_TEST_MODULE test_SM_oblique_parameters

#include <boost/test/unit_test.hpp>

#include "SM_mass_eigenstates.hpp"
#include "observables/SM_oblique_parameters.hpp"

#include "config.h"
#include "loop_libraries/loop_library.hpp"
#include "lowe.h"

#include <cmath>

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

// the SM is its own reference: S = T = U = 0 at any scale, also with
// the masses of the generated model and its CKM matrix
BOOST_AUTO_TEST_CASE(test_SM_vanishes)
{
   softsusy::QedQcd qedqcd;
   const double v = 246.;

   set_loop_library();
   {

      SM_mass_eigenstates m;
      m.set_scale(173.);
      m.set_loops(1);
      m.set_g1(0.358 / std::sqrt(0.6));
      m.set_g2(0.648);
      m.set_g3(1.166);
      Eigen::Matrix<double, 3, 3> Yu = Eigen::Matrix<double, 3, 3>::Zero();
      Eigen::Matrix<double, 3, 3> Yd = Eigen::Matrix<double, 3, 3>::Zero();
      Eigen::Matrix<double, 3, 3> Ye = Eigen::Matrix<double, 3, 3>::Zero();
      Yu(0, 0) = 1e-5;
      Yu(1, 1) = 0.004;
      Yu(2, 2) = 0.95;
      Yd(0, 0) = 2e-5;
      Yd(1, 1) = 3e-4;
      Yd(2, 2) = 0.016;
      Ye(0, 0) = 3e-6;
      Ye(1, 1) = 6e-4;
      Ye(2, 2) = 0.01;
      // quark flavour mixing
      Yd(0, 1) = 2e-5;
      Yd(1, 2) = 6e-4;
      Yd(0, 2) = 1e-5;
      m.set_Yu(Yu);
      m.set_Yd(Yd);
      m.set_Ye(Ye);
      m.set_Lambdax(0.26);
      m.set_v(v);
      m.solve_ewsb_tree_level();
      m.calculate_DRbar_masses();

      const auto r =
         SM_oblique_parameters::calculate_oblique_parameters(m, qedqcd);

      BOOST_TEST_MESSAGE("S = " << r.S << ", T = " << r.T << ", U = " << r.U);

      BOOST_CHECK_SMALL(r.S, 1e-10);
      BOOST_CHECK_SMALL(r.T, 1e-10);
      BOOST_CHECK_SMALL(r.U, 1e-10);
   }
}
