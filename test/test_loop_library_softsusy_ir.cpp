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
#define BOOST_TEST_MODULE test_loop_library_softsusy_ir

#include <boost/test/unit_test.hpp>

#include "config.h"
#include "loop_libraries/library_softsusy.hpp"
#include "loop_libraries/loop_library_interface.hpp"

#ifdef ENABLE_COLLIER
#include "loop_libraries/library_collier.hpp"
#endif

#include <array>
#include <cmath>
#include <complex>

using namespace flexiblesusy;

// C0 and D0 at zero momenta with two or more massless lines are IR
// divergent.  The softsusy library must evaluate them in dimensional
// regularization with mu_IR = mu_UV = Q, consistently with
// B0(0; 0, 0) = 0, as COLLIER does.  Before, it returned 0, which left
// an uncancelled log(Q) in penguins with a loop of massless fermions
// (e.g. neutrinos in b -> s l l with leptoquarks).

namespace
{

double c0_ir(double M2, double q2) { return (1. - std::log(M2 / q2)) / M2; }

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_C0_two_massless_analytic)
{
   looplibrary::Softsusy lib;
   const double M2 = 1500. * 1500.;

   for (const double q2 : {91.1876 * 91.1876, 1500. * 1500., 1e7}) {
      const auto c0a = lib.C0(0., 0., 0., 0., 0., M2, q2);
      const auto c0b = lib.C0(0., 0., 0., M2, 0., 0., q2);
      BOOST_CHECK_CLOSE(c0a.real(), c0_ir(M2, q2), 1e-12);
      BOOST_CHECK_CLOSE(c0b.real(), c0_ir(M2, q2), 1e-12);

      looplibrary::Ccoeff_t c{};
      lib.C(c, 0., 0., 0., 0., M2, 0., q2);
      BOOST_CHECK_CLOSE(c.at(0).real(), c0_ir(M2, q2), 1e-12);
   }

   BOOST_CHECK_EQUAL(lib.C0(0., 0., 0., 0., 0., 0., 100.).real(), 0.);
}

BOOST_AUTO_TEST_CASE(test_D0_massless_analytic)
{
   looplibrary::Softsusy lib;
   const double q2 = 500. * 500.;
   const double a = 1000. * 1000.;
   const double b = 2000. * 2000.;

   // two massless lines: partial fractions
   BOOST_CHECK_CLOSE(lib.D0(0., 0., 0., 0., 0., 0., 0., 0., a, b, q2).real(),
                     (c0_ir(a, q2) - c0_ir(b, q2)) / (a - b), 1e-11);
   BOOST_CHECK_CLOSE(lib.D0(0., 0., 0., 0., 0., 0., a, 0., b, 0., q2).real(),
                     (c0_ir(a, q2) - c0_ir(b, q2)) / (a - b), 1e-11);

   // degenerate limit: d/da C0(0, 0, a) = (log(a/Q^2) - 2)/a^2; for a
   // relative splitting of 1e-9 the difference is of first order, 1e-9
   const double dlim = (std::log(a / q2) - 2.) / (a * a);
   BOOST_CHECK_CLOSE(lib.D0(0., 0., 0., 0., 0., 0., 0., 0., a, a, q2).real(),
                     dlim, 1e-12);
   BOOST_CHECK_CLOSE(
      lib.D0(0., 0., 0., 0., 0., 0., 0., 0., a, a * (1 + 1e-9), q2).real(),
      dlim, 1e-6);

   // three massless lines: C0(0, 0, a)/a, as the scaleless C0(0, 0, 0)
   // vanishes (COLLIER returns 0 here)
   BOOST_CHECK_CLOSE(lib.D0(0., 0., 0., 0., 0., 0., 0., 0., 0., a, q2).real(),
                     c0_ir(a, q2) / a, 1e-12);
   BOOST_CHECK_EQUAL(lib.D0(0., 0., 0., 0., 0., 0., 0., 0., 0., 0., q2).real(),
                     0.);

   looplibrary::Dcoeff_t d{};
   lib.D(d, 0., 0., 0., 0., 0., 0., 0., a, 0., b, q2);
   BOOST_CHECK_CLOSE(d.at(0).real(), (c0_ir(a, q2) - c0_ir(b, q2)) / (a - b),
                     1e-11);
}

#ifdef ENABLE_COLLIER

BOOST_AUTO_TEST_CASE(test_IR_divergent_C0_D0_vs_Collier)
{
   looplibrary::Softsusy ss;
   looplibrary::Collier cl;

   const double q2 = 91.1876 * 91.1876;
   const double a = 1500. * 1500.;
   const double b = 800. * 800.;

   const auto ss_c0 = ss.C0(0., 0., 0., 0., 0., a, q2);
   const auto cl_c0 = cl.C0(0., 0., 0., 0., 0., a, q2);
   BOOST_TEST_MESSAGE("C0(0,0,a): softsusy " << ss_c0 << ", Collier " << cl_c0);
   BOOST_CHECK_CLOSE(ss_c0.real(), cl_c0.real(), 1e-8);

   // two massless lines and a light one (m = 1 GeV); D0(0, 0, 0, a) isn't
   // compared, because COLLIER returns 0 there instead of the
   // dimensional-regularization value
   const double m2 = 1.;
   const std::array<std::array<double, 4>, 4> masses = {{
      {0., 0., a, b},
      {0., a, 0., b},
      {0., 0., m2, a},
      {m2, 0., 0., b},
   }};

   for (const auto& m : masses) {
      const auto ss_d0 =
         ss.D0(0., 0., 0., 0., 0., 0., m[0], m[1], m[2], m[3], q2);
      const auto cl_d0 =
         cl.D0(0., 0., 0., 0., 0., 0., m[0], m[1], m[2], m[3], q2);
      BOOST_TEST_MESSAGE("D0: softsusy " << ss_d0 << ", Collier " << cl_d0);
      BOOST_CHECK_CLOSE(ss_d0.real(), cl_d0.real(), 1e-8);
   }
}

#endif
