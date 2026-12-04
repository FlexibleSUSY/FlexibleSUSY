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
#define BOOST_TEST_MODULE test_ffv_dipole_exact

#include <boost/test/unit_test.hpp>

#include "ffv_dipole_exact.hpp"
#include "ffv_loop_functions.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <string>

using namespace flexiblesusy::ffv_loop_functions;
using namespace flexiblesusy::ffv_loop_functions::exact_dipole;
using cplx = std::complex<double>;

namespace
{

const Couplings a{cplx(0.3, 0.1), cplx(-0.7, 0.2)};
const Couplings b{cplx(0.5, -0.4), cplx(0.2, 0.9)};

Form_factors exact(const std::string& topology, double mj, double mi, double mF,
                   double mB)
{
   if (topology == "SSF") {
      return A2_SSF(a, b, mj, mi, mF, mB);
   }
   if (topology == "FFS") {
      return A2_FFS(a, b, mj, mi, mF, mB);
   }
   return A2_FFV(a, b, mj, mi, mF, mB);
}

/// massFactor * {A2L, A2R} of the expansion, as in FFV_form_factors.cpp.in
Form_factors expansion(const std::string& topology, double mj, double mi,
                       double mF, double mB)
{
   using namespace one_loop;
   const auto [aL, aR] = a;
   const auto [bL, bR] = b;
   const double x = std::pow(mF / mB, 2);
   const double mf = 1. / (mB * mB);

   if (topology == "SSF") {
      return {mf * (-bL * aR * FB(x) / 12. - bL * aL * mF / mj * FC(x) / 3. -
                    mi / mj * bR * aL * FB(x) / 12.),
              mf * (-bR * aL * FB(x) / 12. - bR * aR * mF / mj * FC(x) / 3. -
                    mi / mj * bL * aR * FB(x) / 12.)};
   }
   if (topology == "FFS") {
      return {
         mf * (-bL * aR * FE(x) / 12. - bL * aL * mF / mj * FF(x) * 2. / 3. -
               mi / mj * bR * aL * FE(x) / 12.),
         mf * (-bR * aL * FE(x) / 12. - bR * aR * mF / mj * FF(x) * 2. / 3. -
               mi / mj * bL * aR * FE(x) / 12.)};
   }
   return {mf * (-4. * mF / mj * aL * bR * FC(x) / 3. +
                 mi / mj * aL * bL * FM(x) / 3. + aR * bR * FM(x) / 3.),
           mf * (-4. * mF / mj * aR * bL * FC(x) / 3. +
                 mi / mj * aR * bR * FM(x) / 3. + aL * bL * FM(x) / 3.)};
}

double rel_diff(const Form_factors& x, const Form_factors& y)
{
   return std::max(std::abs(x[0] - y[0]) / std::abs(y[0]),
                   std::abs(x[1] - y[1]) / std::abs(y[1]));
}

} // anonymous namespace

/**
 * Light loop particles, compared with values calculated with mpmath
 * (25 digits) from the same Feynman-parameter integrals, see
 * flexiblesusy-tools/amm-light/ref.py.  ref.py itself agrees with
 * Leveille's formulas for a_l (neutral and charged scalars, neutral
 * vectors with a Goldstone boson) for all mass ratios.
 */
BOOST_AUTO_TEST_CASE(test_reference_values)
{
   struct Data {
      const char* topology;
      double mj, mi, mF, mB;
      cplx A2L, A2R;
   };

   const Data data[] = {
      {"SSF",
       0.1056583745,
       0.1056583745,
       0.06,
       0.07,
       {-6.4751898479104864, -2.1667903671327837e+1},
       {4.5526330685901106e+1, 3.1353254520009473e+1}},
      {"FFS",
       0.1056583745,
       0.1056583745,
       0.1056583745,
       0.0278,
       {-1.7130175019251592e+1, -7.6859945982042853},
       {4.8997181308156918e+1, 5.9737976559153411e+1}},
      {"FFV",
       0.1056583745,
       0.1056583745,
       0.1056583745,
       0.0278,
       {-1.3619832428697107e+1, -3.2346877218692392e+2},
       {1.2437745862393602e+2, -3.7521775633166134e+2}},
      {"FFS",
       1.77686,
       0.1056583745,
       0.5,
       1.5,
       {-4.3558901749740367e-2, -3.9895159749614603e-2},
       {1.6878992382887326e-1, 2.3824042681313522e-1}},
      {"FFV",
       1.77686,
       0.1056583745,
       1.0,
       0.9,
       {-2.4898549616848209e-1, -1.0215522398726788},
       {5.7955319830587699e-1, -6.9486147966668689e-1}},
      {"SSF",
       1.77686,
       0.000510998950,
       0,
       1.9,
       {1.9079481207788517e-2, -2.6856579698799144e-2},
       {2.1242220164752867e-3, -2.0498357502056683e-2}},
      {"FFS",
       0.000510998950,
       0.000510998950,
       0,
       0.002,
       {2.6291605533564362e+4, -5.8717919024960408e+4},
       {2.6291605533564362e+4, -5.8717919024960408e+4}},
   };

   for (const auto& d : data) {
      BOOST_TEST_MESSAGE(d.topology << " mj = " << d.mj << ", mi = " << d.mi
                                    << ", mF = " << d.mF << ", mB = " << d.mB);
      BOOST_CHECK(use_exact(d.mj, d.mi, d.mF, d.mB));
      const auto ff = exact(d.topology, d.mj, d.mi, d.mF, d.mB);
      BOOST_CHECK_SMALL(rel_diff(ff, {d.A2L, d.A2R}), 1e-9);
   }
}

/// for negligible external masses the expansion of hep-ph/9510309 is recovered
BOOST_AUTO_TEST_CASE(test_limit_of_small_external_masses)
{
   const char* topologies[] = {"SSF", "FFS", "FFV"};
   const double loop_masses[][2] = {
      {100., 300.}, {300., 100.}, {50., 51.}, {0., 200.}};

   for (const auto* t : topologies) {
      for (const auto& m : loop_masses) {
         const double mF = m[0], mB = m[1];
         // the expansion is NaN in FFS for mF = 0 (FF(0) = inf times mF = 0)
         if (std::string(t) == "FFS" && mF == 0.) {
            continue;
         }
         const double mj = 1e-4, mi = 3e-5;
         const auto ex = exact(t, mj, mi, mF, mB);
         const auto ap = expansion(t, mj, mi, mF, mB);
         BOOST_TEST_MESSAGE(t << " mF = " << mF << ", mB = " << mB
                              << ": rel. difference " << rel_diff(ex, ap));
         BOOST_CHECK_SMALL(rel_diff(ex, ap), 1e-8);
      }
   }
}

/// the switch to the exact form factors: where it happens and how
/// large the jump is
BOOST_AUTO_TEST_CASE(test_switch)
{
   const double mF = 10., mB = 20.;
   const double m_switch = std::sqrt(light_ratio) * mB;

   BOOST_CHECK(!use_exact(0.99 * m_switch, 0.99 * m_switch, mF, mB));
   BOOST_CHECK(use_exact(1.01 * m_switch, 1.01 * m_switch, mF, mB));
   BOOST_CHECK(use_exact(1.01 * m_switch, 0., mF, mB));
   BOOST_CHECK(use_exact(0., 1.01 * m_switch, mF, mB));

   // above threshold: not implemented, the expansion is used
   BOOST_CHECK(!use_exact(31., 31., mF, mB));
   BOOST_CHECK(!use_exact(1., 1., 0., 0.));

   // the jump at the switch is of the order of light_ratio
   for (const auto* t : {"SSF", "FFS", "FFV"}) {
      const double m = 1.01 * m_switch;
      const auto diff =
         rel_diff(exact(t, m, m, mF, mB), expansion(t, m, m, mF, mB));
      BOOST_TEST_MESSAGE(t << ": relative jump at the switch " << diff);
      BOOST_CHECK_SMALL(diff, light_ratio);
   }
}
