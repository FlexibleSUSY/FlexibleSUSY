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
#define BOOST_TEST_MODULE test_decay_functions

#include <boost/test/unit_test.hpp>

#include "decays/decay_functions.hpp"
#include "wrappers.hpp"

#include <cmath>
#include <complex>

using namespace flexiblesusy;

namespace
{

struct Reference {
   double r;      ///< mH^2/m^2
   bool mu_is_mH; ///< renormalization scale mu = mH, otherwise mu = m
   double re, im; ///< expected correction
};

// Exact result of hep-ph/0611266 (MS-bar scalar mass), evaluated with
// mpmath at 30 digits; it agrees with the expansions of the paper at
// small and large r.
const Reference references[] = {
   {0.001, false, 2.2501027816395926, 0.},
   {0.001, true, 2.2507936871261669, 0.},
   {0.01, false, 2.2510281633991667, 0.},
   {0.01, true, 2.2556420137857612, 0.},
   {0.029, false, 2.2529837885398614, 0.},
   {0.029, true, 2.2633074674975927, 0.},
   {0.031, false, 2.2531898041738703, 0.},
   {0.031, true, 2.2640216853769868, 0.},
   {0.1, false, 2.2603157497798657, 0.},
   {0.1, true, 2.2837839356460645, 0.},
   {0.3, false, 2.2811613371379929, 0.},
   {0.3, true, 2.3194550955217532, 0.},
   {0.49, false, 2.3011935556213738, 0.},
   {0.49, true, 2.3397380006504039, 0.},
   {0.51, false, 2.3033130488941824, 0.},
   {0.51, true, 2.341342204363628, 0.},
   {0.7, false, 2.3235251787644975, 0.},
   {0.7, true, 2.3523466681820189, 0.},
   {1, false, 2.3555537670643007, 0.},
   {1.5, false, 2.407797279202424, 0.},
   {1.5, true, 2.3217834224491803, 0.},
   {2, false, 2.4536992298809306, 0.},
   {2, true, 2.223699419100505, 0.},
   {3, false, 2.4345241818109906, 0.},
   {3, true, 1.5536778735965289, 0.},
   {3.9, false, -1.2718099400646667, 0.},
   {3.9, true, -7.088340211124971, 0.},
   {4.1, false, 9.2836344597261471, -4.8881622159227991},
   {4.1, true, 10.417523003490551, -12.053558183119198},
   {5, false, 5.0133773898490313, 1.2217641068354626},
   {5, true, 6.3095587455280812, -1.364494564407441},
   {10, false, 2.7741857792038295, 2.2756777285314973},
   {10, true, 4.6386493425162792, 0.77196993496552762},
   {100, false, 0.21588132636539803, 2.4860114790045129},
   {100, true, 3.8909580078595943, 1.8474526557257618},
   {10000, false, -3.4109000630469145, 2.3778186996111555},
   {10000, true, 3.5358182303353207, 2.3426742445039348},
};

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_delta_hAA_2loopQCD_for_squark_loop)
{
   const double mH = 1000.;

   for (const auto& ref : references) {
      const double msq = mH / std::sqrt(ref.r);
      const double mu = ref.mu_is_mH ? mH : msq;
      const std::complex<double> delta =
         delta_hAA_2loopQCD_for_squark_loop(mH, msq, mu);
      const double eps = 1e-9 * std::abs(std::complex<double>(ref.re, ref.im));

      BOOST_TEST_MESSAGE("r = " << ref.r << ", mu = " << mu << ": " << delta);
      BOOST_CHECK_SMALL(std::real(delta) - ref.re, eps);
      BOOST_CHECK_SMALL(std::imag(delta) - ref.im, eps);
   }
}

namespace
{

// Expansions of hep-ph/0611266, App. A.1, for r = mH^2/m^2 << 1 and
// r >> 1, as used before the exact result was implemented.
// log_m2_mu2 = ln(m^2/mu^2).  Both converge for |r| < 4 and |r| > 4,
// respectively (branch point at the threshold r = 4).

std::complex<double> delta_small_r(double r, double log_m2_mu2)
{
   const double F01l = -1. / 3. - 2. / 45 * r - 1. / 140. * Sqr(r) -
                       2. / 1575 * Cube(r) - 1. / 4158 * Power4(r);
   const double F02la = -3. / 4. - 29. / 216. * r - 4973. / 226800. * Sqr(r) -
                        3137. / 882000. * Cube(r) -
                        1180367. / 2095632000. * Power4(r);
   const double F02lb = -1. / 4. - 1. / 15. * r - 9. / 560. * Sqr(r) -
                        2. / 525. * Cube(r) - 5. / 5544. * Power4(r);
   const double F02lc = -3. / 4. * F01l;
   return (F02la + (F02lb + F02lc) * log_m2_mu2) / F01l;
}

std::complex<double> delta_large_r(double r, double log_m2_mu2)
{
   // ln(-r) with mH^2 -> mH^2 + i0
   const std::complex<double> L(std::log(r), -Pi);
   const std::complex<double> F01l = 4. / r + Sqr(2. * L / r);
   const std::complex<double> F02la =
      (14. - 3. * L) / r +
      (6. - 72. / 5 * Sqr(zeta2) - 24. * zeta3 -
       8. * (1. - zeta2 - 4. * zeta3) * L + (17. - 8 * zeta2) * Sqr(L) -
       5. / 3. * Cube(L) - 1. / 6. * Power4(L)) /
         Sqr(r);
   const std::complex<double> F02lb = (6. * L - 3. * Sqr(L)) / Sqr(r);
   const std::complex<double> F02lc = -3. / 4. * F01l;
   return (F02la + (F02lb + F02lc) * log_m2_mu2) / F01l;
}

struct Expansion_point {
   double r;   ///< mH^2/m^2
   double tol; ///< relative tolerance (truncation error of the expansion)
};

void check_against_expansion(const Expansion_point& point,
                             std::complex<double> (*expansion)(double, double))
{
   const double mH = 1000.;
   const double msq = mH / std::sqrt(point.r);

   for (const double mu : {msq, mH}) {
      const auto exact = delta_hAA_2loopQCD_for_squark_loop(mH, msq, mu);
      const auto approx = expansion(point.r, std::log(Sqr(msq / mu)));
      BOOST_TEST_MESSAGE("r = " << point.r << ", mu = " << mu << ": " << exact
                                << " vs. expansion " << approx);
      BOOST_CHECK_SMALL(std::abs(exact - approx), point.tol * std::abs(exact));
   }
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_delta_hAA_2loopQCD_for_squark_loop_small_r_expansion)
{
   // the truncation error grows like (r/4)^5; measured: 5e-9 (r = 0.1),
   // 6e-7 (0.3), 4e-6 (0.5), 5e-5 (1), 1e-2 (2)
   const Expansion_point points[] = {
      {0.1, 2e-8}, {0.3, 2e-6}, {0.5, 1.2e-5}, {1., 1.5e-4}, {2., 3e-2},
   };

   for (const auto& p : points) {
      check_against_expansion(p, delta_small_r);
   }
}

BOOST_AUTO_TEST_CASE(test_delta_hAA_2loopQCD_for_squark_loop_large_r_expansion)
{
   // the truncation error falls like (4/r)^3 up to logarithms; measured:
   // 2e-2 (r = 30), 3e-3 (100), 4e-5 (1000), 8e-7 (10000)
   const Expansion_point points[] = {
      {30., 6e-2},
      {100., 8e-3},
      {1000., 1.5e-4},
      {10000., 3e-6},
   };

   for (const auto& p : points) {
      check_against_expansion(p, delta_large_r);
   }
}

BOOST_AUTO_TEST_CASE(test_delta_hAA_2loopQCD_for_squark_loop_switch)
{
   // continuity where the small-r expansion is replaced by the exact result
   const double mH = 1000.;
   const double r = 0.03;
   const double msq_below = mH / std::sqrt(r * (1 - 1e-12));
   const double msq_above = mH / std::sqrt(r * (1 + 1e-12));

   for (const double mu : {msq_below, mH}) {
      const auto below = delta_hAA_2loopQCD_for_squark_loop(mH, msq_below, mu);
      const auto above = delta_hAA_2loopQCD_for_squark_loop(mH, msq_above, mu);
      BOOST_CHECK_SMALL(std::abs(below - above), 1e-9);
   }
}

BOOST_AUTO_TEST_CASE(test_delta_hAA_2loopQCD_for_squark_loop_threshold)
{
   // switched off near the Coulomb singularity at mH = 2 m
   const double mH = 1000.;
   const double msq = mH / 2;

   BOOST_CHECK_EQUAL(
      delta_hAA_2loopQCD_for_squark_loop(mH, msq * (1 + 1e-3), msq), 0.);
   BOOST_CHECK_EQUAL(
      delta_hAA_2loopQCD_for_squark_loop(mH, msq * (1 - 1e-3), msq), 0.);
}
