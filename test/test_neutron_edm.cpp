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
#define BOOST_TEST_MODULE test_neutron_edm

#include <boost/test/unit_test.hpp>

#include "lowe.h"
#include "neutron_edm.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>

using namespace flexiblesusy;
using namespace flexiblesusy::neutron_edm;

namespace
{

// state: d_u, d_d, d_s, cd_u, cd_d, cd_s
using State = std::array<double, 6>;

/// right-hand side of the RGEs d/d(ln mu)
State rhs(const State& y, double alpha_s)
{
   constexpr double Qu = 2. / 3., Qd = -1. / 3.;
   const double a = alpha_s / (4 * std::numbers::pi);
   return {a * (8. / 3. * y[0] + 32. / 3. * Qu * y[3]),
           a * (8. / 3. * y[1] + 32. / 3. * Qd * y[4]),
           a * (8. / 3. * y[2] + 32. / 3. * Qd * y[5]),
           a * 4. / 3. * y[3],
           a * 4. / 3. * y[4],
           a * 4. / 3. * y[5]};
}

/// numerical integration of the RGEs with RK4 in ln(mu)
Quark_dipoles run_numerically(const Quark_dipoles& d, double from, double to,
                              const softsusy::QedQcd& qedqcd)
{
   State y{d.d_u, d.d_d, d.d_s, d.cd_u, d.cd_d, d.cd_s};
   const int steps = 100000;
   const double h = std::log(to / from) / steps;

   const auto add = [](const State& a, const State& b, double c) {
      State r{};
      for (std::size_t i = 0; i < a.size(); i++) {
         r[i] = a[i] + c * b[i];
      }
      return r;
   };

   for (int i = 0; i < steps; i++) {
      const double t = std::log(from) + i * h;
      const double a1 = alpha_s_lo(std::exp(t), qedqcd);
      const double a2 = alpha_s_lo(std::exp(t + h / 2), qedqcd);
      const double a3 = alpha_s_lo(std::exp(t + h), qedqcd);
      const State k1 = rhs(y, a1);
      const State k2 = rhs(add(y, k1, h / 2), a2);
      const State k3 = rhs(add(y, k2, h / 2), a2);
      const State k4 = rhs(add(y, k3, h), a3);
      for (std::size_t k = 0; k < y.size(); k++) {
         y[k] += h / 6 * (k1[k] + 2 * k2[k] + 2 * k3[k] + k4[k]);
      }
   }

   return {y[0], y[1], y[2], y[3], y[4], y[5]};
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_alpha_s_lo)
{
   const softsusy::QedQcd qedqcd;

   BOOST_CHECK_CLOSE_FRACTION(alpha_s_lo(qedqcd.displayPoleMZ(), qedqcd),
                              qedqcd.displayAlphaSInput(), 1e-14);

   // continuity at the flavour thresholds
   for (const double m :
        {qedqcd.displayMcMc(), qedqcd.displayMbMb(), qedqcd.displayPoleMt()}) {
      BOOST_CHECK_CLOSE_FRACTION(alpha_s_lo(m * (1 - 1e-10), qedqcd),
                                 alpha_s_lo(m * (1 + 1e-10), qedqcd), 1e-8);
   }

   // one-loop running with nf = 5 between mb and mt
   const double mz = qedqcd.displayPoleMZ();
   const double as = qedqcd.displayAlphaSInput();
   const double expected =
      1. / (1. / as +
            (11. - 10. / 3.) / (2 * std::numbers::pi) * std::log(10. / mz));
   BOOST_CHECK_CLOSE_FRACTION(alpha_s_lo(10., qedqcd), expected, 1e-14);
}

BOOST_AUTO_TEST_CASE(test_running_analytic_vs_numeric)
{
   const softsusy::QedQcd qedqcd;
   const Quark_dipoles d{1e-13, -2e-13, 3e-13, 4e-13, -5e-13, 6e-13};

   for (const double high : {50., 500., 3000.}) {
      for (const double low : {1., 2.}) {
         const auto analytic = run_dipoles(d, high, low, qedqcd);
         const auto numeric = run_numerically(d, high, low, qedqcd);
         BOOST_CHECK_CLOSE_FRACTION(analytic.d_u, numeric.d_u, 1e-9);
         BOOST_CHECK_CLOSE_FRACTION(analytic.d_d, numeric.d_d, 1e-9);
         BOOST_CHECK_CLOSE_FRACTION(analytic.d_s, numeric.d_s, 1e-9);
         BOOST_CHECK_CLOSE_FRACTION(analytic.cd_u, numeric.cd_u, 1e-9);
         BOOST_CHECK_CLOSE_FRACTION(analytic.cd_d, numeric.cd_d, 1e-9);
         BOOST_CHECK_CLOSE_FRACTION(analytic.cd_s, numeric.cd_s, 1e-9);
      }
   }
}

BOOST_AUTO_TEST_CASE(test_running_inverse)
{
   const softsusy::QedQcd qedqcd;
   const Quark_dipoles d{1e-13, -2e-13, 3e-13, 4e-13, -5e-13, 6e-13};
   const auto back =
      run_dipoles(run_dipoles(d, 1000., 1., qedqcd), 1., 1000., qedqcd);

   BOOST_CHECK_CLOSE_FRACTION(back.d_u, d.d_u, 1e-12);
   BOOST_CHECK_CLOSE_FRACTION(back.d_d, d.d_d, 1e-12);
   BOOST_CHECK_CLOSE_FRACTION(back.d_s, d.d_s, 1e-12);
   BOOST_CHECK_CLOSE_FRACTION(back.cd_u, d.cd_u, 1e-12);
   BOOST_CHECK_CLOSE_FRACTION(back.cd_d, d.cd_d, 1e-12);
   BOOST_CHECK_CLOSE_FRACTION(back.cd_s, d.cd_s, 1e-12);
}

BOOST_AUTO_TEST_CASE(test_neutron_edm_hadronic)
{
   const softsusy::QedQcd qedqcd;

   // quark EDMs at 2 GeV: tensor charges
   {
      const Quark_dipoles d{1e-13, -2e-13, 3e-13, 0., 0., 0.};
      const double expected = 0.784 * d.d_d - 0.204 * d.d_u - 0.0027 * d.d_s;
      BOOST_CHECK_CLOSE_FRACTION(calculate_neutron_edm(d, 2., qedqcd), expected,
                                 1e-14);
   }

   // chromo-EDMs at 2 GeV: they mix into the EDMs below 2 GeV only
   // through the sum rule scale (1 GeV), the EDM part is taken at 2 GeV
   {
      const Quark_dipoles d{0., 0., 0., 4e-13, -5e-13, 6e-13};
      const auto at_1 = run_dipoles(d, 2., 1., qedqcd);
      const double expected = 1.1 * at_1.cd_d + 0.55 * at_1.cd_u;
      BOOST_CHECK_CLOSE_FRACTION(calculate_neutron_edm(d, 2., qedqcd), expected,
                                 1e-14);
   }

   // the strange chromo-EDM enters only through its mixing into the
   // strange EDM (no sum-rule term with the Peccei-Quinn mechanism)
   {
      const Quark_dipoles d{0., 0., 0., 0., 0., 6e-13};
      const auto at_2 = run_dipoles(d, 1000., 2., qedqcd);
      BOOST_CHECK_CLOSE_FRACTION(calculate_neutron_edm(d, 1000., qedqcd),
                                 -0.0027 * at_2.d_s, 1e-12);
   }

   // linearity
   {
      const Quark_dipoles d1{1e-13, -2e-13, 3e-13, 4e-13, -5e-13, 6e-13};
      const Quark_dipoles d2{-3e-13, 1e-13, 2e-13, 1e-13, 2e-13, -1e-13};
      const Quark_dipoles sum{d1.d_u + d2.d_u,   d1.d_d + d2.d_d,
                              d1.d_s + d2.d_s,   d1.cd_u + d2.cd_u,
                              d1.cd_d + d2.cd_d, d1.cd_s + d2.cd_s};
      BOOST_CHECK_CLOSE_FRACTION(calculate_neutron_edm(sum, 1000., qedqcd),
                                 calculate_neutron_edm(d1, 1000., qedqcd) +
                                    calculate_neutron_edm(d2, 1000., qedqcd),
                                 1e-12);
   }
}

BOOST_AUTO_TEST_CASE(test_mixing_sign)
{
   // running down, eta = alpha_s(high)/alpha_s(low) < 1 and a_c < a_e,
   // so the mixing term -8 Q (eta^a_c - eta^a_e) cd has the sign of
   // -Q cd: a down-quark chromo-EDM induces an EDM of the same sign, an
   // up-quark chromo-EDM one of the opposite sign
   const softsusy::QedQcd qedqcd;
   const Quark_dipoles d{0., 0., 0., 1e-13, 1e-13, 0.};
   const auto low = run_dipoles(d, 1000., 2., qedqcd);

   BOOST_CHECK_GT(low.d_d, 0.);
   BOOST_CHECK_LT(low.d_u, 0.);
   // chromo-EDMs (without the quark mass factored out) decrease towards
   // low scales (gamma_c = 4/3 > 0)
   BOOST_CHECK_LT(low.cd_d, d.cd_d);
}
