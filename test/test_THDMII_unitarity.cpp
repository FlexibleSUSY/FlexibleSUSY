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
#define BOOST_TEST_MODULE test_THDMII_unitarity

#include <boost/test/unit_test.hpp>

#include "THDMII_mass_eigenstates.hpp"
#include "THDMII_unitarity.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <random>

using namespace flexiblesusy;

namespace
{

struct Lambdas {
   double l1, l2, l3, l4, l5;
};

/**
 * max |eigenvalue| of the s -> infinity scattering matrix of the
 * Z2-symmetric 2HDM, divided by 16 pi, for the potential
 * V = l1/2 |H1|^4 + l2/2 |H2|^4 + l3 |H1|^2 |H2|^2 + l4 |H1^+ H2|^2
 *     + l5/2 [(H1^+ H2)^2 + h.c.]
 * [hep-ph/0006035, hep-ph/0508020].  It doesn't depend on tan(beta)
 * or on the masses.
 */
double max_eigenvalue_analytic(Lambdas const& l)
{
   const double sum = l.l1 + l.l2;
   const double diff = l.l1 - l.l2;
   const std::array<double, 12> eigenvalues{
      1.5 * sum +
         std::sqrt(2.25 * diff * diff + (2 * l.l3 + l.l4) * (2 * l.l3 + l.l4)),
      1.5 * sum -
         std::sqrt(2.25 * diff * diff + (2 * l.l3 + l.l4) * (2 * l.l3 + l.l4)),
      0.5 * (sum + std::sqrt(diff * diff + 4 * l.l4 * l.l4)),
      0.5 * (sum - std::sqrt(diff * diff + 4 * l.l4 * l.l4)),
      0.5 * (sum + std::sqrt(diff * diff + 4 * l.l5 * l.l5)),
      0.5 * (sum - std::sqrt(diff * diff + 4 * l.l5 * l.l5)),
      l.l3 + 2 * l.l4 + 3 * l.l5,
      l.l3 + 2 * l.l4 - 3 * l.l5,
      l.l3 + l.l5,
      l.l3 - l.l5,
      l.l3 + l.l4,
      l.l3 - l.l4,
   };

   double result = 0.;
   for (const double e : eigenvalues) {
      result = std::max(result, std::abs(e));
   }

   return result / (16 * std::numbers::pi);
}

/// THDMII model with the given quartic couplings (in the convention of
/// max_eigenvalue_analytic) and tan(beta)
THDMII_mass_eigenstates make_model(Lambdas const& l, double tan_beta)
{
   const double v = 246.;
   const double cos_beta = 1. / std::sqrt(1. + tan_beta * tan_beta);

   THDMII_mass_eigenstates model;
   model.set_g1(0.46);
   model.set_g2(0.65);
   model.set_g3(1.17);
   // FlexibleSUSY's THDM-II potential has Lambda1 |H1|^4, Lambda2 |H2|^4
   model.set_Lambda1(l.l1 / 2);
   model.set_Lambda2(l.l2 / 2);
   model.set_Lambda3(l.l3);
   model.set_Lambda4(l.l4);
   model.set_Lambda5(l.l5);
   model.set_Lambda6(0.);
   model.set_Lambda7(0.);
   model.set_M122(1000.);
   model.set_v1(v * cos_beta);
   model.set_v2(v * cos_beta * tan_beta);
   model.solve_ewsb_tree_level();
   model.calculate_DRbar_masses();

   return model;
}

} // anonymous namespace

// The two-particle states of identical scalars, |i j> and |j i>, must be
// counted once.  Counting both gave too large eigenvalues, which depended
// on the mixing (e.g. 0.274 instead of 0.244 at the example point).
BOOST_AUTO_TEST_CASE(test_analytic_eigenvalues)
{
   std::mt19937 gen(1);
   std::uniform_real_distribution<double> dist(-4., 4.);

   for (int i = 0; i < 20; ++i) {
      const Lambdas l{std::abs(dist(gen)), std::abs(dist(gen)), dist(gen),
                      dist(gen), dist(gen)};
      const double expected = max_eigenvalue_analytic(l);

      for (const double tan_beta : {1., 3., 10., 50.}) {
         const auto model = make_model(l, tan_beta);
         const auto result =
            THDMII_unitarity::max_scattering_eigenvalue_infinite_s(model);

         BOOST_TEST_MESSAGE("tan(beta) = " << tan_beta << ", expected "
                                           << expected << ", result "
                                           << result.maxAbsReEigenval);
         BOOST_CHECK_CLOSE_FRACTION(result.maxAbsReEigenval, expected, 1e-12);
         BOOST_CHECK_EQUAL(result.allowed, expected <= 0.5);
      }
   }
}

BOOST_AUTO_TEST_CASE(test_number_of_states)
{
   // 8 real scalar fields have 8 * 9 / 2 = 36 two-particle states
   const auto model = make_model({2., 0.2, 0.5, 0.8, -2.}, 10.);
   const auto result =
      THDMII_unitarity::max_scattering_eigenvalue_infinite_s(model);

   BOOST_CHECK_EQUAL(result.scatteringMatrix.rows(), 36);
   BOOST_CHECK_EQUAL(result.scatteringMatrix.cols(), 36);
}
