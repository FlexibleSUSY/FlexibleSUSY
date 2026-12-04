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
#define BOOST_TEST_MODULE test_oblique_parameters

#include <boost/test/unit_test.hpp>

#include "loop_libraries/loop_library.hpp"
#include "oblique_parameters.hpp"

#include <cmath>
#include <numbers>

using namespace flexiblesusy;
using namespace flexiblesusy::oblique_parameters;

namespace
{

constexpr double Pi = std::numbers::pi;

double sqr(double x) { return x * x; }

SM_reference make_sm(double scale, double rMS)
{
   SM_reference sm;
   sm.e = 0.31;
   sm.mw = 80.;
   sm.mz = 91.;
   sm.mh = 125.;
   sm.mu = {0.002, 1.2, 165.};
   sm.md = {0.004, 0.09, 2.8};
   sm.me = {0.000511, 0.105, 1.77};
   sm.scale = scale;
   sm.rMS = rMS;
   return sm;
}

/// S, T, U of the SM reference `model' with respect to `sm'
Oblique_parameters stu(const SM_reference& model, const SM_reference& sm)
{
   const double mz_ext = 91.1876, mw_ext = 80.37;
   const auto se = calculate_sm_self_energies(model, mz_ext, mw_ext);
   return calculate_oblique_parameters(se, sm, mz_ext, mw_ext);
}

/// Veltman's function for the contribution of a fermion doublet to Delta rho
double F(double x, double y)
{
   if (std::abs(x - y) < 1e-10 * (x + y)) {
      return 0.;
   }
   if (y == 0. || x == 0.) {
      return x + y;
   }
   return x + y - 2. * x * y / (x - y) * std::log(x / y);
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_sm_reference_vanishes)
{
   Loop_library::set(0);

   const auto sm = make_sm(200., 1.);
   const auto r = stu(sm, sm);

   BOOST_CHECK_SMALL(r.S, 1e-14);
   BOOST_CHECK_SMALL(r.T, 1e-14);
   BOOST_CHECK_SMALL(r.U, 1e-14);
}

// differences of SM-like self-energies are UV finite, so S, T, U must
// not depend on the renormalization scale nor on the scheme
BOOST_AUTO_TEST_CASE(test_scale_and_scheme_independence)
{
   Loop_library::set(0);

   const auto modify = [](SM_reference sm) {
      sm.mh = 400.;
      sm.mu[2] = 200.;
      sm.me[2] = 50.;
      return sm;
   };

   const auto r1 = stu(modify(make_sm(91., 1.)), make_sm(91., 1.));
   const auto r2 = stu(modify(make_sm(3000., 1.)), make_sm(3000., 1.));
   const auto r3 = stu(modify(make_sm(500., 0.)), make_sm(500., 0.));

   BOOST_TEST_MESSAGE("S = " << r1.S << ", T = " << r1.T << ", U = " << r1.U);

   BOOST_CHECK_CLOSE_FRACTION(r1.S, r2.S, 1e-9);
   BOOST_CHECK_CLOSE_FRACTION(r1.T, r2.T, 1e-9);
   BOOST_CHECK_CLOSE_FRACTION(r1.U, r2.U, 1e-9);
   BOOST_CHECK_CLOSE_FRACTION(r1.S, r3.S, 1e-9);
   BOOST_CHECK_CLOSE_FRACTION(r1.T, r3.T, 1e-9);
   BOOST_CHECK_CLOSE_FRACTION(r1.U, r3.U, 1e-9);
}

// T from a change of the top quark mass: Veltman,
// Nucl. Phys. B 123 (1977) 89; Peskin, Takeuchi, Phys. Rev. D 46 (1992) 381
BOOST_AUTO_TEST_CASE(test_top_quark_T)
{
   Loop_library::set(0);

   const auto sm = make_sm(173., 1.);
   auto model = sm;
   model.mu[2] = 250.;

   const auto r = stu(model, sm);

   const double sw2 = 1. - sqr(sm.mw / sm.mz);
   const double mb2 = sqr(sm.md[2]);
   const double T_expected = 3. / (16. * Pi * sw2 * sqr(sm.mw)) *
                             (F(sqr(model.mu[2]), mb2) - F(sqr(sm.mu[2]), mb2));

   BOOST_CHECK_CLOSE_FRACTION(r.T, T_expected, 1e-9);
}

// T from a heavy charged lepton: a lepton doublet (0, m) gives
// Delta rho = g^2/(64 pi^2 MW^2) F(m^2, 0)
BOOST_AUTO_TEST_CASE(test_heavy_lepton_T)
{
   Loop_library::set(0);

   const auto sm = make_sm(173., 1.);
   auto model = sm;
   model.me[2] = 300.;

   const auto r = stu(model, sm);

   const double sw2 = 1. - sqr(sm.mw / sm.mz);
   const double T_expected = 1. / (16. * Pi * sw2 * sqr(sm.mw)) *
                             (F(sqr(model.me[2]), 0.) - F(sqr(sm.me[2]), 0.));

   BOOST_CHECK_CLOSE_FRACTION(r.T, T_expected, 1e-9);
}

// heavy Higgs boson: S = 1/(12 pi) log(mh^2/mh_ref^2),
// T = -3/(16 pi cw^2) log(mh^2/mh_ref^2) up to O(MZ^2/mh^2)
// [Peskin, Takeuchi, Phys. Rev. D 46 (1992) 381]
BOOST_AUTO_TEST_CASE(test_heavy_higgs)
{
   Loop_library::set(0);

   const auto sm = make_sm(1000., 1.);
   auto model = sm;
   auto ref = sm;
   ref.mh = 1000.;
   model.mh = 4000.;

   const auto r = stu(model, ref);

   const double cw2 = sqr(sm.mw / sm.mz);
   const double L = std::log(sqr(model.mh / ref.mh));

   BOOST_TEST_MESSAGE("S = " << r.S << ", T = " << r.T << ", U = " << r.U);

   BOOST_CHECK_CLOSE_FRACTION(r.S, L / (12. * Pi), 0.03);
   BOOST_CHECK_CLOSE_FRACTION(r.T, -3. * L / (16. * Pi * cw2), 0.03);
   BOOST_CHECK_SMALL(r.U, 1e-3);
}
