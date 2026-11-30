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
#define BOOST_TEST_MODULE test_fermion_pion_decay

#include <boost/test/unit_test.hpp>

#include "decays/decay_functions.hpp"

#include <cmath>
#include <complex>
#include <numbers>

using namespace flexiblesusy;

namespace
{

constexpr double g = 0.65;
constexpr double G_F = 1.1663787e-5;
constexpr double V_ud = 0.974;

/// wino limit, e.g. eq. (2.2) of hep-ph/9607421 or Ibe et al., 1212.5989
double wino_limit(double dm)
{
   const double f_pi = pion_decay_constant;
   const double m_pi = pion_charged_mass;
   return 2. * G_F * G_F * V_ud * V_ud * f_pi * f_pi * dm * dm * dm /
          std::numbers::pi * std::sqrt(1. - m_pi * m_pi / (dm * dm));
}

} // anonymous namespace

// a pure wino: chi+ -> chi0 pi+ with cL = cR = g
BOOST_AUTO_TEST_CASE(test_wino_limit)
{
   for (const double dm : {0.16, 0.3, 1.}) {
      const double m_out = 1000.;
      const double width =
         fermion_to_fermion_pion_width(m_out + dm, m_out, g, g, g, G_F, V_ud);
      BOOST_TEST_MESSAGE("Delta m = " << dm << ": width = " << width
                                      << ", wino limit = " << wino_limit(dm));
      // corrections of order Delta m/m
      BOOST_CHECK_CLOSE_FRACTION(width, wino_limit(dm), 2e-3);
   }
}

// closed below the pion mass; invariant under a common phase of the couplings
BOOST_AUTO_TEST_CASE(test_threshold_and_phase)
{
   const double m_out = 300.;

   BOOST_CHECK_EQUAL(
      fermion_to_fermion_pion_width(m_out + 0.9 * pion_charged_mass, m_out, g,
                                    g, g, G_F, V_ud),
      0.);

   const std::complex<double> cL(0.3, -0.2), cR(-0.1, 0.4);
   const std::complex<double> phase = std::polar(1., 0.7);
   const double w1 =
      fermion_to_fermion_pion_width(m_out + 0.5, m_out, cL, cR, g, G_F, V_ud);
   const double w2 = fermion_to_fermion_pion_width(
      m_out + 0.5, m_out, phase * cL, phase * cR, g, G_F, V_ud);
   BOOST_CHECK_GT(w1, 0.);
   BOOST_CHECK_CLOSE_FRACTION(w1, w2, 1e-14);
}
