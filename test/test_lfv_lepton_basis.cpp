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

/**
 * Tests the change of basis between the four-lepton coefficients of
 * BrLTo3L and the JMS basis (src/observables/lfv_running/lepton_basis.hpp)
 * with the values of utils/generate_lfv_lepton_basis.py, which derives it
 * from the Dirac algebra and checks it against BrLTo3L's Fierz
 * transformation and FlexibleSUSY's mapping to the flavio basis.  The
 * reference values are in test/data/lfv_wet_running/lepton_basis.txt.
 */

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_lfv_lepton_basis

#include <boost/test/unit_test.hpp>

#include "error.hpp"
#include "observables/lfv_running/lepton_basis.hpp"
#include "observables/lfv_running/wet_adm.hpp"

#include <array>
#include <complex>
#include <fstream>
#include <istream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

using namespace flexiblesusy::lfv_running;

namespace
{

Sector to_sector(const std::string& name)
{
   if (name == "mue") {
      return Sector::mue;
   }
   if (name == "mutau") {
      return Sector::mutau;
   }
   if (name == "taue") {
      return Sector::taue;
   }
   BOOST_FAIL("unknown sector " << name);
   return Sector::mue;
}

Amplitude read_amplitude(std::istream& is)
{
   Amplitude amp{};
   for (auto& x : amp) {
      double re = 0;
      double im = 0;
      is >> re >> im;
      x = {re, im};
   }
   return amp;
}

void expect_separator(std::istream& is)
{
   std::string sep;
   is >> sep;
   BOOST_REQUIRE_EQUAL(sep, ";");
}

std::vector<std::string> read_lines()
{
   std::ifstream file("test/data/lfv_wet_running/lepton_basis.txt");
   BOOST_REQUIRE(file.good());
   std::vector<std::string> lines;
   std::string line;
   while (std::getline(file, line)) {
      if (!line.empty() && line[0] != '#') {
         lines.push_back(line);
      }
   }
   return lines;
}

const std::array<std::pair<int, int>, 3> transitions = {
   {{1, 0}, {2, 1}, {2, 0}}};

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_reference)
{
   const auto lines = read_lines();
   BOOST_REQUIRE_EQUAL(lines.size(), 9U);

   for (const auto& line : lines) {
      std::istringstream is(line);
      std::string sector_name;
      int a = 0;
      is >> sector_name >> a;
      const auto sector = to_sector(sector_name);
      expect_separator(is);
      Leptonic_matching m;
      m.mass = 1.;
      m.penguins.at(a) = read_amplitude(is);
      expect_separator(is);
      m.boxes.at(a) = read_amplitude(is);
      expect_separator(is);

      const auto c = leptonic_to_jms(sector, m);

      Coefficients expected = Coefficients::Zero(n_operators);
      int key = 0;
      double re = 0;
      double im = 0;
      while (is >> key >> re >> im) {
         expected(key) = {re, im};
      }

      BOOST_TEST_MESSAGE(sector_name << " a = " << a);
      BOOST_CHECK_SMALL((c - expected).cwiseAbs().maxCoeff(), 1e-13);
   }
}

/// the boxes are the full amplitude: converting there and back gives them
BOOST_AUTO_TEST_CASE(test_round_trip)
{
   const auto lines = read_lines();
   for (const auto& line : lines) {
      std::istringstream is(line);
      std::string sector_name;
      int a = 0;
      is >> sector_name >> a;
      const auto sector = to_sector(sector_name);
      expect_separator(is);
      read_amplitude(is);
      expect_separator(is);
      Leptonic_matching m;
      m.mass = 1.;
      m.boxes.at(a) = read_amplitude(is);

      const auto amp = jms_to_amplitude(sector, a, leptonic_to_jms(sector, m));
      for (int n = 0; n < 10; ++n) {
         BOOST_CHECK_SMALL(std::abs(amp.at(n) - m.boxes.at(a).at(n)), 1e-13);
      }
   }
}

BOOST_AUTO_TEST_CASE(test_dipoles)
{
   for (const auto& [i, o] : transitions) {
      const auto sector = get_sector(i, o);
      Leptonic_matching m;
      m.DL = {0.3, -0.7};
      m.DR = {-1.1, 0.2};
      m.mass = 1.7;
      const auto c = leptonic_to_jms(sector, m);
      const auto& names = detail::get_sector_data(sector).jms_names;
      const std::string oi =
         "egamma_" + std::to_string(o + 1) + std::to_string(i + 1);
      const std::string io =
         "egamma_" + std::to_string(i + 1) + std::to_string(o + 1);
      for (int k = 0; k < n_operators; ++k) {
         if (names[k] == oi) {
            BOOST_CHECK_SMALL(std::abs(c(k) - m.DR * m.mass), 1e-15);
         } else if (names[k] == io) {
            BOOST_CHECK_SMALL(std::abs(c(k) - std::conj(m.DL) * m.mass), 1e-15);
         } else {
            BOOST_CHECK_EQUAL(c(k), 0.);
         }
      }
      const auto d = jms_to_dipoles(sector, c, m.mass);
      BOOST_CHECK_SMALL(std::abs(d[0] - m.DL), 1e-15);
      BOOST_CHECK_SMALL(std::abs(d[1] - m.DR), 1e-15);
   }
}

BOOST_AUTO_TEST_CASE(test_sectors)
{
   BOOST_CHECK(get_sector(1, 0) == Sector::mue);
   BOOST_CHECK(get_sector(2, 1) == Sector::mutau);
   BOOST_CHECK(get_sector(2, 0) == Sector::taue);
   BOOST_CHECK_THROW(get_sector(0, 1), flexiblesusy::SetupError);
   BOOST_CHECK_THROW(
      jms_to_amplitude(Sector::mue, 3, Coefficients::Zero(n_operators)),
      flexiblesusy::SetupError);
}
