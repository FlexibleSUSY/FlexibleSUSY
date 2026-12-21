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
#include "observables/lfv_running/matching_cache.hpp"
#include "observables/lfv_running/running.hpp"
#include "observables/lfv_running/wet_adm.hpp"

#include <array>
#include <cmath>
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

BOOST_AUTO_TEST_CASE(test_semileptonic_round_trip)
{
   for (const auto& [i, o] : transitions) {
      const auto sector = get_sector(i, o);
      Semileptonic_matching m;
      for (int q = 0; q < n_quarks; ++q) {
         for (int n = 0; n < 10; ++n) {
            m.quarks.at(q).at(n) = {std::sin(1. + n + 10 * q),
                                    std::cos(2. + 3 * n - q)};
         }
      }
      const auto c = semileptonic_to_jms(sector, m);
      for (int q = 0; q < n_quarks; ++q) {
         const auto amp = jms_to_semileptonic(sector, static_cast<Quark>(q), c);
         for (int n = 0; n < 10; ++n) {
            BOOST_CHECK_SMALL(std::abs(amp.at(n) - m.quarks.at(q).at(n)),
                              1e-15);
         }
      }
      // no leptonic coefficients
      const auto& data = detail::get_lepton_basis_data(sector);
      BOOST_CHECK_EQUAL(c(data.dipole_oi), 0.);
      BOOST_CHECK_EQUAL(c(data.dipole_io), 0.);
      BOOST_CHECK(jms_to_amplitude(sector, o, c) == Amplitude{});
   }
}

// the semileptonic operators of the JMS basis for mu -> e and the u and b
// quarks, by hand from their definitions (L = C O + h.c.):
// S_eu^RL = (ebar P_R e)(ubar P_L u), S_eu^RR = (ebar P_R e)(ubar P_R u),
// T_eu^RR = (ebar sigma P_R e)(ubar sigma P_R u), V_eu^LR = (ebar gamma P_L
// e)(ubar gamma P_R u), V_ue^LR = (ubar gamma P_L u)(ebar gamma P_R e); an
// operator with lepton indices 21 enters mu -> e through its h.c.
BOOST_AUTO_TEST_CASE(test_semileptonic_by_hand)
{
   const std::complex<double> z{0.3, -0.8};
   const auto check = [&](Quark q, int n, const char* key, bool conj) {
      Semileptonic_matching m;
      m.quarks.at(static_cast<int>(q)).at(n) = z;
      const auto c = semileptonic_to_jms(Sector::mue, m);
      const int k = index_jms(Sector::mue, key);
      BOOST_REQUIRE(k >= 0);
      BOOST_CHECK_EQUAL(c(k), conj ? std::conj(z) : z);
      BOOST_CHECK_EQUAL(c.cwiseAbs().sum(), std::abs(z));
   };
   check(Quark::u, 2, "SeuRL_1211", false); // SRL
   check(Quark::u, 1, "SeuRL_2111", true);  // SLR
   check(Quark::u, 3, "SeuRR_1211", false); // SRR
   check(Quark::u, 0, "SeuRR_2111", true);  // SLL
   check(Quark::u, 9, "TeuRR_1211", false); // TRR
   check(Quark::u, 8, "TeuRR_2111", true);  // TLL
   check(Quark::u, 5, "VeuLR_1211", false); // VLR
   check(Quark::u, 6, "VueLR_1112", false); // VRL
   check(Quark::b, 4, "VedLL_1233", false); // VLL
   check(Quark::b, 6, "VdeLR_3312", false); // VRL
   check(Quark::b, 8, "TedRR_2133", true);  // TLL
}

/**
 * The matching shared between the LFV observables of a point is computed
 * once for each function (id) and pair of generations, and every time
 * without a cache.
 */
BOOST_AUTO_TEST_CASE(test_matching_cache)
{
   static constexpr char id_a{};
   static constexpr char id_b{};
   int calls = 0;
   const auto leptonic = [&calls](double dl) {
      return [&calls, dl] {
         ++calls;
         Leptonic_matching m;
         m.DL = dl;
         return m;
      };
   };

   Matching_cache cache;
   BOOST_CHECK_EQUAL(shared(&cache, &id_a, 1, 0, leptonic(1.)).DL, 1.);
   BOOST_CHECK_EQUAL(shared(&cache, &id_a, 1, 0, leptonic(2.)).DL, 1.);
   BOOST_CHECK_EQUAL(calls, 1);
   BOOST_CHECK_EQUAL(shared(&cache, &id_b, 1, 0, leptonic(3.)).DL, 3.);
   BOOST_CHECK_EQUAL(shared(&cache, &id_a, 2, 0, leptonic(4.)).DL, 4.);
   BOOST_CHECK_EQUAL(shared(&cache, &id_a, 2, 1, leptonic(5.)).DL, 5.);
   BOOST_CHECK_EQUAL(calls, 4);
   BOOST_CHECK_EQUAL(shared(&cache, &id_b, 1, 0, leptonic(6.)).DL, 3.);
   BOOST_CHECK_EQUAL(calls, 4);

   // the other type has its own entries, also for the same key
   const auto conversion = [&calls] {
      ++calls;
      Conversion_matching m;
      m.semileptonic.quarks[0][4] = 7.;
      return m;
   };
   BOOST_CHECK_EQUAL(
      shared(&cache, &id_a, 1, 0, conversion).semileptonic.quarks[0][4], 7.);
   BOOST_CHECK_EQUAL(calls, 5);
   BOOST_CHECK_EQUAL(shared(&cache, &id_a, 1, 0, leptonic(8.)).DL, 1.);

   // without a cache
   BOOST_CHECK_EQUAL(shared(nullptr, &id_a, 1, 0, leptonic(9.)).DL, 9.);
   BOOST_CHECK_EQUAL(shared(nullptr, &id_a, 1, 0, leptonic(9.)).DL, 9.);
   BOOST_CHECK_EQUAL(calls, 7);
}
