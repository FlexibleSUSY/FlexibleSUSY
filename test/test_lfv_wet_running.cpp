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
 * Running of the lepton-flavour-violating Wilson coefficients of the
 * weak effective theory, compared with the Python package wilson, from
 * which the reference values in test/data/lfv_wet_running/reference.txt
 * were calculated (utils/generate_lfv_wet_running.py --reference):
 * random complex coefficients of all 74 operators of each sector, run
 * - within one effective theory (wilson's rge.run_sector), with wilson's
 *   running parameters at the input and output scales;
 * - from 900 GeV across the b and c thresholds to 1 GeV (mue, with 4
 *   and 3 quark flavours) or 1.8 GeV (all sectors, 4 flavours)
 *   (wilson.Wilson.match_run), with wilson's running parameters at the
 *   input, threshold and output scales.
 */

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_lfv_wet_running

#include <boost/test/unit_test.hpp>

#include "lowe.h"
#include "observables/lfv_running/low_energy.hpp"
#include "observables/lfv_running/running.hpp"
#include "observables/lfv_running/wet_adm.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <fstream>
#include <istream>
#include <map>
#include <numbers>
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

Parameters read_parameters(std::istream& is)
{
   Parameters p;
   is >> p.alpha_s >> p.alpha_e >> p.m_u >> p.m_d >> p.m_s >> p.m_c >> p.m_b >>
      p.m_e >> p.m_mu >> p.m_tau;
   return p;
}

Coefficients read_coefficients(std::istream& is)
{
   Coefficients c(n_operators);
   for (int i = 0; i < n_operators; ++i) {
      double re = 0;
      double im = 0;
      is >> re >> im;
      c(i) = {re, im};
   }
   return c;
}

void expect_separator(std::istream& is)
{
   std::string sep;
   is >> sep;
   BOOST_REQUIRE_EQUAL(sep, ";");
}

std::vector<std::string> read_lines(const std::string& kind)
{
   std::ifstream file("test/data/lfv_wet_running/reference.txt");
   BOOST_REQUIRE(file.good());
   std::vector<std::string> lines;
   std::string line;
   while (std::getline(file, line)) {
      if (line.starts_with(kind + ' ')) {
         lines.push_back(line);
      }
   }
   return lines;
}

/// compares relative to the largest coefficient
void check(const Coefficients& result, const Coefficients& expected,
           double tolerance)
{
   const double scale = expected.cwiseAbs().maxCoeff();
   BOOST_REQUIRE(scale > 0);
   double max_diff = 0;
   for (int i = 0; i < n_operators; ++i) {
      max_diff = std::max(max_diff, std::abs(result(i) - expected(i)) / scale);
   }
   BOOST_TEST_MESSAGE("largest relative difference: " << max_diff);
   BOOST_CHECK_SMALL(max_diff, tolerance);
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_segments)
{
   const auto lines = read_lines("segment");
   BOOST_REQUIRE_EQUAL(lines.size(), 10);

   for (const auto& line : lines) {
      std::istringstream is(line);
      std::string kind;
      std::string sector;
      int f = 0;
      double scale_in = 0;
      double scale_out = 0;
      is >> kind >> sector >> f >> scale_in >> scale_out;
      expect_separator(is);
      const auto p_in = read_parameters(is);
      expect_separator(is);
      const auto p_out = read_parameters(is);
      expect_separator(is);
      const auto c_in = read_coefficients(is);
      expect_separator(is);
      const auto c_out = read_coefficients(is);

      BOOST_TEST_MESSAGE(sector << ", f = " << f << ": " << scale_in << " -> "
                                << scale_out << " GeV");
      check(run_segment(to_sector(sector), c_in, f, p_in, p_out), c_out, 1e-12);
   }
}

BOOST_AUTO_TEST_CASE(test_full_runs)
{
   const auto lines = read_lines("full");
   BOOST_REQUIRE_EQUAL(lines.size(), 5);

   for (const auto& line : lines) {
      std::istringstream is(line);
      std::string kind;
      std::string sector;
      int f_out = 0;
      double scale_in = 0;
      double scale_out = 0;
      std::size_t n_points = 0;
      is >> kind >> sector >> f_out >> scale_in >> scale_out;
      expect_separator(is);
      is >> n_points;
      expect_separator(is);
      std::map<std::pair<double, int>, Parameters> points;
      for (std::size_t k = 0; k < n_points; ++k) {
         double scale = 0;
         int f = 0;
         is >> scale >> f;
         points[{scale, f}] = read_parameters(is);
      }
      expect_separator(is);
      const auto c_in = read_coefficients(is);
      expect_separator(is);
      const auto c_out = read_coefficients(is);

      const auto parameters = [&](double scale, int f) {
         const auto it = points.find({scale, f});
         BOOST_REQUIRE_MESSAGE(it != points.end(), "no parameters at "
                                                      << scale
                                                      << " GeV, f = " << f);
         return it->second;
      };

      BOOST_TEST_MESSAGE(sector << ": " << scale_in << " -> " << scale_out
                                << " GeV, f_out = " << f_out);
      check(run(to_sector(sector), c_in, scale_in, scale_out, f_out, parameters,
                {}, QED_log::alpha_s_clock),
            c_out, 1e-12);
   }
}

BOOST_AUTO_TEST_CASE(test_basis_translation)
{
   for (const auto sector : {Sector::mue, Sector::mutau, Sector::taue}) {
      Coefficients c(n_operators);
      for (int i = 0; i < n_operators; ++i) {
         c(i) = {std::sin(1. + i), std::cos(2. + 3 * i)};
      }
      check(jms_to_flavio(sector, flavio_to_jms(sector, c)), c, 1e-14);
      check(flavio_to_jms(sector, jms_to_flavio(sector, c)), c, 1e-14);
   }

   BOOST_CHECK_EQUAL(index_jms(Sector::mue, "egamma_12"), 72);
   BOOST_CHECK_EQUAL(index_flavio(Sector::mue, "Cgamma_mue"), 0);
   BOOST_CHECK_EQUAL(index_jms(Sector::mue, "no_such_operator"), -1);
}

/**
 * QED-only running of the leptonic operators: compared with the full
 * running (run_segment, f = 3) from 1.28 to 1 GeV for leptonic input,
 * with the logarithm counted as in run_segment (alpha_s as the clock),
 * the results agree up to QCD corrections of the normalized dipole.  For
 * the dipole alone the result is 1 + (alpha_e/(4 pi)) 16 log(mu/mu0).
 */
/**
 * run_segment keeps the last few evolution matrices: running other
 * coefficients over the same segment, or the same coefficients again
 * after other segments (more than the cache holds), gives the same
 * results, and a segment with other parameters a different one.
 */
BOOST_AUTO_TEST_CASE(test_segment_cache)
{
   struct Segment {
      Sector sector;
      int f;
      Parameters p_in;
      Parameters p_out;
      Coefficients c_in;
   };
   std::vector<Segment> segments;
   for (const auto& line : read_lines("segment")) {
      std::istringstream is(line);
      std::string kind;
      std::string sector;
      int f = 0;
      double scale_in = 0;
      double scale_out = 0;
      is >> kind >> sector >> f >> scale_in >> scale_out;
      expect_separator(is);
      const auto p_in = read_parameters(is);
      expect_separator(is);
      const auto p_out = read_parameters(is);
      expect_separator(is);
      const auto c_in = read_coefficients(is);
      segments.push_back({.sector = to_sector(sector),
                          .f = f,
                          .p_in = p_in,
                          .p_out = p_out,
                          .c_in = c_in});
   }
   BOOST_REQUIRE_GT(segments.size(), 6);

   const auto run = [](const Segment& s, const Coefficients& c) {
      return run_segment(s.sector, c, s.f, s.p_in, s.p_out);
   };

   std::vector<Coefficients> first;
   first.reserve(segments.size());
   for (const auto& s : segments) {
      first.push_back(run(s, s.c_in));
   }

   const std::complex<double> factor(0.3, -1.7);
   for (std::size_t k = 0; k < segments.size(); ++k) {
      const auto& s = segments[k];
      BOOST_CHECK(run(s, s.c_in) == first[k]);
      check(run(s, (factor * s.c_in).eval()), (factor * first[k]).eval(),
            1e-14);
   }

   auto other = segments.front();
   other.p_out.alpha_s *= 1.01;
   BOOST_CHECK(run(other, other.c_in) != first.front());
}

BOOST_AUTO_TEST_CASE(test_qed_leptonic)
{
   const auto lines = read_lines("segment");
   for (const auto& line : lines) {
      std::istringstream is(line);
      std::string kind;
      std::string sector;
      int f = 0;
      double scale_in = 0;
      double scale_out = 0;
      is >> kind >> sector >> f >> scale_in >> scale_out;
      if (sector != "mue" || f != 3) {
         continue;
      }
      expect_separator(is);
      const auto p_in = read_parameters(is);
      expect_separator(is);
      const auto p_out = read_parameters(is);
      expect_separator(is);
      auto c_in = read_coefficients(is);

      const auto& names = detail::get_sector_data(Sector::mue).jms_names;
      for (int i = 0; i < n_operators; ++i) {
         const auto n = names[i];
         if (!(n.starts_with("egamma") || n.starts_with("Vee") ||
               n.starts_with("See"))) {
            c_in(i) = 0;
         }
      }

      const auto full = run_segment(Sector::mue, c_in, 3, p_in, p_out);
      // wilson counts the QED logarithm with the one-loop alpha_s clock,
      // (2 pi/beta_0) (1/alpha_s(out) - 1/alpha_s(in)), which differs
      // from log(scale_out/scale_in) by 30% at these scales
      const double beta_0 = 11. - 2. / 3. * 3;
      const double clock_log =
         2 * std::numbers::pi / beta_0 * (1 / p_out.alpha_s - 1 / p_in.alpha_s);
      const auto qed = run_qed_leptonic(Sector::mue, c_in, scale_in,
                                        scale_in * std::exp(clock_log), p_in);

      // compare the leptonic operators only (run_qed_leptonic drops the
      // semileptonic operators generated from the leptonic ones)
      Coefficients full_leptonic = Coefficients::Zero(n_operators);
      for (int i = 0; i < n_operators; ++i) {
         if (c_in(i) != 0.) {
            full_leptonic(i) = full(i);
         }
      }
      const double change = (full_leptonic - c_in).cwiseAbs().maxCoeff();
      const double diff = (full_leptonic - qed).cwiseAbs().maxCoeff();
      BOOST_TEST_MESSAGE(
         "largest change: " << change << ", largest difference: " << diff);
      BOOST_CHECK_LT(diff, 1e-3 * change);

      // dipole only
      Coefficients dipole = Coefficients::Zero(n_operators);
      const int idx = index_jms(Sector::mue, "egamma_12");
      dipole(idx) = 1.;
      const auto d =
         run_qed_leptonic(Sector::mue, dipole, 1., 0.1056583745, p_in);
      const double expected = 1. + p_in.alpha_e / (4 * std::numbers::pi) * 16 *
                                      std::log(0.1056583745);
      BOOST_CHECK_CLOSE_FRACTION(d(idx).real(), expected, 1e-14);
   }
}

/**
 * Running with the parameters from the low-energy data down to the muon
 * mass: above 1 GeV as run(), below with QED only; for a dipole alone
 * the QED part is 1 + (alpha_e/(4 pi)) 16 log(m_mu/1 GeV).
 */
BOOST_AUTO_TEST_CASE(test_run_to_lepton_mass)
{
   softsusy::QedQcd qedqcd;
   qedqcd.to(qedqcd.displayPoleMZ());
   const int idx = index_jms(Sector::mue, "egamma_12");
   Coefficients c = Coefficients::Zero(n_operators);
   c(idx) = 1.;

   const double m_mu = qedqcd.displayPoleMmuon();
   const auto low = run_to_lepton_mass(Sector::mue, c, 200., m_mu, qedqcd);

   const auto parameters = [&qedqcd](double scale, int /* f */) {
      return get_parameters(qedqcd, scale);
   };
   const auto at_1gev = run(Sector::mue, c, 200., 1., 3, parameters);
   const double alpha_e = qedqcd.displayAlphaEmInput();
   const double factor =
      1. + alpha_e / (4 * std::numbers::pi) * 16 * std::log(m_mu);

   BOOST_CHECK_CLOSE_FRACTION(low(idx).real(), at_1gev(idx).real() * factor,
                              1e-12);
   // the QED running reduces the dipole by about 8% (log 7.5, from 200 GeV)
   BOOST_CHECK_LT(low(idx).real(), 0.93);
   BOOST_CHECK_GT(low(idx).real(), 0.91);

   // tau: down to m_tau with 4 flavours, no QED-only part
   const int idx_tau = index_jms(Sector::taue, "egamma_13");
   Coefficients ct = Coefficients::Zero(n_operators);
   ct(idx_tau) = 1.;
   const double m_tau = qedqcd.displayPoleMtau();
   const auto low_tau =
      run_to_lepton_mass(Sector::taue, ct, 200., m_tau, qedqcd);
   const auto direct = run(Sector::taue, ct, 200., m_tau, 4, parameters);
   BOOST_CHECK_CLOSE_FRACTION(low_tau(idx_tau).real(), direct(idx_tau).real(),
                              1e-14);
}

/**
 * Running to the scale of mu -> e conversion: the same as run() down to
 * 1 GeV with 3 flavours, with the coefficients at the thresholds as run()
 * to them; below a threshold the input is taken there without running.
 */
BOOST_AUTO_TEST_CASE(test_run_to_conversion_scale)
{
   softsusy::QedQcd qedqcd;
   qedqcd.to(qedqcd.displayPoleMZ());
   const auto parameters = [&qedqcd](double scale, int /* f */) {
      return get_parameters(qedqcd, scale);
   };
   const Thresholds thresholds{};

   Coefficients c = Coefficients::Zero(n_operators);
   for (int k = 0; k < n_operators; ++k) {
      c(k) = {std::sin(1. + k), std::cos(3. * k)};
   }

   const auto check_equal = [](const Coefficients& a, const Coefficients& b) {
      for (int k = 0; k < n_operators; ++k) {
         BOOST_CHECK_SMALL(std::abs(a(k) - b(k)), 1e-14 * (1 + std::abs(b(k))));
      }
   };

   const auto r = run_to_conversion_scale(c, 200., qedqcd);
   check_equal(r.at_m_b,
               run(Sector::mue, c, 200., thresholds.m_b, 5, parameters));
   check_equal(r.at_m_c,
               run(Sector::mue, c, 200., thresholds.m_c, 4, parameters));
   check_equal(r.low,
               run(Sector::mue, c, 200., conversion_scale, 3, parameters));
   BOOST_CHECK_CLOSE_FRACTION(r.p_low.m_s, get_parameters(qedqcd, 1.).m_s,
                              1e-14);
   BOOST_CHECK_CLOSE_FRACTION(
      r.p_m_b.m_b, get_parameters(qedqcd, thresholds.m_b).m_b, 1e-14);
   BOOST_CHECK_CLOSE_FRACTION(
      r.p_m_c.m_c, get_parameters(qedqcd, thresholds.m_c).m_c, 1e-14);

   // input scale between m_c and m_b
   const auto r4 = run_to_conversion_scale(c, 2., qedqcd);
   check_equal(r4.at_m_b, c);
   check_equal(r4.at_m_c,
               run(Sector::mue, c, 2., thresholds.m_c, 4, parameters));
   check_equal(r4.low,
               run(Sector::mue, c, 2., conversion_scale, 3, parameters));
}

/**
 * QED_log::exact: a dipole alone (no QCD running) gets in each segment
 * the factor 1 + (alpha_e/(4 pi)) 16 log(mu_out/mu_in); with
 * QED_log::alpha_s_clock the logarithm is wilson's, about 10% larger
 * from 200 to 1 GeV.
 */
BOOST_AUTO_TEST_CASE(test_qed_log)
{
   softsusy::QedQcd qedqcd;
   qedqcd.to(qedqcd.displayPoleMZ());
   const auto parameters = [&qedqcd](double scale, int /* f */) {
      return get_parameters(qedqcd, scale);
   };
   const int idx = index_jms(Sector::mue, "egamma_12");
   Coefficients c = Coefficients::Zero(n_operators);
   c(idx) = 1.;

   const Thresholds thresholds{};
   const double k = qedqcd.displayAlphaEmInput() / (4 * std::numbers::pi) * 16;
   const double expected =
      (1. + k * std::log(thresholds.m_b / 200.)) *
      (1. + k * std::log(thresholds.m_c / thresholds.m_b)) *
      (1. + k * std::log(1. / thresholds.m_c));

   const auto exact =
      run(Sector::mue, c, 200., 1., 3, parameters, thresholds, QED_log::exact);
   BOOST_CHECK_CLOSE_FRACTION(exact(idx).real(), expected, 1e-12);

   const auto clock = run(Sector::mue, c, 200., 1., 3, parameters, thresholds,
                          QED_log::alpha_s_clock);
   const double ratio = (1. - clock(idx).real()) / (1. - exact(idx).real());
   BOOST_TEST_MESSAGE("wilson's QED log / exact log, 200 -> 1 GeV: " << ratio);
   BOOST_CHECK_GT(ratio, 1.05);
   BOOST_CHECK_LT(ratio, 1.15);
}
