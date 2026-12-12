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

#include "three_body_decays.hpp"

#include <gsl/gsl_errno.h>
#include <gsl/gsl_integration.h>
#include <gsl/gsl_math.h>

#ifdef __linux__
#include <sched.h>
#endif

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdlib> // getloadavg (POSIX)
#include <fstream>
#include <memory>
#include <numbers>
#include <span>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

namespace flexiblesusy
{
namespace three_body
{

namespace
{

constexpr std::size_t max_intervals = 200;

/// relative mass difference below which a decay is treated as closed
constexpr double degenerate_threshold = 1e-6;

/// a propagator has its width if its q^2 comes within
/// sqrt(R^2 + 1) M Gamma of the pole, with R = 2.7 as in CalcHEP (BWrange)
constexpr double breit_wigner_range = 2.7;

double sqr(double x) { return x * x; }

/**
 * Width of the propagator of a diagram in the integration: its width if
 * q^2 comes within sqrt(R^2 + 1) M Gamma of the pole in the Dalitz region,
 * otherwise 0.  As in CalcHEP, the width is used only near the pole: far
 * from it, a fixed width is not a better approximation than none (the
 * imaginary part of the self-energy depends on q^2), and it breaks gauge
 * invariance in vector propagators.  Unlike CalcHEP, which fades the width
 * out between R M Gamma and sqrt(R^2 + 1) M Gamma at each phase-space
 * point, the decision is made for the whole diagram: an integrand with
 * kinks converges much more slowly.
 */
double width_near_pole(const std::array<double, 4>& m, const Diagram& d)
{
   if (d.width <= 0.) {
      return 0.;
   }
   // range of q^2: (m_a + m_b)^2 ... (m0 - m_l)^2, with a, b the particles
   // the propagator decays into and l the other one
   const int l = d.pairing;
   const double ma = m[l == 1 ? 2 : 1];
   const double mb = m[l == 3 ? 2 : 3];
   const double q_sq_min = sqr(ma + mb);
   const double q_sq_max = sqr(m[0] - m[l]);
   const double m_sq = sqr(d.mass);
   const double distance = m_sq < q_sq_min   ? q_sq_min - m_sq
                           : m_sq > q_sq_max ? m_sq - q_sq_max
                                             : 0.;
   const double range =
      std::sqrt(sqr(breit_wigner_range) + 1.) * d.mass * d.width;
   return distance < range ? d.width : 0.;
}

/// generated coefficients of a class of decays (FFFF or SFFS)
using Coefficients = Polynomial (*)(const std::array<double, 4>&,
                                    const Diagram&, const Diagram&);

/**
 * |M|^2 summed over spins, prepared for a fixed set of masses and diagrams:
 * the polynomial coefficients of all pairs of diagrams are calculated once.
 */
class Squared_amplitude
{
public:
   Squared_amplitude(Coefficients coefficients, std::size_t n_monomials,
                     const std::array<double, 4>& masses,
                     std::span<const Diagram> diagrams,
                     const Colour_matrix& colour)
      : m_sq_sum(sqr(masses[0]) + sqr(masses[1]) + sqr(masses[2]) +
                 sqr(masses[3])),
        n_monomials(n_monomials), diagrams(diagrams),
        inverse_denominators(diagrams.size())
   {
      for (std::size_t i = 0; i < diagrams.size(); ++i) {
         for (std::size_t j = i; j < diagrams.size(); ++j) {
            // interference terms count twice (2 Re[c_DE M_D M_E^*], with
            // the hermitian colour matrix c_ED = c_DE^*)
            const std::complex<double> c =
               (i == j ? 1. : 2.) *
               colour_factor(colour, diagrams[i], diagrams[j]);
            if (c != 0.) {
               terms.push_back({coefficients(masses, diagrams[i], diagrams[j]),
                                i, j, c.real(), c.imag()});
            }
         }
      }
   }

   double operator()(double s12, double s23)
   {
      const double s13 = m_sq_sum - s12 - s23;

      // inverse propagator denominators 1/(q^2 - M^2 + i M Gamma), written
      // out to avoid the slow general complex division
      for (std::size_t i = 0; i < diagrams.size(); ++i) {
         const auto& d = diagrams[i];
         const double q_sq =
            d.pairing == 1 ? s23 : (d.pairing == 2 ? s13 : s12);
         const double re = q_sq - sqr(d.mass);
         const double im = d.mass * d.width;
         const double abs_sq = re * re + im * im;
         inverse_denominators[i] =
            std::complex<double>(re / abs_sq, -im / abs_sq);
      }

      // monomials 1, s12, s23, s12^2, s12 s23, s23^2, s12^3, s12^2 s23,
      // s12 s23^2, s23^3 (only the first n_monomials are used)
      const std::array<double, 10> mono{1.,
                                        s12,
                                        s23,
                                        s12 * s12,
                                        s12 * s23,
                                        s23 * s23,
                                        s12 * s12 * s12,
                                        s12 * s12 * s23,
                                        s12 * s23 * s23,
                                        s23 * s23 * s23};

      double result = 0.;

      // real arithmetic: std::complex multiplication checks for NaN and inf
      for (const auto& t : terms) {
         double p_re = 0., p_im = 0.;
         for (std::size_t k = 0; k < n_monomials; ++k) {
            p_re += t.c[k].real() * mono[k];
            p_im += t.c[k].imag() * mono[k];
         }
         // w = 1/den_i * conj(1/den_j)
         const auto& a = inverse_denominators[t.i];
         const auto& b = inverse_denominators[t.j];
         const double w_re = a.real() * b.real() + a.imag() * b.imag();
         const double w_im = a.imag() * b.real() - a.real() * b.imag();
         // Re[factor * p * w]
         const double x_re = p_re * w_re - p_im * w_im;
         const double x_im = p_re * w_im + p_im * w_re;
         result += t.factor_re * x_re - t.factor_im * x_im;
      }

      return result;
   }

private:
   static std::complex<double> colour_factor(const Colour_matrix& colour,
                                             const Diagram& a, const Diagram& b)
   {
      if (colour.empty()) {
         return 1.;
      }
      return colour.at(a.colour).at(b.colour);
   }

   struct Term {
      Polynomial c;
      std::size_t i{}, j{};
      double factor_re{}, factor_im{}; ///< colour factor (2 c for i != j)
   };

   double m_sq_sum{};
   std::size_t n_monomials{};
   std::span<const Diagram> diagrams;
   std::vector<Term> terms;
   std::vector<std::complex<double>> inverse_denominators;
};

struct Integration_parameters {
   std::array<double, 4> masses{};
   Squared_amplitude* squared_amplitude{nullptr};
   gsl_integration_workspace* inner_workspace{nullptr};
   double rel_tolerance{};
   double inner_abs_tolerance{}; ///< absolute tolerance of the s12 integral
   double s23_min{}, s23_max{};
   double s23{};
   bool estimate{false}; ///< one Gauss-Kronrod rule instead of qag
};

/// limits of s12 at fixed s23
std::array<double, 2> s12_limits(const std::array<double, 4>& m, double s23)
{
   const double sq = std::sqrt(s23);
   // energies of particles 2 and 1 in the rest frame of (2 3)
   const double E2 = (s23 - sqr(m[3]) + sqr(m[2])) / (2. * sq);
   const double E1 = (sqr(m[0]) - s23 - sqr(m[1])) / (2. * sq);
   const double p2 = std::sqrt(std::max(0., sqr(E2) - sqr(m[2])));
   const double p1 = std::sqrt(std::max(0., sqr(E1) - sqr(m[1])));
   const double s = sqr(E1 + E2);
   return {s - sqr(p1 + p2), s - sqr(p1 - p2)};
}

double inner_integrand(double s12, void* params)
{
   const auto* p = static_cast<const Integration_parameters*>(params);
   return (*p->squared_amplitude)(s12, p->s23);
}

/**
 * Integrand of the integral over phi in [0, pi/2] with
 * s23 = s23_min + (s23_max - s23_min) sin^2(phi): the inner integral
 * vanishes like a square root at both ends of the s23 range, which the
 * substitution removes.
 */
double outer_integrand(double phi, void* params)
{
   auto* p = static_cast<Integration_parameters*>(params);
   const double sin_phi = std::sin(phi);
   const double cos_phi = std::cos(phi);
   const double range = p->s23_max - p->s23_min;
   const double s23 = p->s23_min + range * sin_phi * sin_phi;
   const double jacobian = 2. * range * sin_phi * cos_phi;
   p->s23 = s23;

   const auto [lo, hi] = s12_limits(p->masses, s23);
   if (!(hi > lo)) {
      return 0.;
   }

   gsl_function inner;
   inner.function = &inner_integrand;
   inner.params = params;

   double result = 0.;
   double error = 0.;
   if (p->estimate) {
      double resabs = 0.;
      double resasc = 0.;
      gsl_integration_qk21(&inner, lo, hi, &result, &error, &resabs, &resasc);
   } else {
      gsl_integration_qag(
         &inner, lo, hi, p->inner_abs_tolerance, p->rel_tolerance / 3.,
         max_intervals, GSL_INTEG_GAUSS21, p->inner_workspace, &result, &error);
   }

   return jacobian * result;
}

// ---------------------------------------------------------------------------
// Final states with a resonant propagator: local subtraction of the on-shell
// part (diagram subtraction)
// ---------------------------------------------------------------------------

/// half width of the window around a pole, in units of M Gamma, in which the
/// integration uses q^2 = M^2 + M Gamma sinh(u)
constexpr double pole_window = 30.;

/**
 * smallest Gamma/M of a resonant propagator whose on-shell part is
 * subtracted.  Near the pole, the remainder is the difference of two terms
 * ~ 1/(M Gamma)^2, so its rounding error grows like 1/Gamma (relative to
 * the on-shell part Gamma(0 -> X l) BR(X -> j k), it stays ~ 1e-16 M/Gamma).
 * The remainder depends on Gamma only at O(Gamma/M), so a narrower
 * propagator is integrated with this width instead.
 */
constexpr double min_subtracted_width = 1e-6;

/**
 * Particles {l, j, k} of a pairing: the propagator joins j and k (its
 * invariant is s_jk), l is at the vertex of the decaying particle.  The
 * invariant s_lj ("partner") is the second integration variable; at fixed
 * s_jk it is linear in the cosine of the decay angle in the rest frame of
 * the propagator.
 */
constexpr std::array<std::array<int, 3>, 4> pairing_legs{
   {{0, 0, 0}, {1, 2, 3}, {2, 1, 3}, {3, 1, 2}}};

/// pairing whose invariant is s_ab: s23 -> 1, s13 -> 2, s12 -> 3
constexpr int pairing_of_invariant(int a, int b) { return 6 - a - b; }

/// pairing of the partner invariant s_lj of pairing p
constexpr int partner_pairing(int p)
{
   return pairing_of_invariant(pairing_legs.at(p)[0], pairing_legs.at(p)[1]);
}

/// limits of the partner invariant s_lj at fixed s_jk of pairing p
std::array<double, 2> partner_limits(const std::array<double, 4>& m, int p,
                                     double s_jk)
{
   const auto& l = pairing_legs.at(p);
   return s12_limits({m[0], m[l[0]], m[l[1]], m[l[2]]}, s_jk);
}

/// limits of the invariant of pairing p: (m_j + m_k)^2 ... (m0 - m_l)^2
std::array<double, 2> invariant_limits(const std::array<double, 4>& m, int p)
{
   const auto& l = pairing_legs.at(p);
   return {sqr(m[l[1]] + m[l[2]]), sqr(m[0] - m[l[0]])};
}

/**
 * Point of the Dalitz plot, given by the invariants of two pairings: the
 * array holds the invariants of all three pairings (index = pairing; index 0
 * unused), s[1] = s23, s[2] = s13, s[3] = s12.
 */
std::array<double, 4> dalitz_point(double m_sq_sum, int p, double s_p, int q,
                                   double s_q)
{
   std::array<double, 4> s{};
   s.at(p) = s_p;
   s.at(q) = s_q;
   s.at(6 - p - q) = m_sq_sum - s_p - s_q;
   return s;
}

/**
 * Subtraction term of a resonant diagram R with propagator X:
 * |A_R|^2 at the point projected onto the pole, times the Breit-Wigner
 * factor at the actual point,
 *
 *   S = c_RR N_RR(s_jk = M^2, s_lj') J / ((s_jk - M^2)^2 + M^2 Gamma^2),
 *
 * where s_lj' keeps the relative position of s_lj in its range (i.e. the
 * decay angle of X) and J = (range of s_lj at M^2)/(range at s_jk).  N_RR
 * at q^2 = M^2 contains the sum over the polarizations of X, so the
 * integral of S over s_lj factorizes into production and decay of X, and
 * the integral over s_jk gives, for Gamma -> 0, the narrow-width product
 * Gamma(0 -> X l) Gamma(X -> j k)/Gamma_X, the two-body decay followed by
 * the decay of X.  For a finite width it is this product times the
 * fraction of the Breit-Wigner inside the range of s_jk,
 *
 *   f = [atan((s_max - M^2)/(M Gamma)) - atan((s_min - M^2)/(M Gamma))]/pi,
 *
 * so S is divided by f: then it integrates exactly to the narrow-width
 * product, which counts the whole Breit-Wigner, and the two-body decay
 * plus the remainder is exactly the width with all diagrams.  f > 1/2 (up
 * to O(Gamma/M)) as the pole lies inside the range.
 */
class Resonance
{
public:
   Resonance(const std::array<double, 4>& masses, double m_sq_sum,
             const Diagram& d, Coefficients coefficients,
             std::complex<double> colour)
      : masses(masses), m_sq_sum(m_sq_sum), pairing(d.pairing),
        m_sq(sqr(d.mass)), m_gamma(d.mass * d.width),
        limits_at_pole(partner_limits(masses, d.pairing, m_sq))
   {
      // fraction of the Breit-Wigner inside the range of s_jk
      const auto [s_min, s_max] = invariant_limits(masses, pairing);
      const double f = (std::atan((s_max - m_sq) / m_gamma) -
                        std::atan((s_min - m_sq) / m_gamma)) /
                       std::numbers::pi;
      // Re[colour N_RR]/f as a real polynomial
      const auto n = coefficients(masses, d, d);
      for (std::size_t k = 0; k < n.size(); ++k) {
         numerator.at(k) = (colour * n.at(k)).real() / f;
      }
   }

   [[nodiscard]] int get_pairing() const { return pairing; }
   [[nodiscard]] double get_m_sq() const { return m_sq; }
   [[nodiscard]] double get_m_gamma() const { return m_gamma; }

   /// subtraction term at the point s (invariants indexed by pairing)
   double operator()(const std::array<double, 4>& s) const
   {
      const int q = partner_pairing(pairing);
      const auto [a, b] = partner_limits(masses, pairing, s.at(pairing));
      const auto [a0, b0] = limits_at_pole;
      if (!(b > a) || !(b0 > a0)) {
         return 0.;
      }
      const double t = (s.at(q) - a) / (b - a);
      const auto sp =
         dalitz_point(m_sq_sum, pairing, m_sq, q, a0 + t * (b0 - a0));
      const double s12 = sp[3];
      const double s23 = sp[1];
      const auto& c = numerator;
      const double n =
         c[0] +
         s12 * (c[1] + s12 * (c[3] + s12 * c[6]) + s23 * (c[4] + s12 * c[7])) +
         s23 * (c[2] + s23 * (c[5] + s23 * c[9] + s12 * c[8]));
      const double x = s.at(pairing) - m_sq;
      return n * (b0 - a0) / (b - a) / (x * x + m_gamma * m_gamma);
   }

private:
   std::array<double, 4> masses{};
   double m_sq_sum{};
   int pairing{};
   double m_sq{}, m_gamma{};
   std::array<double, 10> numerator{}; ///< Re[colour N_RR]
   std::array<double, 2> limits_at_pole{};
};

/// how a segment of an integration is mapped onto its variable
enum class Mapping {
   ends,   ///< s = lo + (hi - lo) sin^2(u): removes square roots at the ends
   linear, ///< s = u
   /// s = M^2 + M Gamma sinh(u): with x = s - M^2, makes the
   /// Breit-Wigner peak 1/(x^2 + (M Gamma)^2), the interference with it
   /// x/(x^2 + (M Gamma)^2) and the non-resonant terms all smooth in u.
   /// (tan(u) flattens only the peak, which the subtraction removes; the
   /// other terms then grow like tan(u)^2 at the ends of the window.)
   pole
};

struct Segment {
   double lo{}, hi{};
   Mapping mapping{Mapping::linear};
   double m_sq{}, m_gamma{}; ///< pole of a Mapping::pole segment

   /// range of the integration variable u
   [[nodiscard]] std::array<double, 2> u_range() const
   {
      switch (mapping) {
      case Mapping::ends:
         return {0., 0.5 * std::numbers::pi};
      case Mapping::pole:
         return {std::asinh((lo - m_sq) / m_gamma),
                 std::asinh((hi - m_sq) / m_gamma)};
      case Mapping::linear:
         break;
      }
      return {lo, hi};
   }

   /// s(u) and ds/du
   [[nodiscard]] std::array<double, 2> map(double u) const
   {
      switch (mapping) {
      case Mapping::ends: {
         const double sin_u = std::sin(u);
         return {lo + (hi - lo) * sin_u * sin_u,
                 2. * (hi - lo) * sin_u * std::cos(u)};
      }
      case Mapping::pole:
         return {m_sq + m_gamma * std::sinh(u), m_gamma * std::cosh(u)};
      case Mapping::linear:
         break;
      }
      return {u, 1.};
   }
};

/**
 * Splits [s_min, s_max] into segments: a window of +-pole_window M Gamma
 * around each pole (M^2, M Gamma) inside (windows of neighbouring poles are
 * cut in the middle), with the rest in between mapped with `other` and
 * split at the break points outside the windows.
 */
void make_segments(double s_min, double s_max,
                   std::vector<std::array<double, 2>>& poles, Mapping other,
                   std::vector<Segment>& segments,
                   std::span<const double> breaks = {})
{
   // segment [lo, hi] outside the windows, split at the break points
   const auto add = [&](double lo, double hi) {
      for (const double b : breaks) {
         if (b > lo && b < hi) {
            segments.push_back({.lo = lo, .hi = b, .mapping = other});
            lo = b;
         }
      }
      segments.push_back({.lo = lo, .hi = hi, .mapping = other});
   };

   segments.clear();
   std::sort(poles.begin(), poles.end());

   double lo = s_min;
   for (std::size_t i = 0; i < poles.size(); ++i) {
      const auto [m_sq, m_gamma] = poles[i];
      const double w_lo = std::max(lo, m_sq - pole_window * m_gamma);
      double w_hi = std::min(s_max, m_sq + pole_window * m_gamma);
      if (i + 1 < poles.size()) {
         const double next = poles[i + 1][0] - pole_window * poles[i + 1][1];
         if (next < w_hi) {
            // cut in the middle, but not beyond the range
            w_hi =
               std::min(w_hi, std::max(w_lo, 0.5 * (m_sq + poles[i + 1][0])));
         }
      }
      if (!(w_hi > w_lo)) {
         continue;
      }
      if (w_lo > lo) {
         add(lo, w_lo);
      }
      segments.push_back({.lo = w_lo,
                          .hi = w_hi,
                          .mapping = Mapping::pole,
                          .m_sq = m_sq,
                          .m_gamma = m_gamma});
      lo = w_hi;
   }
   if (s_max > lo) {
      add(lo, s_max);
   }
}

/**
 * s and ds/du for u in [0, n], where segment i is mapped onto [i, i + 1],
 * so that all segments are integrated together with global error control
 * (a window around a pole can integrate to nearly zero)
 */
std::array<double, 2> map_segments(const std::vector<Segment>& segments,
                                   double u)
{
   const auto n = segments.size();
   const auto i = std::min(n - 1, static_cast<std::size_t>(std::max(0., u)));
   const auto& seg = segments[i];
   const auto [a, b] = seg.u_range();
   const auto [s, jacobian] =
      seg.map(a + (u - static_cast<double>(i)) * (b - a));
   return {s, jacobian * (b - a)};
}

/**
 * Integrates f over [0, n] (n segments): adaptively with break points at
 * the boundaries of the segments, or with one 21-point Gauss-Kronrod rule
 * per segment if estimate.
 */
int integrate_segments(gsl_function& f, std::size_t n, double abs_tolerance,
                       double rel_tolerance, bool estimate,
                       gsl_integration_workspace* workspace,
                       std::vector<double>& points, double& result,
                       double& error)
{
   result = 0.;
   error = 0.;
   if (estimate) {
      for (std::size_t i = 0; i < n; ++i) {
         double r = 0., e = 0., resabs = 0., resasc = 0.;
         gsl_integration_qk21(&f, static_cast<double>(i),
                              static_cast<double>(i + 1), &r, &e, &resabs,
                              &resasc);
         result += r;
         error += e;
      }
      return GSL_SUCCESS;
   }
   if (n == 1) {
      return gsl_integration_qag(&f, 0., 1., abs_tolerance, rel_tolerance,
                                 max_intervals, GSL_INTEG_GAUSS21, workspace,
                                 &result, &error);
   }
   points.resize(n + 1);
   for (std::size_t i = 0; i <= n; ++i) {
      points[i] = static_cast<double>(i);
   }
   return gsl_integration_qagp(&f, points.data(), points.size(), abs_tolerance,
                               rel_tolerance, max_intervals, workspace, &result,
                               &error);
}

struct Resonant_integration {
   std::array<double, 4> masses{};
   double m_sq_sum{};
   Squared_amplitude* squared_amplitude{nullptr};
   const std::vector<Resonance>* subtractions{nullptr}; ///< empty: none
   int outer{}; ///< pairing of the outer invariant
   int inner{}; ///< pairing of the inner (partner) invariant
   /// resonances in the other invariants, as (pairing, M^2, M Gamma)
   std::vector<std::array<double, 3>> inner_resonances;
   std::vector<Segment> outer_segments;
   gsl_integration_workspace* inner_workspace{nullptr};
   double rel_tolerance{};
   double inner_abs_tolerance{};
   bool estimate{false};
   double s_outer{};
   // buffers of the inner integration
   std::vector<std::array<double, 2>> inner_poles;
   std::vector<Segment> inner_segments;
   std::vector<double> inner_points;
};

double resonant_inner_integrand(double u, void* params)
{
   const auto* p = static_cast<const Resonant_integration*>(params);
   const auto [s_inner, jacobian] = map_segments(p->inner_segments, u);
   const auto s =
      dalitz_point(p->m_sq_sum, p->outer, p->s_outer, p->inner, s_inner);
   double value = (*p->squared_amplitude)(s[3], s[1]);
   for (const auto& r : *p->subtractions) {
      value -= r(s);
   }
   return jacobian * value;
}

double resonant_outer_integrand(double u, void* params)
{
   auto* p = static_cast<Resonant_integration*>(params);
   const auto [s_outer, jacobian] = map_segments(p->outer_segments, u);
   p->s_outer = s_outer;

   const auto [lo, hi] = partner_limits(p->masses, p->outer, s_outer);
   if (!(hi > lo)) {
      return 0.;
   }

   // poles of the resonances in the other invariants, in the inner one: a
   // resonance in the third invariant s_r = m_sq_sum - s_outer - s_inner has
   // its pole at s_inner = m_sq_sum - s_outer - M^2, with the same width
   p->inner_poles.clear();
   for (const auto& [pairing, m_sq, m_gamma] : p->inner_resonances) {
      const double x = static_cast<int>(pairing) == p->inner
                          ? m_sq
                          : p->m_sq_sum - s_outer - m_sq;
      if (x + pole_window * m_gamma > lo && x - pole_window * m_gamma < hi) {
         p->inner_poles.push_back({x, m_gamma});
      }
   }
   make_segments(lo, hi, p->inner_poles, Mapping::linear, p->inner_segments);

   gsl_function inner;
   inner.function = &resonant_inner_integrand;
   inner.params = params;

   double result = 0.;
   double error = 0.;
   integrate_segments(inner, p->inner_segments.size(), p->inner_abs_tolerance,
                      p->rel_tolerance / 3., p->estimate, p->inner_workspace,
                      p->inner_points, result, error);

   return jacobian * result;
}

/**
 * Integral of |M|^2 minus the subtraction terms of the resonances (none if
 * subtractions is empty) over the Dalitz region, without the
 * normalization.  The outer variable is the invariant of the narrowest
 * resonance, the inner one its partner (see pairing_legs); both are
 * integrated in segments, with q^2 = M^2 + M Gamma sinh(u) around the poles
 * of the resonances.
 */
Width_result integrate_resonant(const std::array<double, 4>& masses,
                                double m_sq_sum, Squared_amplitude& sq,
                                const std::vector<Resonance>& resonances,
                                const std::vector<Resonance>& subtractions,
                                gsl_integration_workspace* outer_workspace,
                                gsl_integration_workspace* inner_workspace,
                                double rel_tolerance, double abs_tolerance,
                                bool estimate)
{
   // outer invariant: that of the narrowest resonance (relative width)
   const auto narrowest = std::min_element(
      resonances.cbegin(), resonances.cend(), [](const auto& a, const auto& b) {
         return a.get_m_gamma() / a.get_m_sq() < b.get_m_gamma() / b.get_m_sq();
      });

   Resonant_integration params{.masses = masses,
                               .m_sq_sum = m_sq_sum,
                               .squared_amplitude = &sq,
                               .subtractions = &subtractions,
                               .outer = narrowest->get_pairing(),
                               .inner =
                                  partner_pairing(narrowest->get_pairing()),
                               .inner_workspace = inner_workspace,
                               .rel_tolerance = rel_tolerance,
                               .estimate = estimate};

   // poles in the outer invariant, and the values of the outer invariant
   // where the band of a resonance in another invariant (s_r = M^2) enters
   // or leaves the Dalitz region: there the inner integral changes quickly
   std::vector<std::array<double, 2>> outer_poles;
   std::vector<double> breaks;
   for (const auto& r : resonances) {
      if (r.get_pairing() == params.outer) {
         outer_poles.push_back({r.get_m_sq(), r.get_m_gamma()});
         continue;
      }
      params.inner_resonances.push_back(
         {static_cast<double>(r.get_pairing()), r.get_m_sq(), r.get_m_gamma()});
      // value of the outer invariant at a point (s_r, partner invariant)
      const bool partner_is_outer =
         partner_pairing(r.get_pairing()) == params.outer;
      const auto outer_value = [&](double s_r, double partner) {
         return partner_is_outer ? partner : m_sq_sum - s_r - partner;
      };
      const auto [a, b] = partner_limits(masses, r.get_pairing(), r.get_m_sq());
      breaks.insert(breaks.end(), {outer_value(r.get_m_sq(), a),
                                   outer_value(r.get_m_sq(), b)});
      // corners of the Dalitz region at the ends of the range of s_r: there
      // the range of the partner invariant shrinks to a point, and the
      // Jacobian of the projection in the subtraction term diverges
      // (integrably)
      for (const double s_r : invariant_limits(masses, r.get_pairing())) {
         const auto [c, d] = partner_limits(masses, r.get_pairing(), s_r);
         breaks.push_back(outer_value(s_r, 0.5 * (c + d)));
      }
   }
   std::sort(breaks.begin(), breaks.end());

   const auto [s_min, s_max] = invariant_limits(masses, params.outer);
   make_segments(s_min, s_max, outer_poles, Mapping::ends,
                 params.outer_segments, breaks);
   // the errors of the inner integrals add up to at most a third of the
   // outer one
   params.inner_abs_tolerance = abs_tolerance / (3. * (s_max - s_min));

   gsl_function outer;
   outer.function = &resonant_outer_integrand;
   outer.params = &params;

   Width_result result;
   std::vector<double> points;
   const int status = integrate_segments(
      outer, params.outer_segments.size(), abs_tolerance, rel_tolerance,
      estimate, outer_workspace, points, result.value, result.error);

   if (status != GSL_SUCCESS) {
      result.error = std::max(result.error, std::abs(result.value));
   }

   return result;
}

/**
 * Integrates the squared amplitude over the Dalitz plot,
 * Gamma = 1/(256 pi^3 m0^3) int ds23 ds12 sum_spins |M|^2 / n_spin,
 * with n_spin the number of spin states of the decaying particle.  With
 * estimate = true, one 21-point Gauss-Kronrod rule is used in each
 * integration instead of the adaptive integration.  Resonant propagators
 * (on shell inside the Dalitz region, with a width) are integrated in
 * segments around their poles; with subtract_resonances, their on-shell
 * part is subtracted locally (see Resonance).
 */
Width_result width(const char* name, Coefficients coefficients,
                   std::size_t n_monomials, int n_spin,
                   const std::array<double, 4>& masses,
                   std::span<const Diagram> diagrams,
                   const Colour_matrix& colour, double rel_tolerance,
                   double abs_tolerance, bool estimate = false,
                   bool subtract_resonances = true)
{
   Width_result result;

   const double m0 = masses[0];
   const double s23_min = sqr(masses[2] + masses[3]);
   const double s23_max = sqr(m0 - masses[1]);

   // Nearly degenerate states: the width ~ (m0 - m1 - m2 - m3)^5 is
   // negligible, and the Dalitz limits suffer from rounding.
   if (!(s23_max > s23_min) ||
       m0 - masses[1] - masses[2] - masses[3] <= degenerate_threshold * m0) {
      return result;
   }

   for (const auto& d : diagrams) {
      if (d.pairing < 1 || d.pairing > 3) {
         throw std::invalid_argument(std::string(name) + ": invalid pairing " +
                                     std::to_string(d.pairing));
      }
   }

   // diagrams whose couplings vanish at one vertex don't contribute (e.g.
   // flavour-violating ones in a model without flavour violation)
   std::vector<Diagram> contributing;
   contributing.reserve(diagrams.size());
   for (const auto& d : diagrams) {
      const bool zero_a = d.aL == 0. && d.aR == 0.;
      const bool zero_b = d.bL == 0. && d.bR == 0.;
      if (!zero_a && !zero_b) {
         contributing.push_back(d);
      }
   }

   if (contributing.empty()) {
      return result;
   }

   // as can_calculate: only contributing diagrams need a width
   for (const auto& d : contributing) {
      if (d.width <= 0. && is_resonant(masses, d)) {
         throw std::invalid_argument(
            std::string(name) + ": the propagator with mass " +
            std::to_string(d.mass) + " can be on shell, but has no width");
      }
   }

   for (auto& d : contributing) {
      d.width = width_near_pole(masses, d);
      if (subtract_resonances && d.width > 0. && is_resonant(masses, d)) {
         d.width = std::max(d.width, min_subtracted_width * d.mass);
      }
   }

   using Workspace = std::unique_ptr<gsl_integration_workspace,
                                     decltype(&gsl_integration_workspace_free)>;
   const Workspace outer_workspace(
      gsl_integration_workspace_alloc(max_intervals),
      &gsl_integration_workspace_free);
   const Workspace inner_workspace(
      gsl_integration_workspace_alloc(max_intervals),
      &gsl_integration_workspace_free);

   const double norm =
      1. / (256. * n_spin * std::pow(std::numbers::pi, 3) * m0 * m0 * m0);
   // absolute tolerances of the integrals without the normalization; the
   // Jacobian of the s23 substitution integrates to s23_max - s23_min, so the
   // errors of the s12 integrals add up to at most a third of the outer one
   const double outer_abs_tolerance = std::max(0., abs_tolerance) / norm;
   const double inner_abs_tolerance =
      outer_abs_tolerance / (3. * (s23_max - s23_min));

   Squared_amplitude sq(coefficients, n_monomials, masses, contributing,
                        colour);

   // By default, GSL aborts if the requested precision is not reached.
   // The error estimate is returned instead.  The handler is global and the
   // widths are calculated in parallel, so it is switched off once and not
   // restored (as in root_finder.hpp).
   [[maybe_unused]] static const bool gsl_error_handler_off = [] {
      gsl_set_error_handler_off();
      return true;
   }();

   const double m_sq_sum =
      sqr(masses[0]) + sqr(masses[1]) + sqr(masses[2]) + sqr(masses[3]);
   std::vector<Resonance> resonances;
   for (const auto& d : contributing) {
      if (is_resonant(masses, d)) {
         resonances.emplace_back(masses, m_sq_sum, d, coefficients,
                                 colour.empty()
                                    ? std::complex<double>(1.)
                                    : colour.at(d.colour).at(d.colour));
      }
   }

   if (!resonances.empty()) {
      const std::vector<Resonance> none;
      result = integrate_resonant(masses, m_sq_sum, sq, resonances,
                                  subtract_resonances ? resonances : none,
                                  outer_workspace.get(), inner_workspace.get(),
                                  rel_tolerance, outer_abs_tolerance, estimate);
      result.value *= norm;
      result.error *= norm;
      return result;
   }

   Integration_parameters params{.masses = masses,
                                 .squared_amplitude = &sq,
                                 .inner_workspace = inner_workspace.get(),
                                 .rel_tolerance = rel_tolerance,
                                 .inner_abs_tolerance = inner_abs_tolerance,
                                 .s23_min = s23_min,
                                 .s23_max = s23_max,
                                 .estimate = estimate};

   gsl_function outer;
   outer.function = &outer_integrand;
   outer.params = &params;

   if (estimate) {
      double resabs = 0.;
      double resasc = 0.;
      gsl_integration_qk21(&outer, 0., 0.5 * std::numbers::pi, &result.value,
                           &result.error, &resabs, &resasc);
      result.value *= norm;
      result.error *= norm;
      return result;
   }

   const int status = gsl_integration_qag(
      &outer, 0., 0.5 * std::numbers::pi, outer_abs_tolerance, rel_tolerance,
      max_intervals, GSL_INTEG_GAUSS21, outer_workspace.get(), &result.value,
      &result.error);

   if (status != GSL_SUCCESS) {
      result.error = std::max(result.error, std::abs(result.value));
   }

   result.value *= norm;
   result.error *= norm;

   return result;
}

} // anonymous namespace

std::complex<double> evaluate(const Polynomial& c, double s12, double s23)
{
   return c[0] + c[1] * s12 + c[2] * s23 + c[3] * (s12 * s12) +
          c[4] * (s12 * s23) + c[5] * (s23 * s23) + c[6] * (s12 * s12 * s12) +
          c[7] * (s12 * s12 * s23) + c[8] * (s12 * s23 * s23) +
          c[9] * (s23 * s23 * s23);
}

namespace
{

#ifdef __linux__
/// integer in a sysfs file, -1 if it can't be read
int read_sysfs_int(const std::string& path)
{
   std::ifstream file(path);
   int value = -1;
   if (!(file >> value)) {
      return -1;
   }
   return value;
}
#endif

/**
 * Number of physical cores this process may run on: on Linux the CPUs of
 * the affinity mask (which respects e.g. taskset and batch systems), with
 * SMT siblings counted once; elsewhere the number of hardware threads.
 */
unsigned available_cores()
{
#ifdef __linux__
   cpu_set_t set;
   CPU_ZERO(&set);
   if (sched_getaffinity(0, sizeof(set), &set) == 0 && CPU_COUNT(&set) > 0) {
      std::vector<std::array<int, 2>> ids;
      for (int cpu = 0; cpu < CPU_SETSIZE; ++cpu) {
         if (CPU_ISSET(cpu, &set)) {
            const std::string dir = "/sys/devices/system/cpu/cpu" +
                                    std::to_string(cpu) + "/topology/";
            ids.push_back({read_sysfs_int(dir + "physical_package_id"),
                           read_sysfs_int(dir + "core_id")});
         }
      }
      return std::max(1U, count_physical_cores(ids));
   }
#endif
   return std::max(1U, std::thread::hardware_concurrency());
}

/// average number of running processes in the last minute, 0 if unknown
double load_average()
{
   double load = 0.;
   return getloadavg(&load, 1) == 1 && load > 0. ? load : 0.;
}

} // anonymous namespace

unsigned count_physical_cores(std::span<const std::array<int, 2>> ids)
{
   std::vector<std::array<int, 2>> known;
   unsigned unknown = 0;
   for (const auto& id : ids) {
      if (id[0] < 0 || id[1] < 0) {
         ++unknown;
      } else {
         known.push_back(id);
      }
   }
   std::sort(known.begin(), known.end());
   const auto distinct = static_cast<unsigned>(
      std::unique(known.begin(), known.end()) - known.begin());
   return distinct + unknown;
}

unsigned number_of_threads(unsigned requested, unsigned tasks)
{
   unsigned n = requested;
   if (n == 0) {
      const double free =
         static_cast<double>(available_cores()) - std::round(load_average());
      n = free >= 1. ? static_cast<unsigned>(free) : 1U;
      n = std::min(n, max_automatic_threads);
   }
   return std::max(1U, std::min(n, tasks));
}

double sm_width(int pdg) noexcept
{
   switch (std::abs(pdg)) {
   case 6: // PDG 2024
      return 1.42;
   case 23: // as in the decays h -> Z Z
      return 2.4952;
   case 24: // as in the decays h -> W W
      return 2.085;
   default:
      return 0.;
   }
}

/**
 * Checks whether the propagator of a diagram can be on shell inside the
 * Dalitz region, i.e. whether the 2-body decay into the propagator and the
 * particle at the vertex of the decaying particle is open (and the
 * propagator can decay into the other two).
 */
bool is_resonant(const std::array<double, 4>& m, const Diagram& d)
{
   // particles at the other end of the propagator, and the one at the vertex
   // of the decaying particle
   const std::array<std::array<int, 3>, 3> legs{
      {{2, 3, 1}, {1, 3, 2}, {1, 2, 3}}};
   const auto& l = legs.at(d.pairing - 1);
   const double q_sq_min = sqr(m[l[0]] + m[l[1]]);
   const double q_sq_max = sqr(m[0] - m[l[2]]);
   const double M_sq = sqr(d.mass);
   return M_sq >= q_sq_min && M_sq <= q_sq_max;
}

double FFFF_squared_amplitude(const std::array<double, 4>& masses, double s12,
                              double s23, std::span<const Diagram> diagrams,
                              const Colour_matrix& colour)
{
   Squared_amplitude sq(&FFFF_coefficients, 6, masses, diagrams, colour);
   return sq(s12, s23);
}

double SFFS_squared_amplitude(const std::array<double, 4>& masses, double s12,
                              double s23, std::span<const Diagram> diagrams,
                              const Colour_matrix& colour)
{
   Squared_amplitude sq(&SFFS_coefficients, 6, masses, diagrams, colour);
   return sq(s12, s23);
}

Width_result FFFF_width(const std::array<double, 4>& masses,
                        std::span<const Diagram> diagrams,
                        const Colour_matrix& colour, double rel_tolerance,
                        double abs_tolerance, bool subtract_resonances)
{
   return width("FFFF_width", &FFFF_coefficients, 6, 2, masses, diagrams,
                colour, rel_tolerance, abs_tolerance, false,
                subtract_resonances);
}

Width_result SFFS_width(const std::array<double, 4>& masses,
                        std::span<const Diagram> diagrams,
                        const Colour_matrix& colour, double rel_tolerance,
                        double abs_tolerance, bool subtract_resonances)
{
   return width("SFFS_width", &SFFS_coefficients, 6, 1, masses, diagrams,
                colour, rel_tolerance, abs_tolerance, false,
                subtract_resonances);
}

bool can_calculate(const std::array<double, 4>& masses,
                   std::span<const Diagram> diagrams)
{
   return std::none_of(diagrams.begin(), diagrams.end(), [&](const auto& d) {
      const bool zero_a = d.aL == 0. && d.aR == 0.;
      const bool zero_b = d.bL == 0. && d.bR == 0.;
      return !zero_a && !zero_b && d.width <= 0. && is_resonant(masses, d);
   });
}

bool has_resonance(const std::array<double, 4>& masses,
                   std::span<const Diagram> diagrams)
{
   return std::any_of(diagrams.begin(), diagrams.end(), [&](const auto& d) {
      const bool zero_a = d.aL == 0. && d.aR == 0.;
      const bool zero_b = d.bL == 0. && d.bR == 0.;
      return !zero_a && !zero_b && is_resonant(masses, d);
   });
}

double SFFV_squared_amplitude(const std::array<double, 4>& masses, double s12,
                              double s23, std::span<const Diagram> diagrams,
                              const Colour_matrix& colour)
{
   Squared_amplitude sq(&SFFV_coefficients, 10, masses, diagrams, colour);
   return sq(s12, s23);
}

Width_result SFFV_width(const std::array<double, 4>& masses,
                        std::span<const Diagram> diagrams,
                        const Colour_matrix& colour, double rel_tolerance,
                        double abs_tolerance, bool subtract_resonances)
{
   if (!(masses[3] > 0.)) {
      throw std::invalid_argument(
         "SFFV_width: the vector boson must be massive");
   }
   return width("SFFV_width", &SFFV_coefficients, 10, 1, masses, diagrams,
                colour, rel_tolerance, abs_tolerance, false,
                subtract_resonances);
}

double FFFF_width_estimate(const std::array<double, 4>& masses,
                           std::span<const Diagram> diagrams,
                           const Colour_matrix& colour)
{
   return std::abs(width("FFFF_width_estimate", &FFFF_coefficients, 6, 2,
                         masses, diagrams, colour, default_rel_tolerance, 0.,
                         true)
                      .value);
}

double SFFS_width_estimate(const std::array<double, 4>& masses,
                           std::span<const Diagram> diagrams,
                           const Colour_matrix& colour)
{
   return std::abs(width("SFFS_width_estimate", &SFFS_coefficients, 6, 1,
                         masses, diagrams, colour, default_rel_tolerance, 0.,
                         true)
                      .value);
}

double SFFV_width_estimate(const std::array<double, 4>& masses,
                           std::span<const Diagram> diagrams,
                           const Colour_matrix& colour)
{
   if (!(masses[3] > 0.)) {
      throw std::invalid_argument(
         "SFFV_width_estimate: the vector boson must be massive");
   }
   return std::abs(width("SFFV_width_estimate", &SFFV_coefficients, 10, 1,
                         masses, diagrams, colour, default_rel_tolerance, 0.,
                         true)
                      .value);
}

} // namespace three_body
} // namespace flexiblesusy
