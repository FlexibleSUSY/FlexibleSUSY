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

/**
 * Integrates the squared amplitude over the Dalitz plot,
 * Gamma = 1/(256 pi^3 m0^3) int ds23 ds12 sum_spins |M|^2 / n_spin,
 * with n_spin the number of spin states of the decaying particle.  With
 * estimate = true, one 21-point Gauss-Kronrod rule is used in each
 * integration instead of the adaptive integration.
 */
Width_result width(const char* name, Coefficients coefficients,
                   std::size_t n_monomials, int n_spin,
                   const std::array<double, 4>& masses,
                   std::span<const Diagram> diagrams,
                   const Colour_matrix& colour, double rel_tolerance,
                   double abs_tolerance, bool estimate = false)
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

   for (auto& d : contributing) {
      d.width = width_near_pole(masses, d);
   }

   for (const auto& d : diagrams) {
      if (d.pairing < 1 || d.pairing > 3) {
         throw std::invalid_argument(std::string(name) + ": invalid pairing " +
                                     std::to_string(d.pairing));
      }
      if (d.width <= 0. && is_resonant(masses, d)) {
         throw std::invalid_argument(
            std::string(name) + ": the propagator with mass " +
            std::to_string(d.mass) + " can be on shell, but has no width");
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

   // By default, GSL aborts if the requested precision is not reached.
   // The error estimate is returned instead.  The handler is global and the
   // widths are calculated in parallel, so it is switched off once and not
   // restored (as in root_finder.hpp).
   [[maybe_unused]] static const bool gsl_error_handler_off = [] {
      gsl_set_error_handler_off();
      return true;
   }();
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
                        double abs_tolerance)
{
   return width("FFFF_width", &FFFF_coefficients, 6, 2, masses, diagrams,
                colour, rel_tolerance, abs_tolerance);
}

Width_result SFFS_width(const std::array<double, 4>& masses,
                        std::span<const Diagram> diagrams,
                        const Colour_matrix& colour, double rel_tolerance,
                        double abs_tolerance)
{
   return width("SFFS_width", &SFFS_coefficients, 6, 1, masses, diagrams,
                colour, rel_tolerance, abs_tolerance);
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
                        double abs_tolerance)
{
   if (!(masses[3] > 0.)) {
      throw std::invalid_argument(
         "SFFV_width: the vector boson must be massive");
   }
   return width("SFFV_width", &SFFV_coefficients, 10, 1, masses, diagrams,
                colour, rel_tolerance, abs_tolerance);
}

double FFFF_width_estimate(const std::array<double, 4>& masses,
                           std::span<const Diagram> diagrams,
                           const Colour_matrix& colour)
{
   return width("FFFF_width_estimate", &FFFF_coefficients, 6, 2, masses,
                diagrams, colour, default_rel_tolerance, 0., true)
      .value;
}

double SFFS_width_estimate(const std::array<double, 4>& masses,
                           std::span<const Diagram> diagrams,
                           const Colour_matrix& colour)
{
   return width("SFFS_width_estimate", &SFFS_coefficients, 6, 1, masses,
                diagrams, colour, default_rel_tolerance, 0., true)
      .value;
}

double SFFV_width_estimate(const std::array<double, 4>& masses,
                           std::span<const Diagram> diagrams,
                           const Colour_matrix& colour)
{
   if (!(masses[3] > 0.)) {
      throw std::invalid_argument(
         "SFFV_width_estimate: the vector boson must be massive");
   }
   return width("SFFV_width_estimate", &SFFV_coefficients, 10, 1, masses,
                diagrams, colour, default_rel_tolerance, 0., true)
      .value;
}

} // namespace three_body
} // namespace flexiblesusy
