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

#ifndef DECAYS_THREE_BODY_DECAYS_H
#define DECAYS_THREE_BODY_DECAYS_H

#include <array>
#include <complex>
#include <span>
#include <vector>

namespace flexiblesusy
{
namespace three_body
{

/**
 * Generic tree-level diagrams of a fermion decaying into three fermions,
 * F0(p0) -> F1(p1) F2(p2) F3(p3), through one scalar or vector boson.
 *
 * Every diagram is written in one of three canonical forms (pairings),
 *
 *    pairing 1:  [ubar1 A u0] X [ubar2 B v3],   q^2 = s23
 *    pairing 2:  [ubar2 A u0] X [ubar1 B v3],   q^2 = s13
 *    pairing 3:  [ubar3 A u0] X [ubar1 B v2],   q^2 = s12
 *
 * with A = aL PL + aR PR, B = bL PL + bR PR for a scalar and
 * A = gamma^mu (aL PL + aR PR), B = gamma^nu (bL PL + bR PR) for a vector
 * boson X, where i A and i B are the Feynman rules of the vertices.  The
 * propagator is i/(q^2 - M^2 + i M Gamma) for a scalar and
 * i (-g^{mu nu} + kappa q^mu q^nu)/(q^2 - M^2 + i M Gamma) for a vector,
 * with kappa = 1/M^2 in unitary gauge (0 for a massless vector).  A width
 * in a vector propagator breaks gauge invariance at order Gamma/M.  In the
 * widths (*_width), a propagator has its width only if q^2 comes within
 * sqrt(2.7^2 + 1) M Gamma of the pole in the Dalitz region (as CalcHEP),
 * otherwise zero width.
 *
 * A diagram with a fermion chain in the other direction is brought into
 * canonical form with sbar_x G s_y = -s'bar_y G' s'_x, G' = C G^T C^-1
 * (Denner's fermion-flow rules, which also give the relative signs of the
 * pairings): then scalar couplings stay (L, R), vector couplings become
 * (-R, -L), without any other sign.
 *
 * See utils/three_body_decays/ for the derivation and its checks.
 */
enum class Propagator { scalar, vector, fermion };

/**
 * A diagram of a three-body decay in canonical form.  The same structure
 * describes the scalar decays S0 -> S1 F2 F3 (see SFFS_width): there the
 * single fermion chain is [ubar2 ... v3]; pairing 1 is a scalar or vector X
 * between (S0, S1) and (F2, F3) (aL = coupling of the S0-S1-X vertex, the
 * coefficient of (p0 + p1)^mu for a vector, with incoming S0 and outgoing
 * S1; bL, bR the couplings at F2 F3), pairings 2 and 3 a fermion propagator
 * with S0 at the vertex with F2 (pairing 2, q^2 = s13) or with F3 (pairing 3,
 * q^2 = s12); aL, aR are the couplings of the vertex with F2, bL, bR of the
 * one with F3.  See utils/three_body_decays/sffs.py.
 *
 * For S0 -> F1 F2 V3 (see SFFV_width) the chain is [ubar1 ... v2];
 * pairings 1 and 2 are fermion propagators with S0 at the vertex with F1
 * (pairing 1, V3 at F2, q^2 = s23) or with F2 (pairing 2, V3 at F1,
 * q^2 = s13), pairing 3 a scalar or vector X with S0 -> X V3 (aL = the
 * coefficient of (p0 + q)^mu with incoming S0 and outgoing X, or of
 * g^{mu nu}) and X -> F1 F2 (bL, bR), q^2 = s12.  aL, aR are the couplings
 * of the vertex with F1, bL, bR of the one with F2.  See
 * utils/three_body_decays/sffv.py.
 */
struct Diagram {
   int pairing{1}; ///< 1, 2 or 3
   Propagator propagator{Propagator::scalar};
   std::complex<double> aL{}, aR{}; ///< couplings of the first vertex
   std::complex<double> bL{}, bR{}; ///< couplings of the other vertex
   double mass{};                   ///< mass of the propagator
   double width{};                  ///< width of the propagator
   double kappa{};                  ///< coefficient of q^mu q^nu (vector only)
   int colour{}; ///< index of the colour structure in the colour matrix
};

using FFFF_diagram = Diagram;

/**
 * Colour factors of pairs of colour structures a, b of the diagrams,
 * sum over colours of C_a C_b^* divided by the dimension of the colour
 * representation of the decaying particle.  The matrix is hermitian;
 * entries between different colour structures can be complex, e.g. with
 * several colour octets (structures with f and d, or with factors of i).
 * Empty: all diagrams are uncoloured (factor 1).
 */
using Colour_matrix = std::vector<std::vector<std::complex<double>>>;
using FFFF_colour_matrix = Colour_matrix;

/**
 * Coefficients of 1, s12, s23, s12^2, s12 s23, s23^2, s12^3, s12^2 s23,
 * s12 s23^2, s23^3 of a polynomial in s12 = (p1 + p2)^2 and
 * s23 = (p2 + p3)^2 (s13 is eliminated by momentum conservation,
 * s12 + s13 + s23 = m0^2 + m1^2 + m2^2 + m3^2).
 */
using Polynomial = std::array<std::complex<double>, 10>;
using FFFF_polynomial = Polynomial;

/**
 * sum over spins of M_D M_E^* without the propagator denominators, as a
 * polynomial in s12 and s23 (generated, three_body_decays_FFFF.cpp and
 * three_body_decays_SFFS.cpp)
 */
Polynomial FFFF_coefficients(const std::array<double, 4>& masses,
                             const Diagram& D, const Diagram& E);
Polynomial SFFS_coefficients(const std::array<double, 4>& masses,
                             const Diagram& D, const Diagram& E);
Polynomial SFFV_coefficients(const std::array<double, 4>& masses,
                             const Diagram& D, const Diagram& E);

/// value of the polynomial at (s12, s23)
std::complex<double> evaluate(const Polynomial&, double s12, double s23);

/// |M|^2 summed over all spins at the phase-space point (s12, s23), with
/// the widths of the diagrams in all propagators
double FFFF_squared_amplitude(const std::array<double, 4>& masses, double s12,
                              double s23, std::span<const Diagram> diagrams,
                              const Colour_matrix& colour = {});
double SFFS_squared_amplitude(const std::array<double, 4>& masses, double s12,
                              double s23, std::span<const Diagram> diagrams,
                              const Colour_matrix& colour = {});
/// summed over the polarizations of the vector V3 (mass masses[3] > 0)
double SFFV_squared_amplitude(const std::array<double, 4>& masses, double s12,
                              double s23, std::span<const Diagram> diagrams,
                              const Colour_matrix& colour = {});

/// whether the propagator of the diagram can be on shell inside the Dalitz
/// region
bool is_resonant(const std::array<double, 4>& masses, const Diagram& d);

/**
 * Whether the width can be calculated: false if a contributing diagram
 * (couplings non-zero at both vertices) is resonant (is_resonant) but has
 * no width.  Such a final state is then left to the two-body decay into
 * the propagator particle.
 */
bool can_calculate(const std::array<double, 4>& masses,
                   std::span<const Diagram> diagrams);

/// whether a contributing diagram (couplings non-zero at both vertices) is
/// resonant (is_resonant)
bool has_resonance(const std::array<double, 4>& masses,
                   std::span<const Diagram> diagrams);

/**
 * Width of an SM particle that is not in the decay table, as a propagator:
 * the Z boson, the W boson and the top quark (PDG); 0 for the others.
 *
 * @param pdg PDG code (of the particle or the antiparticle)
 */
double sm_width(int pdg) noexcept;

/// largest number of threads chosen automatically: more add CPU time
/// without making the three-body decays faster (the longest task and the
/// serial part remain)
constexpr unsigned max_automatic_threads = 8;

/**
 * Number of threads for the three-body decays.
 *
 * @param requested number of threads (FlexibleDecay[10]), 0 = automatic:
 *    the physical cores available to the process (CPU affinity on Linux,
 *    SMT siblings counted once) minus the load average of the last minute,
 *    at least 1 and at most max_automatic_threads
 * @param tasks number of tasks (upper limit)
 * @return number of threads, at least 1
 */
unsigned number_of_threads(unsigned requested, unsigned tasks);

/**
 * Number of distinct physical cores among logical CPUs, given by their
 * (package id, core id).  A CPU with an unknown id (< 0) counts as a core
 * of its own.
 */
unsigned count_physical_cores(std::span<const std::array<int, 2>> ids);
inline bool FFFF_is_resonant(const std::array<double, 4>& masses,
                             const Diagram& d)
{
   return is_resonant(masses, d);
}

struct Width_result {
   double value{};
   double error{}; ///< estimate of the absolute error
};

/// default relative tolerance of the integration over the Dalitz region
constexpr double default_rel_tolerance = 1e-4;

/**
 * Partial width of F0 -> F1 F2 F3 (FFFF_width, averaged over the spin of
 * F0), S0 -> S1 F2 F3 (SFFS_width) or S0 -> F1 F2 V3 (SFFV_width, massive
 * V3), with the colour factors of the colour matrix.  The symmetry factor of
 * identical final-state particles is not included.  Decays with m0 - m1 - m2 -
 * m3 <= 1e-6 m0 are treated as closed.  A propagator without a width must not
 * go on shell inside the Dalitz region; otherwise std::invalid_argument is
 * thrown (see is_resonant and can_calculate).
 *
 * Resonant propagators (with a width) are integrated in q^2 = M^2 + M Gamma
 * sinh(u) around their poles.  With subtract_resonances, the on-shell part of
 * each resonant diagram is subtracted at each point of the Dalitz plot
 * (diagram subtraction, cf. arXiv:0805.3067): |M_R|^2 with the numerator at
 * q^2 = M^2 and the decay angle of the propagator kept, times the
 * Breit-Wigner factor, divided by the fraction of the Breit-Wigner inside
 * the Dalitz region.  Its integral is exactly Gamma(0 -> X l) Gamma(X -> j k)
 * / Gamma_X (narrow-width approximation), i.e. the two-body decay into the
 * propagator particle X followed by its decay, so that the three-body width
 * can be added to the two-body ones without double counting, and the sum is
 * the width with all diagrams.  The remainder
 * holds the non-resonant diagrams, the interference with the resonant ones
 * and the off-shell part of the resonant ones; it can be negative.
 *
 * The integration stops when the error estimate is below rel_tolerance times
 * the width or below abs_tolerance (in GeV), whichever is larger.  An absolute
 * tolerance saves most of the run time spent on negligible channels.
 */
Width_result FFFF_width(const std::array<double, 4>& masses,
                        std::span<const Diagram> diagrams,
                        const Colour_matrix& colour = {},
                        double rel_tolerance = default_rel_tolerance,
                        double abs_tolerance = 0.,
                        bool subtract_resonances = true);
Width_result SFFS_width(const std::array<double, 4>& masses,
                        std::span<const Diagram> diagrams,
                        const Colour_matrix& colour = {},
                        double rel_tolerance = default_rel_tolerance,
                        double abs_tolerance = 0.,
                        bool subtract_resonances = true);
Width_result SFFV_width(const std::array<double, 4>& masses,
                        std::span<const Diagram> diagrams,
                        const Colour_matrix& colour = {},
                        double rel_tolerance = default_rel_tolerance,
                        double abs_tolerance = 0.,
                        bool subtract_resonances = true);

/**
 * Rough estimates of FFFF_width, SFFS_width and SFFV_width: one 21-point
 * Gauss-Kronrod rule in each of the two integrations (441 evaluations of the
 * squared amplitude, without adaptive refinement).  They give the scale of the
 * absolute integration tolerance for a particle without two-body decays, for
 * which the widths of channels that vanish up to rounding (e.g. flavour
 * violating ones without flavour violation) would otherwise be integrated to
 * the iteration limit.  They return the absolute value, as a width with
 * subtracted resonances can be negative.
 */
double FFFF_width_estimate(const std::array<double, 4>& masses,
                           std::span<const Diagram> diagrams,
                           const Colour_matrix& colour = {});
double SFFS_width_estimate(const std::array<double, 4>& masses,
                           std::span<const Diagram> diagrams,
                           const Colour_matrix& colour = {});
double SFFV_width_estimate(const std::array<double, 4>& masses,
                           std::span<const Diagram> diagrams,
                           const Colour_matrix& colour = {});

} // namespace three_body
} // namespace flexiblesusy

#endif
