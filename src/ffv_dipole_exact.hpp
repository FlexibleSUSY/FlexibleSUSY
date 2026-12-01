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

#ifndef FFV_DIPOLE_EXACT_H
#define FFV_DIPOLE_EXACT_H

#include <array>
#include <complex>

/**
 * @file ffv_dipole_exact.hpp
 * @brief Dipole form factors A2L, A2R of f_j -> f_i gamma at one loop
 *        with the full dependence on the external fermion masses.
 *
 * The loop functions of hep-ph/9510309 used in FFV_form_factors.cpp.in
 * neglect the masses of the external fermions, i.e. they are the
 * leading term of an expansion in m_ext^2/max(m_F^2, m_B^2), where m_F
 * and m_B are the masses of the fermion and the boson in the loop.
 * When both loop particles are light, e.g. a scalar or a Z' lighter
 * than the muon, this expansion breaks down.  The functions below
 * evaluate the dipole form factors from the exact Feynman-parameter
 * integrals at q^2 = 0 with on-shell external fermions instead.
 *
 * They are used only when use_exact() is true, so that the results
 * for heavy loop particles stay those of the expansion.  Every call
 * prints a warning, because this regime is not tested within a full
 * model calculation.
 *
 * Conventions: those of FFV_form_factors.cpp.in.  a = (aL, aR) are
 * the chiral couplings of the vertex with the incoming fermion f_j,
 * b = (bL, bR) those of the vertex with the outgoing fermion f_i.
 * The functions return {A2L, A2R} without the common factor
 * oneOver32PiSqr * (photon coupling of the emitter), i.e. they
 * replace massFactor * {A2L, A2R} of the expansion.
 */

namespace flexiblesusy
{
namespace ffv_loop_functions
{
namespace exact_dipole
{

/// The exact integrals are used if m_ext^2 > light_ratio * max(m_F^2, m_B^2).
/// The expansion is off by about 0.5 * m_ext^2/max(m_F^2, m_B^2) there.
constexpr double light_ratio = 1e-3;

/**
 * Feynman-parameter integrals over the simplex x + y + z = 1 of
 * w(x,y,z)/Delta, Delta = (1-z) ma^2 + z mb^2 - z (x mj^2 + y mi^2),
 * for w = z x, z y, z, 1 - z.
 */
struct Integrals {
   double zx{};
   double zy{};
   double z{};
   double one_minus_z{};
};

/// integrals over Feynman parameters, see Integrals (prints no warning)
Integrals integrals(double ma, double mb, double mj, double mi);

using Couplings = std::array<std::complex<double>, 2>;
using Form_factors = std::array<std::complex<double>, 2>;

/**
 * Decides whether the exact form factors are used for a diagram with
 * external masses mj, mi and loop masses mF, mB.  Returns true if both
 * loop particles are light compared to the external fermions (see
 * light_ratio) and the diagram is below threshold (max(mi, mj) < mF + mB).
 * If the loop particles are light, but the diagram is above threshold
 * (the form factor has an imaginary part), it returns false and prints
 * a warning that the expansion is used outside its range of validity.
 */
bool use_exact(double mj, double mi, double mF, double mB);

/// as above, but false without a warning if the couplings a or b vanish
/// identically (e.g. flavour-violating couplings in a model without
/// flavour violation), where the diagram doesn't contribute
bool use_exact(const Couplings& a, const Couplings& b, double mj, double mi,
               double mF, double mB);

/// photon emitted from the scalar line (scalar mS, fermion mF in the loop)
Form_factors A2_SSF(const Couplings& a, const Couplings& b, double mj,
                    double mi, double mF, double mS);

/// photon emitted from the fermion line (fermion mF, scalar mS in the loop)
Form_factors A2_FFS(const Couplings& a, const Couplings& b, double mj,
                    double mi, double mF, double mS);

/// photon emitted from the fermion line (fermion mF, vector mV in the
/// loop, Feynman gauge)
Form_factors A2_FFV(const Couplings& a, const Couplings& b, double mj,
                    double mi, double mF, double mV);

} // namespace exact_dipole
} // namespace ffv_loop_functions
} // namespace flexiblesusy

#endif
