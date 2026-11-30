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
 * @todo implement formulas for most general forms of amplitudes
 */

#include "decay_amplitudes.hpp"
#include "wrappers.hpp"
#include "src/numerics2.hpp"

#include <array>
#include <cmath>
#include <optional>

namespace flexiblesusy {

double Decay_amplitude_SSS::square() const
{
   return AbsSqr(form_factor);
}

double Decay_amplitude_SSV::square() const
{
   if (m_vector <= massless_vector_threshold) {
      // eq. B36 of http://etheses.dur.ac.uk/2301 is incorrect
      // if the amplitude fullfils the Ward indentity & the vector is physical (i.e. transversal)
      //    then the amplitude is identically 0
      return 0.;
   }

   const double m_in_sq = Sqr(m_decay);
   const double m_s_sq = Sqr(m_scalar);
   const double m_v_sq = Sqr(m_vector);

   return (Sqr(m_in_sq) + Sqr(m_v_sq - m_s_sq)
           - 2. * m_in_sq * (m_s_sq + m_v_sq))
      * AbsSqr(form_factor) / m_v_sq;
}

namespace
{

/**
 * The two forms of the squared amplitude of S -> V V with at least one
 * massless vector, from the Ward identity used to eliminate form_factor_g
 * (first) or form_factor_21 (second), if both form factors are non-zero
 * (loop-induced decays); eq. B.38 of http://etheses.dur.ac.uk/2301
 */
std::optional<std::array<double, 2>>
ward_identity_forms(const Decay_amplitude_SVV& a)
{
   if (is_zero(a.form_factor_21) || is_zero(a.form_factor_g)) {
      return std::nullopt;
   }

   const double fgSqr = AbsSqr(a.form_factor_g);
   const double f21Sqr = AbsSqr(a.form_factor_21);
   const double fepsSqr = AbsSqr(a.form_factor_eps);

   if (a.m_vector_1 <= a.massless_vector_threshold &&
       a.m_vector_2 <= a.massless_vector_threshold) {
      return std::array<double, 2>{0.5 * Power4(a.m_decay) * (f21Sqr + fepsSqr),
                                   2. * fgSqr +
                                      0.5 * Power4(a.m_decay) * fepsSqr};
   }

   if (a.m_vector_1 <= a.massless_vector_threshold ||
       a.m_vector_2 <= a.massless_vector_threshold) {
      const double m_s_sq = Sqr(a.m_decay);
      const double m_vec_sq = a.m_vector_1 <= a.massless_vector_threshold
                                 ? Sqr(a.m_vector_2)
                                 : Sqr(a.m_vector_1);
      const double prefactor = 0.25 * Sqr(m_s_sq - m_vec_sq);
      return std::array<double, 2>{2. * prefactor * (f21Sqr + fepsSqr),
                                   2. * (fgSqr + prefactor * fepsSqr)};
   }

   return std::nullopt;
}

} // anonymous namespace

/**
 * Relative violation |1 - res1/res2| of the Ward identity between the two
 * forms of the squared amplitude (see ward_identity_forms()); 0 if the
 * check doesn't apply (no massless vector, or a tree-level amplitude
 * with form_factor_g or form_factor_21 equal to zero).  A violation comes
 * from higher-order effects, e.g. from the different renormalization of
 * the masses in the loops and of the external masses.
 */
double Decay_amplitude_SVV::ward_identity_violation() const
{
   const auto forms = ward_identity_forms(*this);
   if (!forms || (*forms)[1] == 0.) {
      return 0.;
   }
   return std::abs(1. - std::abs((*forms)[0] / (*forms)[1]));
}

// @todo In future versions handle tricky corner cases where e.g. the photon
//       mass is obtained from diagonalisation of a mass matrix and is
//       numerically non-zero. Currently would be treated as a massive vector.
// @todo Numerically validate decays of generic scalar to two massive on-shell
//       vectors. So far we have not studied an example like this.
double Decay_amplitude_SVV::square() const
{
   if (m_decay < m_vector_1 + m_vector_2) {
      WARNING("Warning in Decay_amplitude_SVV::square(): decaying particle mass smaller than sum of product masses. Returning 0.");
      return 0.;
   }

   if (m_vector_1 <= massless_vector_threshold ||
       m_vector_2 <= massless_vector_threshold) {
      // loop-induced decays: use the form with form_factor_g eliminated,
      // since form_factor_21 is not sensitive to the renormalization
      // scheme in which the Higgs mass is defined (the violation of the
      // Ward identity is reported by the decay calculation, see
      // ward_identity_violation())
      if (const auto forms = ward_identity_forms(*this)) {
         return (*forms)[0];
      }

      // full expression for tree-level decays where one of the form factors
      // might be 0
      const double fgSqr = AbsSqr(form_factor_g);
      const double f21Sqr = AbsSqr(form_factor_21);
      const double fepsSqr = AbsSqr(form_factor_eps);

      if (m_vector_1 <= massless_vector_threshold &&
          m_vector_2 <= massless_vector_threshold) {
         const double Refgf21 = Re(form_factor_g * Conj(form_factor_21));
         return 4. * fgSqr + Sqr(m_decay) * Refgf21 +
                0.5 * Power4(m_decay) * fepsSqr;
      }

      const double m_s_sq = Sqr(m_decay);
      const double m_vec_sq = m_vector_1 <= massless_vector_threshold ? Sqr(m_vector_2) : Sqr(m_vector_1);
      const double prefactor = 0.25*Sqr(m_s_sq - m_vec_sq);
      return 3. * fgSqr + prefactor * (2. * fepsSqr - f21Sqr);
   }

   // massive vectors: physical (on-shell) vector masses on purpose; this
   // breaks the equivalence theorem for heavy scalars (see the note above
   // Decay_amplitude_VSS::square())
   const double m_s_sq = Sqr(m_decay);
   const double m_s_4 = Power4(m_decay);
   const double m_1_sq = Sqr(m_vector_1);
   const double m_1_4 = Power4(m_vector_1);
   const double m_2_sq = Sqr(m_vector_2);
   const double m_2_4 = Power4(m_vector_2);

   const double mgg = 0.25 * AbsSqr(form_factor_g) * (
      m_s_4 + m_1_4 + m_2_4 + 10. * m_1_sq * m_2_sq
      - 2. * m_s_sq * (m_1_sq + m_2_sq)) / (m_1_sq * m_2_sq);

   const double m33 = 0.0625 * Sqr(m_s_4 + Sqr(m_1_sq - m_2_sq)
                                   - 2. * m_s_sq * (m_1_sq + m_2_sq))
      * AbsSqr(form_factor_21) / (m_1_sq * m_2_sq);

   const double mepseps = AbsSqr(form_factor_eps) * (
      0.5 * Sqr(m_s_sq - m_1_sq - m_2_sq) - 2. * m_1_sq * m_2_sq);

   const double mg3 = 0.25 * (m_s_4 * m_s_sq - 3. * m_s_4 * (m_1_sq + m_2_sq)
                              - Sqr(m_1_sq - m_2_sq) * (m_1_sq + m_2_sq)
                              + m_s_sq * (3. * m_1_4 + 2. * m_1_sq * m_2_sq
                                          + 3. * m_2_4))
      * Re(form_factor_g * Conj(form_factor_21)) / (m_1_sq * m_2_sq);

   return mgg + m33 + mepseps + mg3;
}

Decay_amplitude_SSS operator*(std::complex<double> factor, Decay_amplitude_SSS const& amp2) {
   Decay_amplitude_SSS amp;
   amp.m_decay = amp2.m_decay;
   amp.m_scalar_1 = amp2.m_scalar_1;
   amp.m_scalar_2 = amp2.m_scalar_2;
   amp.form_factor = factor * amp2.form_factor;
   return amp;
}
Decay_amplitude_SSS operator*(Decay_amplitude_SSS const& amp2, std::complex<double> factor) {
   return operator*(factor, amp2);
}

Decay_amplitude_SSV operator*(std::complex<double> factor, Decay_amplitude_SSV const& amp2) {
   Decay_amplitude_SSV amp;
   amp.m_decay = amp2.m_decay;
   amp.m_scalar = amp2.m_scalar;
   amp.m_vector = amp2.m_vector;
   amp.massless_vector_threshold = amp2.massless_vector_threshold;
   amp.form_factor = factor * amp2.form_factor;
   return amp;
}
Decay_amplitude_SSV operator*(Decay_amplitude_SSV const& amp2, std::complex<double> factor) {
   return operator*(factor, amp2);
}

Decay_amplitude_SVV operator* (std::complex<double> factor, Decay_amplitude_SVV const& amp2) {
   Decay_amplitude_SVV amp;
   amp.m_decay = amp2.m_decay;
   amp.m_vector_1 = amp2.m_vector_1;
   amp.m_vector_2 = amp2.m_vector_2;
   amp.massless_vector_threshold = amp2.massless_vector_threshold;
   amp.form_factor_g = factor * amp2.form_factor_g;
   amp.form_factor_11 = factor * amp2.form_factor_11;
   amp.form_factor_12 = factor * amp2.form_factor_12;
   amp.form_factor_21 = factor * amp2.form_factor_21;
   amp.form_factor_22 = factor * amp2.form_factor_22;
   amp.form_factor_eps = factor * amp2.form_factor_eps;
   return amp;
}
Decay_amplitude_SVV operator*(Decay_amplitude_SVV const& amp2, std::complex<double> factors) {
   return operator*(factors, amp2);
}

Decay_amplitude_SFF operator*(std::complex<double> factor, Decay_amplitude_SFF const& amp2) {
   Decay_amplitude_SFF amp;
   amp.m_decay = amp2.m_decay;
   amp.m_fermion_1 = amp2.m_fermion_1;
   amp.m_fermion_2 = amp2.m_fermion_2;
   amp.form_factor_left = factor * amp2.form_factor_left;
   amp.form_factor_right = factor * amp2.form_factor_right;
   return amp;
}
Decay_amplitude_SFF operator*(Decay_amplitude_SFF const& amp, std::complex<double> factor) {
   return operator*(factor, amp);
}

Decay_amplitude_FFS operator*(std::complex<double> factor,
                              Decay_amplitude_FFS const& amp2)
{
   Decay_amplitude_FFS amp;
   amp.m_decay = amp2.m_decay;
   amp.m_fermion = amp2.m_fermion;
   amp.m_scalar = amp2.m_scalar;
   amp.form_factor_left = factor * amp2.form_factor_left;
   amp.form_factor_right = factor * amp2.form_factor_right;
   return amp;
}
Decay_amplitude_FFS operator*(Decay_amplitude_FFS const& amp,
                              std::complex<double> factor)
{
   return operator*(factor, amp);
}

Decay_amplitude_FFV operator*(std::complex<double> factor,
                              Decay_amplitude_FFV const& amp2)
{
   Decay_amplitude_FFV amp;
   amp.m_decay = amp2.m_decay;
   amp.m_fermion = amp2.m_fermion;
   amp.m_vector = amp2.m_vector;
   amp.massless_vector_threshold = amp2.massless_vector_threshold;
   amp.form_factor_gam_left = factor * amp2.form_factor_gam_left;
   amp.form_factor_gam_right = factor * amp2.form_factor_gam_right;
   amp.form_factor_p_1 = factor * amp2.form_factor_p_1;
   amp.form_factor_p_2 = factor * amp2.form_factor_p_2;
   return amp;
}
Decay_amplitude_FFV operator*(Decay_amplitude_FFV const& amp,
                              std::complex<double> factor)
{
   return operator*(factor, amp);
}

double Decay_amplitude_SFF::square() const
{
   const double m_in_sq = Sqr(m_decay);
   const double m_1_sq = Sqr(m_fermion_1);
   const double m_2_sq = Sqr(m_fermion_2);

   return (m_in_sq - m_1_sq - m_2_sq) *
      (AbsSqr(form_factor_left) + AbsSqr(form_factor_right))
      - 4. * m_fermion_1 * m_fermion_2 * Re(
         form_factor_left * Conj(form_factor_right));
}

double Decay_amplitude_FFS::square() const
{
   const double m_in_sq = Sqr(m_decay);
   const double m_f_sq = Sqr(m_fermion);
   const double m_s_sq = Sqr(m_scalar);

   return 0.5 * (m_in_sq + m_f_sq - m_s_sq) *
      (AbsSqr(form_factor_left) + AbsSqr(form_factor_right))
      + 2. * m_decay * m_fermion * Re(
         form_factor_left * Conj(form_factor_right));
}

// Squared amplitude averaged over the spin of the decaying fermion and
// summed over the final state, for the vertex given in the header.
//
// Massive vector: eq. (2.8) of Goodsell, Liebler, Staub, arXiv:1703.09237
// (whose p terms, with p the momentum of the decaying fermion, have the
// opposite sign).  The terms with form_factor_gam_left/right, the only ones
// filled for tree-level decays, agree with FermionToFermionVectorBoson in
// SPheno 4.0.5 and with eq. (B.39b) of M. Gigg's thesis (Durham, 2008).
// The p terms hold for p = momentum of either fermion.
//
// Massless vector: not given in arXiv:1703.09237; the massive formula can't
// be evaluated at m_vector = 0, as its p terms are divided by m_vector^2.
// The polarization sum is -g_{mu nu}, with p = momentum of the decaying
// fermion; this is only correct for amplitudes that fulfil the Ward
// identity, as loop-induced decays like Chi(2) -> Chi(1) gamma, and then
// it is the m_vector -> 0 limit of the massive result.  All six
// coefficients were checked against Tr[(p2/ + m) G^mu (p1/ + M) Gbar^nu]
// (-g_{mu nu}) / 2 with explicit Dirac matrices; c6 is -M^3 m (it was
// -M m (M^2 + m^2)/2 before, a slip without effect so far, as the p terms
// only appear in loop-induced decays).
//
// Both cases agree with SquareAmp_FtoFV of SARAH 4.15.5, whose p terms
// have the opposite sign.
double Decay_amplitude_FFV::square() const
{
   const double m_in_sq = Sqr(m_decay);
   const double m_f_sq = Sqr(m_fermion);

   if (m_vector <= massless_vector_threshold) {
      const double c1 = m_in_sq + m_f_sq;
      const double c2 = -0.5 * m_in_sq * (m_in_sq + m_f_sq);
      const double c3 = -4. * m_decay * m_fermion;
      const double c4 = -m_in_sq * m_fermion;
      const double c5 = -0.5 * m_decay * (m_in_sq + m_f_sq);
      const double c6 = -m_in_sq * m_decay * m_fermion;

      return c1 * (AbsSqr(form_factor_gam_left) + AbsSqr(form_factor_gam_right))
         + c2 * (AbsSqr(form_factor_p_1) + AbsSqr(form_factor_p_2))
         + 2. * c3 * Re(form_factor_gam_left * Conj(form_factor_gam_right))
         + 2. * c4 * (Re(form_factor_gam_left * Conj(form_factor_p_1))
                      + Re(form_factor_gam_right * Conj(form_factor_p_2)))
         + 2. * c5 * (Re(form_factor_gam_left * Conj(form_factor_p_2))
                      + Re(form_factor_gam_right * Conj(form_factor_p_1)))
         + 2. * c6 * Re(form_factor_p_1 * Conj(form_factor_p_2));
   }

   const double m_in_4 = Power4(m_decay);
   const double m_f_4 = Power4(m_fermion);
   const double m_v_sq = Sqr(m_vector);
   const double m_v_4 = Power4(m_vector);

   const double c1 = 0.5 * (m_in_4 + m_f_4 + m_f_sq * m_v_sq - 2. * m_v_4
                            + m_in_sq * (m_v_sq - 2. * m_f_sq)) / m_v_sq;

   const double c2 = 0.125 * ((m_in_sq + m_f_sq - m_v_sq) * (
                                 m_in_4  + Sqr(m_f_sq - m_v_sq)
                                 - 2. * m_in_sq * (m_f_sq + m_v_sq))) / m_v_sq;

   const double c3 = -3. * m_decay * m_fermion;

   const double c4 = 0.25 * (m_fermion * (m_in_4 + Sqr(m_f_sq - m_v_sq)
                                          - 2. * m_in_sq * (m_f_sq + m_v_sq)))
      / m_v_sq;

   const double c5 = 0.25 * (m_decay * (m_in_4 + Sqr(m_f_sq - m_v_sq)
                                        - 2. * m_in_sq * (m_f_sq + m_v_sq)))
      / m_v_sq;

   const double c6 = 0.25 * (m_decay * m_fermion * (
                                m_in_4 + Sqr(m_f_sq - m_v_sq) - 2. * m_in_sq * (
                                   m_f_sq + m_v_sq))) / m_v_sq;

   return c1 * (AbsSqr(form_factor_gam_left) + AbsSqr(form_factor_gam_right))
      + c2 * (AbsSqr(form_factor_p_1) + AbsSqr(form_factor_p_2))
      + 2. * c3 * Re(form_factor_gam_left * Conj(form_factor_gam_right))
      + 2. * c4 * Re(form_factor_gam_left * Conj(form_factor_p_1)
                     + form_factor_gam_right * Conj(form_factor_p_2))
      + 2. * c5 * Re(form_factor_gam_left * Conj(form_factor_p_2)
                     + form_factor_gam_right * Conj(form_factor_p_1))
      + 2. * c6 * Re(form_factor_p_1 * Conj(form_factor_p_2));
}

// Squared amplitudes of tree-level decays of a massive vector boson,
// summed over the spins and polarizations of the final state and
// averaged over the 3 polarizations of the decaying vector.  They agree
// with VectorBosonToTwoScalars, VectorBosonToTwoFermionsC,
// VectorBosonToScalarAndVectorBoson and VectorBosonToTwoVectorBosons in
// SPheno 4.0.7.
//
// As for Decay_amplitude_SSV, decays into a massless vector return 0:
// gauge invariance forbids a tree-level coupling of a massless gauge boson
// in these channels, so a non-zero form factor is numerical noise.
//
// Note on the masses: the final-state vectors are external on-shell
// states, so their masses in the polarization sums are the physical
// (1-loop) masses on purpose, while the couplings come from the model at
// the scale of the decay.  The difference is of higher order, but the
// longitudinal polarizations enhance it: V -> V V by (M/m_V)^4 and
// V -> V S by (M/m_V)^2, which cancel against couplings proportional to
// m_V^2 only if both use the same m_V.  This choice therefore breaks the
// Goldstone boson equivalence theorem, Gamma(Z' -> W W) = Gamma(Z' -> Z h)
// for M >> m_W.  Example: in BLSM with M_Z' = 3.7 TeV the couplings
// correspond to m_W = 76.7 GeV, but m_W = 81.0 GeV is used, so
// Gamma(Z' -> W W) is smaller by (76.7/81.0)^4 = 0.80 than in micrOMEGAs,
// which uses the masses of its couplings.  Decay_amplitude_SVV makes the
// same choice for heavy scalars.

double Decay_amplitude_VSS::square() const
{
   const double m_in_sq = Sqr(m_decay);
   const double lambda =
      KallenLambda(m_in_sq, Sqr(m_scalar_1), Sqr(m_scalar_2));

   return AbsSqr(form_factor) * lambda / (3. * m_in_sq);
}

double Decay_amplitude_VFF::square() const
{
   const double m_in_sq = Sqr(m_decay);
   const double m_1_sq = Sqr(m_fermion_1);
   const double m_2_sq = Sqr(m_fermion_2);

   const double c1 =
      2. * m_in_sq - m_1_sq - m_2_sq - Sqr(m_1_sq - m_2_sq) / m_in_sq;
   const double c2 = 12. * m_fermion_1 * m_fermion_2;

   return (c1 * (AbsSqr(form_factor_left) + AbsSqr(form_factor_right)) +
           c2 * Re(form_factor_left * Conj(form_factor_right))) /
          3.;
}

double Decay_amplitude_VVS::square() const
{
   if (m_vector <= massless_vector_threshold) {
      return 0.;
   }

   const double m_in_sq = Sqr(m_decay);
   const double m_v_sq = Sqr(m_vector);
   const double p_dot_k = 0.5 * (m_in_sq + m_v_sq - Sqr(m_scalar));

   return AbsSqr(form_factor) * (2. + Sqr(p_dot_k) / (m_in_sq * m_v_sq)) / 3.;
}

double Decay_amplitude_VVV::square() const
{
   if (m_vector_1 <= massless_vector_threshold ||
       m_vector_2 <= massless_vector_threshold) {
      return 0.;
   }

   const double m_in_sq = Sqr(m_decay);
   const double m_1_sq = Sqr(m_vector_1);
   const double m_2_sq = Sqr(m_vector_2);
   const double lambda = KallenLambda(m_in_sq, m_1_sq, m_2_sq);

   return AbsSqr(form_factor) * lambda *
          (Sqr(m_in_sq) + Sqr(m_1_sq) + Sqr(m_2_sq) +
           10. * (m_in_sq * m_1_sq + m_in_sq * m_2_sq + m_1_sq * m_2_sq)) /
          (12. * m_in_sq * m_1_sq * m_2_sq);
}

Decay_amplitude_VSS operator*(std::complex<double> factor,
                              Decay_amplitude_VSS const& amp2)
{
   Decay_amplitude_VSS amp = amp2;
   amp.form_factor = factor * amp2.form_factor;
   return amp;
}
Decay_amplitude_VSS operator*(Decay_amplitude_VSS const& amp2,
                              std::complex<double> factor)
{
   return operator*(factor, amp2);
}

Decay_amplitude_VFF operator*(std::complex<double> factor,
                              Decay_amplitude_VFF const& amp2)
{
   Decay_amplitude_VFF amp = amp2;
   amp.form_factor_left = factor * amp2.form_factor_left;
   amp.form_factor_right = factor * amp2.form_factor_right;
   return amp;
}
Decay_amplitude_VFF operator*(Decay_amplitude_VFF const& amp2,
                              std::complex<double> factor)
{
   return operator*(factor, amp2);
}

Decay_amplitude_VVS operator*(std::complex<double> factor,
                              Decay_amplitude_VVS const& amp2)
{
   Decay_amplitude_VVS amp = amp2;
   amp.form_factor = factor * amp2.form_factor;
   return amp;
}
Decay_amplitude_VVS operator*(Decay_amplitude_VVS const& amp2,
                              std::complex<double> factor)
{
   return operator*(factor, amp2);
}

Decay_amplitude_VVV operator*(std::complex<double> factor,
                              Decay_amplitude_VVV const& amp2)
{
   Decay_amplitude_VVV amp = amp2;
   amp.form_factor = factor * amp2.form_factor;
   return amp;
}
Decay_amplitude_VVV operator*(Decay_amplitude_VVV const& amp2,
                              std::complex<double> factor)
{
   return operator*(factor, amp2);
}

} // namespace flexiblesusy
