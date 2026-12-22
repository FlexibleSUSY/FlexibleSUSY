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

#ifndef DECAYS_DECAY_CHANNEL_H
#define DECAYS_DECAY_CHANNEL_H

#include <type_traits>

#include "cxx_qft/fields.hpp"
#include "decays/decay.hpp"

/**
 * @file decay_channel.hpp
 * @brief Calculation of the widths of a 2-body decay channel for all
 * generations of the final state particles, generic in the fields.
 */

namespace flexiblesusy
{

namespace detail
{

/// whether one of the PDG codes of a field is the given one
template <class Field>
constexpr bool has_pdgid(int pdgid)
{
   for (const int p : Field::pdgids) {
      if (p == pdgid) {
         return true;
      }
   }
   return false;
}

/// whether FieldOut1 FieldOut2 is a particle-antiparticle pair of a field
/// with the given PDG code
template <class FieldOut1, class FieldOut2>
constexpr bool is_pair_with_pdgid(int pdgid)
{
   return std::is_same_v<typename FieldOut1::lorentz_conjugate, FieldOut2> &&
          (has_pdgid<FieldOut1>(pdgid) || has_pdgid<FieldOut1>(-pdgid));
}

/// whether generation g of FieldOut is the decaying particle
template <class FieldIn, class FieldOut>
bool is_decaying_particle(
   const typename cxx_diagrams::field_indices<FieldIn>::type& index_in, int g)
{
   if constexpr (std::is_same_v<FieldOut, FieldIn> &&
                 FieldIn::numberOfGenerations > 1) {
      return g == index_in[0];
   } else {
      return false;
   }
}

} // namespace detail

/**
 * Whether the width of FieldIn -> FieldOut1 FieldOut2 is calculated below
 * the threshold too, because its partial width handles off-shell final
 * states: decays of the field of the SM-like Higgs boson (PDG code 25)
 * into W+ W- (24) or Z Z (23), and of the fields of the SM-like and the
 * CP-odd Higgs bosons (25, 36) into top quarks (6) or bottom quarks (5),
 * if the up- or down-type quarks have several generations.  Below the
 * threshold, the partial widths into down-type quarks are 0, but they pass
 * the tree-level coupling to the effective couplings (HiggsTools, Lilith).
 */
template <class FieldIn, class FieldOut1, class FieldOut2>
constexpr bool is_off_shell_decay_allowed()
{
   using detail::has_pdgid;
   using detail::is_pair_with_pdgid;

   const bool is_higgs = has_pdgid<FieldIn>(25);
   const bool is_pseudoscalar = has_pdgid<FieldIn>(36);

   return (is_higgs && (is_pair_with_pdgid<FieldOut1, FieldOut2>(24) ||
                        is_pair_with_pdgid<FieldOut1, FieldOut2>(23))) ||
          ((is_higgs || is_pseudoscalar) &&
           FieldOut1::numberOfGenerations > 1 &&
           (is_pair_with_pdgid<FieldOut1, FieldOut2>(6) ||
            is_pair_with_pdgid<FieldOut1, FieldOut2>(5)));
}

/**
 * Calculates the widths of FieldIn -> FieldOut1 FieldOut2 for all
 * generations of the final state particles with
 * decays_calculator.get_partial_width<FieldIn, FieldOut1, FieldOut2>()
 * and adds them to decays.
 *
 * Goldstone bosons, decays of a particle into itself and kinematically
 * closed channels are skipped; the latter not if
 * is_off_shell_decay_allowed<FieldIn, FieldOut1, FieldOut2>().  The
 * threshold uses the final-state masses of get_partial_width(), see
 * final_state_mass(): the input pole mass for a Z boson.
 *
 * If both final state fields are the same, (i, j) and (j, i) are the same
 * final state, so only the generations j >= i are calculated.
 * A vector does not decay into two identical scalars (same field and
 * generation, e.g. Z' -> h h): their state with J = 1 has orbital angular
 * momentum L = 1, which is antisymmetric under the exchange of the two
 * particles, while Bose symmetry requires a symmetric state.  The 1-loop
 * amplitude vanishes only in the sum of the diagrams, so this channel is
 * skipped rather than calculated as rounding noise.
 *
 * @param decays_calculator decays class of the model
 * @param context context of the model
 * @param mz_pole input pole mass of the Z boson
 * @param index_in field indices of the decaying particle
 * @param decays list of decays of the decaying particle
 */
template <class FieldIn, class FieldOut1, class FieldOut2,
          class Decays_calculator, class Context>
void add_decay_channel(
   Decays_calculator& decays_calculator, const Context& context,
   double mz_pole,
   const typename cxx_diagrams::field_indices<FieldIn>::type& index_in,
   Decays_list& decays)
{
   using cxx_diagrams::generation_indices;

   constexpr bool identical_final_states = std::is_same_v<FieldOut1, FieldOut2>;
   constexpr bool vector_to_identical_scalars =
      identical_final_states &&
      cxx_diagrams::fields::is_vector<FieldIn>::value &&
      cxx_diagrams::fields::is_scalar<FieldOut1>::value;
   constexpr bool check_threshold =
      !is_off_shell_decay_allowed<FieldIn, FieldOut1, FieldOut2>();

   const double m_in = context.template physical_mass<FieldIn>(index_in);

   for (int g1 = FieldOut1::numberOfGoldstones;
        g1 < FieldOut1::numberOfGenerations; ++g1) {
      // a decay of a particle into itself (same field and generation)
      if (detail::is_decaying_particle<FieldIn, FieldOut1>(index_in, g1)) {
         continue;
      }
      const auto index_out1 = generation_indices<FieldOut1>(g1);
      const int g2_start =
         identical_final_states ? g1 : FieldOut2::numberOfGoldstones;

      for (int g2 = g2_start; g2 < FieldOut2::numberOfGenerations; ++g2) {
         if (detail::is_decaying_particle<FieldIn, FieldOut2>(index_in, g2)) {
            continue;
         }
         if constexpr (vector_to_identical_scalars) {
            if (g2 == g1) {
               continue;
            }
         }
         const auto index_out2 = generation_indices<FieldOut2>(g2);

         if constexpr (check_threshold) {
            if (m_in <=
                final_state_mass<FieldOut1>(context, mz_pole, index_out1) +
                   final_state_mass<FieldOut2>(context, mz_pole, index_out2)) {
               continue;
            }
         }

         decays.set_decay(
            decays_calculator
               .template get_partial_width<FieldIn, FieldOut1, FieldOut2>(
                  context, index_in, index_out1, index_out2),
            {FieldOut1::pdgids[g1], FieldOut2::pdgids[g2]},
            create_process_string<FieldIn, FieldOut1, FieldOut2>(
               index_in, index_out1, index_out2));
      }
   }
}

} // namespace flexiblesusy

#endif
