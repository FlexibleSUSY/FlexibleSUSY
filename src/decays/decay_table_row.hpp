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

#ifndef DECAYS_DECAY_TABLE_ROW_H
#define DECAYS_DECAY_TABLE_ROW_H

#include <string>
#include <type_traits>

#include "cxx_qft/fields.hpp"
#include "error.hpp"
#include "type_list.hpp"

/**
 * @file decay_table_row.hpp
 * @brief Rows of the decay table of a model: the table has one row for
 * each decaying generation of each decaying field (not the Goldstone
 * bosons, nor the SM members of fermion fields with BSM members), in
 * the order of the fields.
 */

namespace flexiblesusy
{

/**
 * First generation of a field that has a row in the decay table.
 *
 * Goldstone bosons don't decay.  In a fermion field that contains SM
 * fermions and BSM states (e.g. the charged leptons and vector-like
 * leptons, see sm_flags), the first 3 members are the SM fermions,
 * which are not decayed; a field of SM fermions only decays all its
 * members.
 */
template <class Field>
constexpr int first_decaying_generation()
{
   if constexpr (Field::particleType ==
                 cxx_diagrams::fields::ParticleType::fermion) {
      int n_sm = 0;
      while (n_sm < Field::numberOfGenerations && Field::sm_flags[n_sm]) {
         ++n_sm;
      }
      if (n_sm < Field::numberOfGenerations) {
         return n_sm;
      }
   }
   return Field::numberOfGoldstones;
}

/// number of rows of the decay table of a field
template <class Field>
constexpr int number_of_decay_table_rows()
{
   return Field::numberOfGenerations - first_decaying_generation<Field>();
}

/// number of rows of the decay table of the given decaying fields
template <class Decay_fields>
constexpr int number_of_decay_table_rows_of()
{
   int rows = 0;
   for_each_type<Decay_fields>([&rows](auto t) {
      using T = typename decltype(t)::type;
      rows += number_of_decay_table_rows<T>();
   });
   return rows;
}

/// first row of a field in the decay table of the given decaying fields
template <class Field, class Decay_fields>
constexpr int first_decay_table_row()
{
   static_assert(type_list_contains_v<Field, Decay_fields>,
                 "the field is not a decaying field of the decay table");

   int row = 0;
   bool found = false;
   for_each_type<Decay_fields>([&row, &found](auto t) {
      using T = typename decltype(t)::type;
      if (std::is_same_v<T, Field>) {
         found = true;
      }
      if (!found) {
         row += number_of_decay_table_rows<T>();
      }
   });
   return row;
}

/**
 * Row of the given generation of a decaying field in the decay table of
 * the given decaying fields.
 *
 * @param indices field indices of the decaying particle
 * @throw OutOfBoundsError if the generation is out of range or doesn't
 * decay (a Goldstone boson or an SM member of a fermion field with BSM
 * members)
 */
template <class Field, class Decay_fields>
int decay_table_row(
   const typename cxx_diagrams::field_indices<Field>::type& indices)
{
   const int generation = Field::numberOfGenerations > 1 ? indices[0] : 0;

   if (generation < first_decaying_generation<Field>() ||
       generation >= Field::numberOfGenerations) {
      throw OutOfBoundsError("invalid particle index " +
                             std::to_string(generation));
   }

   return first_decay_table_row<Field, Decay_fields>() + generation -
          first_decaying_generation<Field>();
}

} // namespace flexiblesusy

#endif
