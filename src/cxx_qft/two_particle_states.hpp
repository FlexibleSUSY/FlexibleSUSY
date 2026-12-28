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

#ifndef CXX_QFT_TWO_PARTICLE_STATES_H
#define CXX_QFT_TWO_PARTICLE_STATES_H

#include <Eigen/Core>

#include <complex>
#include <type_traits>

/**
 * @file two_particle_states.hpp
 * @brief Two-particle states of pairs of fields and their numbering in
 * a 2 -> 2 scattering matrix.
 */

namespace flexiblesusy::cxx_diagrams
{

/**
 * Two-particle states of a pair of fields.
 *
 * For identical fields |i j> and |j i> are the same state, so only the
 * states with i <= j are counted.  Counting both would give the
 * symmetric state a coupling that is too large by sqrt(2) relative to
 * |i i>, and wrong eigenvalues.  (The normalization 1/sqrt(2) of |i i>
 * is part of the amplitude.)
 */
template <class Field1, class Field2>
struct Field_pair {
   static constexpr int n1 = Field1::numberOfGenerations;
   static constexpr int n2 = Field2::numberOfGenerations;
   static constexpr bool identical = std::is_same_v<Field1, Field2>;
   /// number of states
   static constexpr int size = identical ? n1 * (n1 + 1) / 2 : n1 * n2;

   /// index of the state |i j> (i <= j for identical fields)
   static constexpr int index(int i, int j)
   {
      return identical ? i * (2 * n1 - 1 - i) / 2 + j : i + j * n1;
   }

   /// calls f(i, j) for each state
   template <class F>
   static constexpr void for_each_state(const F& f)
   {
      for (int i = 0; i < n1; ++i) {
         for (int j = identical ? i : 0; j < n2; ++j) {
            f(i, j);
         }
      }
   }
};

/// basis of a scattering matrix: the states of all pairs, one pair after
/// the other
template <class... Pairs>
struct Two_particle_states {
   /// number of states
   static constexpr int size = (Pairs::size + ... + 0);

   /// index of the first state of a pair
   template <class Pair>
   static constexpr int offset()
   {
      static_assert((static_cast<int>(std::is_same_v<Pair, Pairs>) + ... + 0) ==
                       1,
                    "the pair must be in the list exactly once");
      int result = 0;
      bool found = false;
      const auto visit = [&result, &found](bool is_pair, int pair_size) {
         found = found || is_pair;
         if (!found) {
            result += pair_size;
         }
      };
      (visit(std::is_same_v<Pair, Pairs>, Pairs::size), ...);
      return result;
   }
};

/**
 * Sets the elements In -> Out of a hermitian scattering matrix, and Out
 * -> In as their complex conjugates.
 *
 * @tparam States basis of the matrix (Two_particle_states)
 * @tparam In pair of incoming fields (row)
 * @tparam Out pair of outgoing fields (column)
 * @param matrix scattering matrix
 * @param amplitude amplitude(in1, in2, out1, out2) for the generations
 * of the fields
 */
template <class States, class In, class Out, class Amplitude>
void set_scattering_block(Eigen::MatrixXcd& matrix, const Amplitude& amplitude)
{
   constexpr int row_offset = States::template offset<In>();
   constexpr int col_offset = States::template offset<Out>();

   In::for_each_state([&](int in1, int in2) {
      const int row = row_offset + In::index(in1, in2);

      Out::for_each_state([&](int out1, int out2) {
         const int col = col_offset + Out::index(out1, out2);

         // elements below the diagonal of a block In -> In follow from
         // those above
         if (std::is_same_v<In, Out> && col < row) {
            return;
         }

         const std::complex<double> element = amplitude(in1, in2, out1, out2);
         matrix(row, col) = element;
         if (row != col) {
            matrix(col, row) = std::conj(element);
         }
      });
   });
}

} // namespace flexiblesusy::cxx_diagrams

#endif
