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

#ifndef INDEX_TABLE_H
#define INDEX_TABLE_H

#include <array>
#include <cstddef>
#include <tuple>
#include <type_traits>

namespace flexiblesusy
{

/**
 * @class Index_table
 * @brief values of a function of N integer indices, calculated once
 *
 * The k-th index runs from Lo[k] to Hi[k] (both included).  The
 * bounds are given as the template parameters Lo1, Hi1, Lo2, Hi2,
 * ...  The values are stored when the table is created, and
 * operator() returns them, so that a function that is needed many
 * times with the same indices (a loop function or a vertex in a
 * self-energy matrix) is called only once for each index combination.
 */
template <typename T, int... LoHi>
class Index_table
{
   static_assert(sizeof...(LoHi) % 2 == 0,
                 "bounds must be given in pairs (lo, hi)");

public:
   static constexpr std::size_t rank = sizeof...(LoHi) / 2;

   template <typename F>
   explicit Index_table(const F& f)
   {
      std::array<int, rank> idx{};
      for (std::size_t k = 0; k < rank; k++) {
         idx[k] = lo[k];
      }
      for (std::size_t n = 0; n < size; n++) {
         data[n] = std::apply(f, idx);
         // increment the multi-index, last index fastest
         for (std::size_t k = rank; k > 0; k--) {
            const std::size_t j = k - 1;
            if (++idx[j] <= hi[j]) {
               break;
            }
            idx[j] = lo[j];
         }
      }
   }

   template <typename... Idx>
   const T& operator()(Idx... i) const noexcept
   {
      static_assert(sizeof...(Idx) == rank, "wrong number of indices");
      const std::array<int, rank> idx{static_cast<int>(i)...};
      std::size_t n = 0;
      for (std::size_t k = 0; k < rank; k++) {
         n = n * static_cast<std::size_t>(hi[k] - lo[k] + 1) +
             static_cast<std::size_t>(idx[k] - lo[k]);
      }
      return data[n];
   }

private:
   static constexpr std::array<int, 2 * rank> bounds{LoHi...};

   static constexpr std::array<int, rank> make_bounds(std::size_t offset)
   {
      std::array<int, rank> b{};
      for (std::size_t k = 0; k < rank; k++) {
         b[k] = bounds[2 * k + offset];
      }
      return b;
   }

   static constexpr std::array<int, rank> lo = make_bounds(0);
   static constexpr std::array<int, rank> hi = make_bounds(1);

   static constexpr std::size_t calc_size()
   {
      std::size_t s = 1;
      for (std::size_t k = 0; k < rank; k++) {
         s *= static_cast<std::size_t>(hi[k] - lo[k] + 1);
      }
      return s;
   }

   static constexpr std::size_t size = calc_size();

   std::array<T, size> data{};
};

/**
 * Creates an Index_table with the values f(i1, ..., iN), where the
 * k-th index runs from the k-th pair (lo, hi) of the template
 * parameters LoHi.
 *
 * Example:
 * @code
 * const auto t = make_index_table<0, 2, 1, 3>(
 *    [&](int i, int j) { return B0(p, m(i), m(j)); });
 * t(1, 2); // B0(p, m(1), m(2))
 * @endcode
 */
template <int... LoHi, typename F>
auto make_index_table(const F& f)
{
   using T = std::remove_cvref_t<decltype(std::apply(
      f, std::array<int, sizeof...(LoHi) / 2>{}))>;
   return Index_table<T, LoHi...>(f);
}

} // namespace flexiblesusy

#endif
