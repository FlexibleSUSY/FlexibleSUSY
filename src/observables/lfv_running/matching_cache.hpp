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
 * @file matching_cache.hpp
 * @brief Matching of the lepton-flavour-violating observables of one
 *        model point, shared between them.
 *
 * BrLToLGamma, BrLTo3L and LToLConversion run the dipoles, the
 * four-lepton and the semileptonic coefficients together, so each of them
 * needs the matching of the others.  A Matching_cache, created once per
 * point and passed to all of them, computes each matching only once.
 */

#ifndef LFV_RUNNING_MATCHING_CACHE_H
#define LFV_RUNNING_MATCHING_CACHE_H

#include "observables/lfv_running/lepton_basis.hpp"

#include <type_traits>
#include <vector>

namespace flexiblesusy::lfv_running
{

/// coefficients of LToLConversion at the scale of the model
struct Conversion_matching {
   Leptonic_matching dipoles{};          ///< dipoles only
   Semileptonic_matching semileptonic{}; ///< u, c, d, s, b
};

/**
 * Matching results of one model point (one model at one scale).  A result
 * is identified by the function that computes it (a distinct address
 * for each, see shared()) and the generations of the incoming and
 * outgoing lepton.  A cache must only be used with the model it was
 * created for.
 */
class Matching_cache
{
public:
   /**
    * Returns the result of compute() for the key (id, in, out), computing
    * it only the first time.
    */
   template <class T, class F>
   T get(const void* id, int in, int out, const F& compute)
   {
      auto& entries = storage<T>();
      for (const auto& e : entries) {
         if (e.id == id && e.in == in && e.out == out) {
            return e.value;
         }
      }
      entries.push_back({.id = id, .in = in, .out = out, .value = compute()});
      return entries.back().value;
   }

private:
   template <class T>
   struct Entry {
      const void* id;
      int in;
      int out;
      T value;
   };

   std::vector<Entry<Leptonic_matching>> leptonic;
   std::vector<Entry<Conversion_matching>> conversion;

   template <class T>
   std::vector<Entry<T>>& storage()
   {
      if constexpr (std::is_same_v<T, Leptonic_matching>) {
         return leptonic;
      } else {
         static_assert(std::is_same_v<T, Conversion_matching>,
                       "Matching_cache stores only Leptonic_matching and "
                       "Conversion_matching");
         return conversion;
      }
   }
};

/**
 * Returns compute(), taken from the cache if one is given (nullptr: no
 * sharing).  id identifies the computation: the address of a static
 * object of the function that computes it, which is distinct for each
 * template instantiation.
 */
template <class F>
auto shared(Matching_cache* cache, const void* id, int in, int out,
            const F& compute)
{
   using T = std::invoke_result_t<const F&>;
   if (cache == nullptr) {
      return compute();
   }
   return cache->get<T>(id, in, out, compute);
}

} // namespace flexiblesusy::lfv_running

#endif
