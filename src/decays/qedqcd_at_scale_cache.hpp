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

#ifndef DECAYS_QEDQCD_AT_SCALE_CACHE_H
#define DECAYS_QEDQCD_AT_SCALE_CACHE_H

#include "lowe.h"

#include <map>
#include <memory>
#include <mutex>
#include <utility>

namespace flexiblesusy
{

/**
 * @class Qedqcd_at_scale_cache
 * @brief QedQcd run to given scales, each scale run to only once
 *
 * The decays of a particle into quarks and gluons all need the SM
 * parameters (alpha_s, running quark masses) at the same scale, the
 * mass of the decaying particle.  The cache runs a copy of the given
 * QedQcd to each scale once and returns it for all later requests of
 * that scale.  It is thread-safe, as the decays of different particles
 * may be calculated in parallel.  The returned references stay valid
 * until clear() is called.
 */
class Qedqcd_at_scale_cache
{
public:
   Qedqcd_at_scale_cache() = default;
   Qedqcd_at_scale_cache(const Qedqcd_at_scale_cache& other)
      : cache(other.copy())
   {
   }
   Qedqcd_at_scale_cache(Qedqcd_at_scale_cache&& other) noexcept
      : cache(std::move(other.cache))
   {
   }
   ~Qedqcd_at_scale_cache() = default;
   Qedqcd_at_scale_cache& operator=(const Qedqcd_at_scale_cache& other)
   {
      if (this != &other) {
         auto other_cache = other.copy();
         const std::scoped_lock lock(mutex);
         cache = std::move(other_cache);
      }
      return *this;
   }
   Qedqcd_at_scale_cache& operator=(Qedqcd_at_scale_cache&& other) noexcept
   {
      const std::scoped_lock lock(mutex);
      cache = std::move(other.cache);
      return *this;
   }

   /// returns qedqcd run to the given scale (run once per scale)
   const softsusy::QedQcd& get(const softsusy::QedQcd& qedqcd, double scale)
   {
      {
         const std::scoped_lock lock(mutex);
         const auto it = cache.find(scale);
         if (it != cache.end()) {
            return *it->second;
         }
      }
      // run outside the lock; if another thread inserts the same
      // scale meanwhile, its (identical) result is kept
      auto qedqcd_at_scale = std::make_shared<softsusy::QedQcd>(qedqcd);
      qedqcd_at_scale->to(scale);
      const std::scoped_lock lock(mutex);
      return *cache.emplace(scale, std::move(qedqcd_at_scale)).first->second;
   }

   /// removes all scales (to be called when the QedQcd input changes)
   void clear()
   {
      const std::scoped_lock lock(mutex);
      cache.clear();
   }

private:
   using Cache = std::map<double, std::shared_ptr<const softsusy::QedQcd>>;
   Cache cache{};
   mutable std::mutex mutex{};

   Cache copy() const
   {
      const std::scoped_lock lock(mutex);
      return cache;
   }
};

} // namespace flexiblesusy

#endif
