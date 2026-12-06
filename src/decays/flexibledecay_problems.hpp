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

#ifndef FLEXIBLEDECAY_PROBLEMS_H
#define FLEXIBLEDECAY_PROBLEMS_H

#include <mutex>
#include <string>
#include <vector>

namespace flexiblesusy {

/**
 * Errors and warnings of the decay calculation, written to DCINFO.
 *
 * An error that interrupted the decay calculation (add_fatal_error)
 * leaves the decay table incomplete, so it is a problem that
 * suppresses the decay output unless force output is set.  Other
 * errors (add_error), e.g. a channel set to zero because its width
 * isn't finite, are reported without suppressing the output.
 *
 * The decays of the particles can be calculated in parallel threads, so
 * the functions that add problems are guarded by a mutex.
 */
class FlexibleDecay_problems {
public:
   void clear()
   {
      const std::lock_guard<std::mutex> lock(mutex.m);
      warning_strings.clear();
      error_strings.clear();
      incomplete = false;
   }
   /// true if an error interrupted the decay calculation
   bool have_problem() const { return incomplete; }
   bool have_error() const { return !error_strings.empty(); }
   bool have_warning() const { return !warning_strings.empty(); }
   std::vector<std::string> get_problem_strings() const {
      return error_strings;
   }
   std::vector<std::string> get_warning_strings() const {
      return warning_strings;
   }
   /// problems of a decay calculation skipped for lack of a loop library
   static FlexibleDecay_problems no_loop_library()
   {
      FlexibleDecay_problems problems;
      problems.add_warning(
         "decays not calculated: they need Collier or LoopTools "
         "(FlexibleSUSY[31] = 1 or 2)");
      return problems;
   }
   void add_warning(std::string const& warning)
   {
      const std::lock_guard<std::mutex> lock(mutex.m);
      warning_strings.push_back(warning);
   }
   void add_error(std::string const& error)
   {
      const std::lock_guard<std::mutex> lock(mutex.m);
      error_strings.push_back(error);
   }
   /// adds an error that interrupted the decay calculation
   void add_fatal_error(std::string const& error)
   {
      const std::lock_guard<std::mutex> lock(mutex.m);
      error_strings.push_back(error);
      incomplete = true;
   }

private:
   /// a mutex that a copy doesn't share, so that the class stays copyable
   struct Copyable_mutex {
      std::mutex m;
      Copyable_mutex() = default;
      Copyable_mutex(const Copyable_mutex&) noexcept {}
      Copyable_mutex(Copyable_mutex&&) noexcept {}
      Copyable_mutex& operator=(const Copyable_mutex&) noexcept
      {
         return *this;
      }
      Copyable_mutex& operator=(Copyable_mutex&&) noexcept { return *this; }
      ~Copyable_mutex() = default;
   };

   Copyable_mutex mutex{};
   std::vector<std::string> warning_strings {};
   std::vector<std::string> error_strings {};
   bool incomplete{false};
};

} // namespace flexiblesusy

#endif
