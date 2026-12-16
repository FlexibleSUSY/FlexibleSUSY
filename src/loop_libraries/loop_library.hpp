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

#ifndef LOOP_LIBRARY_H
#define LOOP_LIBRARY_H

#include "loop_library_interface.hpp"
#include <atomic>
#include <memory>
#include <mutex>

namespace flexiblesusy
{

class Loop_library
{
public:
   enum class Library { Undefined, Softsusy, Collier, Looptools, Fflite };
   static void set(int);
   static Library get_type();
   static looplibrary::Loop_library_interface& get();
   /// true if the library calculates all Passarino-Veltman
   /// coefficients (C_i, C_ij, D_i, D_ij); softsusy and fflite have
   /// only some of them and return NaN for the others
   static bool has_tensor_coefficients();

private:
   /// type of the library; set after lib_, so that a thread that
   /// reads a type other than Undefined finds lib_ initialized
   static std::atomic<Library> type_;
   static std::unique_ptr<looplibrary::Loop_library_interface> lib_;
   static std::mutex mutex_; ///< serializes the initialization
   static void set_default();
   static void set_unlocked(int);

   Loop_library() {}
   Loop_library(Loop_library const&);
   void operator=(Loop_library const&);
};

} // namespace flexiblesusy

#endif // LOOP_LIBRARY_H
