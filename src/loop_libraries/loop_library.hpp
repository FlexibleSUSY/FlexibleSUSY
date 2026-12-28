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
#include <array>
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

private:
   /// type of the current library; stored after current_, so that a
   /// thread that reads a type other than Undefined finds current_ set
   static std::atomic<Library> type_;
   /// the current library, one of libs_
   static std::atomic<looplibrary::Loop_library_interface*> current_;
   /// one object per library (Softsusy, Collier, Looptools, Fflite),
   /// created when it is chosen for the first time and never destroyed
   /// before the end of the process, so that references returned by
   /// get() stay valid when another library is chosen
   static std::array<std::unique_ptr<looplibrary::Loop_library_interface>, 4>
      libs_;
   static std::mutex mutex_; ///< serializes the choice of the library
   static void set_unlocked(int);
   static void use(Library);

   Loop_library() {}
   Loop_library(Loop_library const&);
   void operator=(Loop_library const&);
};

} // namespace flexiblesusy

#endif // LOOP_LIBRARY_H
