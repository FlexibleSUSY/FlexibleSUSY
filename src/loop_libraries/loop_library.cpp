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

#include <cstddef>
#include <cstdlib>
#include <limits>
#include <memory>

#include "config.h"
#include "logger.hpp"
#include "loop_library.hpp"
#include "loop_library_interface.hpp"

#include <array>
#include <atomic>
#include <mutex>

#include "library_softsusy.hpp"

#ifdef ENABLE_COLLIER
#include "library_collier.hpp"
#define COLLIER_INFO ", 1 (=COLLIER)"
#else
#define COLLIER_INFO
#endif // ENABLE_COLLIER

#ifdef ENABLE_LOOPTOOLS
#include "library_looptools.hpp"
#define LOOPTOOLS_INFO ", 2 (=LoopTools)"
#else
#define LOOPTOOLS_INFO
#endif // ENABLE_LOOPTOOLS

#ifdef ENABLE_FFLITE
#include "library_fflite.hpp"
#define FFLITE_INFO ", 3 (=fflite)"
#else
#define FFLITE_INFO
#endif // ENABLE_FFLITE

#define STRINGIFY(X) #X
#define TOSTR(MACROS) STRINGIFY(MACROS)

namespace flexiblesusy
{

std::atomic<Loop_library::Library> Loop_library::type_{
   Loop_library::Library::Undefined};
std::atomic<looplibrary::Loop_library_interface*> Loop_library::current_{
   nullptr};
std::array<std::unique_ptr<looplibrary::Loop_library_interface>, 4>
   Loop_library::libs_;
std::mutex Loop_library::mutex_;

namespace
{

/// creates the library of the given type
std::unique_ptr<looplibrary::Loop_library_interface>
make_library(Loop_library::Library type)
{
   switch (type) {
#ifdef ENABLE_COLLIER
   case Loop_library::Library::Collier:
      VERBOSE_MSG("Enabling COLLIER.");
      return std::make_unique<looplibrary::Collier>();
#endif // ENABLE_COLLIER
#ifdef ENABLE_LOOPTOOLS
   case Loop_library::Library::Looptools:
      VERBOSE_MSG("Enabling LoopTools.");
      return std::make_unique<looplibrary::Looptools>();
#endif // ENABLE_LOOPTOOLS
#ifdef ENABLE_FFLITE
   case Loop_library::Library::Fflite:
      VERBOSE_MSG("Enabling FFlite.");
      return std::make_unique<looplibrary::Fflite>();
#endif // ENABLE_FFLITE
   default:
      break;
   }
   VERBOSE_MSG("Enabling softsusy.");
   return std::make_unique<looplibrary::Softsusy>();
}

/**
 * The library of a value of FlexibleSUSY[31], or Undefined if the
 * value is invalid or the library wasn't configured.
 */
Loop_library::Library to_library(int type)
{
   switch (type) {
   case 0:
      return Loop_library::Library::Softsusy;
#ifdef ENABLE_COLLIER
   case 1:
      return Loop_library::Library::Collier;
#endif // ENABLE_COLLIER
#ifdef ENABLE_LOOPTOOLS
   case 2:
      return Loop_library::Library::Looptools;
#endif // ENABLE_LOOPTOOLS
#ifdef ENABLE_FFLITE
   case 3:
      return Loop_library::Library::Fflite;
#endif // ENABLE_FFLITE
   default:
      break;
   }
   return Loop_library::Library::Undefined;
}

/**
 * Parses the value of FLEXIBLESUSY_LOOP_LIBRARY.  Returns -2 (an
 * invalid loop library) if it isn't an integer, e.g. "collier", which
 * std::atoi would have turned into 0 (softsusy) silently.
 */
int parse_loop_library(const char* str)
{
   char* end = nullptr;
   const long value = std::strtol(str, &end, 10);

   if (end == str || *end != '\0' || value < -1 ||
       value > std::numeric_limits<int>::max()) {
      return -2;
   }

   return static_cast<int>(value);
}

} // anonymous namespace

/**
 * Chooses the loop library used by all later calculations of the
 * process.  It can be changed at any time; a library is created when
 * it is chosen for the first time and kept until the end of the
 * process, so that references returned by get() stay valid.  Choose
 * the library between calculations: threads of a running calculation
 * (e.g. those of the pole masses) that call get() after the change use
 * the new library.  Can be called from several threads at once.
 *
 * @param new_type 0 (softsusy), 1 (COLLIER), 2 (LoopTools), 3 (fflite),
 * or -1: the library of the environment variable
 * FLEXIBLESUSY_LOOP_LIBRARY if it is set, otherwise the current library
 * (softsusy if none was chosen yet)
 */
void Loop_library::set(int new_type)
{
   const std::scoped_lock lock(mutex_);
   set_unlocked(new_type);
}

/// makes the library of the given type the current one; mutex_ must be locked
void Loop_library::use(Library type)
{
   auto& lib = libs_.at(static_cast<std::size_t>(type) - 1);
   if (!lib) {
      lib = make_library(type);
   }
   // current_ before type_, so that a thread that reads a type other
   // than Undefined finds current_ set
   current_ = lib.get();
   type_ = type;
}

/// sets the loop library; mutex_ must be locked
void Loop_library::set_unlocked(int new_type)
{
   const char* flag =
      new_type == -1 ? std::getenv("FLEXIBLESUSY_LOOP_LIBRARY") : nullptr;

   // an empty variable counts as unset
   if (flag && *flag == '\0') {
      flag = nullptr;
   }

   if (flag) {
      new_type = parse_loop_library(flag);
      VERBOSE_MSG("Setting looplibrary using environment variable "
                  << "FLEXIBLESUSY_LOOP_LIBRARY=" << flag);
   }

   const bool have_library = type_ != Library::Undefined;

   // no request: keep the current library
   if (new_type == -1 && have_library) {
      return;
   }

   const Library type = to_library(new_type);

   if (type == Library::Undefined) {
      ERROR("Warning: Check FlexibleSUSY[31] or FLEXIBLESUSY_LOOP_LIBRARY:\n"
            "Currently configured values are 0 (=softsusy)" COLLIER_INFO
               LOOPTOOLS_INFO FFLITE_INFO ".\n"
            << (have_library ? "Keeping the current library."
                             : "Setting default library."));
      if (!have_library) {
         use(Library::Softsusy);
      }
      return;
   }

   use(type);
}

Loop_library::Library Loop_library::get_type() { return type_.load(); }

looplibrary::Loop_library_interface& Loop_library::get()
{
   if (auto* const lib = current_.load()) {
      return *lib;
   }

   const std::scoped_lock lock(mutex_);
   if (type_ == Library::Undefined) {
      ERROR("Loop library should be initialized before first usage.\n"
            "Setting the library according to the FLEXIBLESUSY_LOOP_LIBRARY "
            "env variable.");
      set_unlocked(-1);
   }
   return *current_.load();
}

} // namespace flexiblesusy
