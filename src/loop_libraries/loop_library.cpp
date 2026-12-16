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

#include <cstdlib>
#include <limits>
#include <memory>

#include "config.h"
#include "logger.hpp"
#include "loop_library.hpp"
#include "loop_library_interface.hpp"

#include <atomic>
#include <mutex>
#include <set>
#include <string>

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
std::unique_ptr<looplibrary::Loop_library_interface> Loop_library::lib_;
std::mutex Loop_library::mutex_;

void Loop_library::set_default()
{
   Loop_library::lib_ = std::make_unique<looplibrary::Softsusy>();
   Loop_library::type_ = Loop_library::Library::Softsusy;
   VERBOSE_MSG("Enabling softsusy.");
}

/**
 * Sets the loop library, if it is not set yet.  Only the first call
 * takes effect.  Can be called from several threads at once.
 *
 * @param new_type 0 (softsusy), 1 (COLLIER), 2 (LoopTools), 3 (fflite),
 * -1 (from the environment variable FLEXIBLESUSY_LOOP_LIBRARY)
 */
void Loop_library::set(int new_type)
{
   const std::scoped_lock lock(mutex_);
   set_unlocked(new_type);
}

namespace
{

const char* library_name(Loop_library::Library type)
{
   switch (type) {
   case Loop_library::Library::Softsusy:
      return "0 (softsusy)";
   case Loop_library::Library::Collier:
      return "1 (COLLIER)";
   case Loop_library::Library::Looptools:
      return "2 (LoopTools)";
   case Loop_library::Library::Fflite:
      return "3 (fflite)";
   default:
      break;
   }
   return "undefined";
}

Loop_library::Library to_library(int type)
{
   switch (type) {
   case 0:
      return Loop_library::Library::Softsusy;
   case 1:
      return Loop_library::Library::Collier;
   case 2:
      return Loop_library::Library::Looptools;
   case 3:
      return Loop_library::Library::Fflite;
   default:
      break;
   }
   return Loop_library::Library::Undefined;
}

/**
 * Warns, once per requested value, that a loop library other than the
 * one in use was requested.  The loop library can be set only once per
 * process, so the request is ignored.  mutex_ must be locked.
 */
void warn_if_other_library_requested(int requested,
                                     Loop_library::Library active)
{
   static std::set<int> warned;

   if (requested == -1 || to_library(requested) == active ||
       warned.contains(requested)) {
      return;
   }

   warned.insert(requested);

   const std::string requested_str = requested >= 0
                                        ? std::to_string(requested)
                                        : std::string("(invalid value)");

   WARNING("Warning: loop library "
           << requested_str
           << " requested (FlexibleSUSY[31] or FLEXIBLESUSY_LOOP_LIBRARY), "
              "but the loop library "
           << library_name(active)
           << " is already in use.  The loop library can be set only once "
              "per process, so the request is ignored.");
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

/// sets the loop library if it is not set yet; mutex_ must be locked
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
   }

   if (Loop_library::type_ != Loop_library::Library::Undefined) {
      warn_if_other_library_requested(new_type, Loop_library::type_);
      return;
   }

   if (flag) {
      VERBOSE_MSG("Setting looplibrary using environment variable "
                  << "FLEXIBLESUSY_LOOP_LIBRARY=" << new_type);
   }

   switch (new_type) {
   case 0:
      Loop_library::set_default();
      break;
#ifdef ENABLE_COLLIER
   case 1:
      Loop_library::lib_ = std::make_unique<looplibrary::Collier>();
      Loop_library::type_ = Loop_library::Library::Collier;
      VERBOSE_MSG("Enabling COLLIER.");
      break;
#endif // ENABLE_COLLIER
#ifdef ENABLE_LOOPTOOLS
   case 2:
      Loop_library::lib_ = std::make_unique<looplibrary::Looptools>();
      Loop_library::type_ = Loop_library::Library::Looptools;
      VERBOSE_MSG("Enabling LoopTools.");
      break;
#endif // ENABLE_LOOPTOOLS
#ifdef ENABLE_FFLITE
   case 3:
      Loop_library::lib_ = std::make_unique<looplibrary::Fflite>();
      Loop_library::type_ = Loop_library::Library::Fflite;
      VERBOSE_MSG("Enabling FFlite.");
      break;
#endif // ENABLE_FFLITE
   default:
      ERROR("Warning: Check FlexibleSUSY[31] or FLEXIBLESUSY_LOOP_LIBRARY:\n"
            "Currently configured values are 0 (=softsusy)" COLLIER_INFO
               LOOPTOOLS_INFO FFLITE_INFO ".\n"
            "Setting default library.");
      Loop_library::set_default();
      break;
   }
}

Loop_library::Library Loop_library::get_type() { return type_.load(); }

bool Loop_library::has_tensor_coefficients()
{
   get(); // chooses the default library if none was set yet
   const auto type = get_type();
   return type == Library::Collier || type == Library::Looptools;
}

looplibrary::Loop_library_interface& Loop_library::get()
{
   if (Loop_library::type_ == Loop_library::Library::Undefined) {
      const std::scoped_lock lock(mutex_);
      if (Loop_library::type_ == Loop_library::Library::Undefined) {
         ERROR("Loop library should be initialized before first usage.\n"
               "Setting the library according to the FLEXIBLESUSY_LOOP_LIBRARY "
               "env variable.");
         Loop_library::set_unlocked(-1);
      }
   }
   return *Loop_library::lib_;
}

} // namespace flexiblesusy
