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

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_loop_library_change_warning

#include <boost/test/unit_test.hpp>

#include "config.h"
#include "loop_libraries/loop_library.hpp"

#include <cstdlib>
#include <functional>
#include <iostream>
#include <sstream>
#include <string>

using namespace flexiblesusy;

namespace
{

/// returns what f writes to std::cerr
std::string capture_cerr(const std::function<void()>& f)
{
   std::ostringstream captured;
   auto* const old_buf = std::cerr.rdbuf(captured.rdbuf());
   f();
   std::cerr.rdbuf(old_buf);
   return captured.str();
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_warning_when_other_library_requested)
{
   unsetenv("FLEXIBLESUSY_LOOP_LIBRARY");

   Loop_library::set(0);
   BOOST_REQUIRE(Loop_library::get_type() == Loop_library::Library::Softsusy);

   // same library or no request: no warning
   BOOST_CHECK(capture_cerr([] { Loop_library::set(0); }).empty());
   BOOST_CHECK(capture_cerr([] { Loop_library::set(-1); }).empty());

   const auto warning = capture_cerr([] { Loop_library::set(2); });
   BOOST_CHECK(Loop_library::get_type() == Loop_library::Library::Softsusy);

#ifndef ENABLE_SILENT
   BOOST_TEST_MESSAGE("warning: " << warning);
   BOOST_CHECK(warning.find("loop library 2 requested") != std::string::npos);
   BOOST_CHECK(warning.find("0 (softsusy) is already in use") !=
               std::string::npos);
#endif

   // only one warning per requested library
   BOOST_CHECK(capture_cerr([] { Loop_library::set(2); }).empty());

   // a request through the environment variable is checked as well
   setenv("FLEXIBLESUSY_LOOP_LIBRARY", "1", 1);
   const auto warning_env = capture_cerr([] { Loop_library::set(-1); });
   unsetenv("FLEXIBLESUSY_LOOP_LIBRARY");
   BOOST_CHECK(Loop_library::get_type() == Loop_library::Library::Softsusy);

#ifndef ENABLE_SILENT
   BOOST_CHECK(warning_env.find("loop library 1 requested") !=
               std::string::npos);
#endif

   // a value that isn't an integer isn't read as 0 (softsusy)
   setenv("FLEXIBLESUSY_LOOP_LIBRARY", "collier", 1);
   const auto warning_invalid = capture_cerr([] { Loop_library::set(-1); });
   unsetenv("FLEXIBLESUSY_LOOP_LIBRARY");
   BOOST_CHECK(Loop_library::get_type() == Loop_library::Library::Softsusy);

#ifndef ENABLE_SILENT
   BOOST_CHECK(warning_invalid.find("loop library (invalid value) requested") !=
               std::string::npos);
#endif
}
