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
#define BOOST_TEST_MODULE test_loop_library_switch

#include <boost/test/unit_test.hpp>

#include "config.h"
#include "loop_libraries/loop_library.hpp"
#include "loop_libraries/loop_library_interface.hpp"

#include <complex>
#include <stdlib.h> // setenv, unsetenv (POSIX)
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

std::complex<double> b0(looplibrary::Loop_library_interface& lib)
{
   return lib.B0(10., 100., 200., 300.);
}

} // anonymous namespace

// The loop library can be changed at any time; each library is
// created once and kept, so references to it stay valid.
BOOST_AUTO_TEST_CASE(test_switch)
{
   unsetenv("FLEXIBLESUSY_LOOP_LIBRARY");

   Loop_library::set(0);
   BOOST_REQUIRE(Loop_library::get_type() == Loop_library::Library::Softsusy);
   auto& softsusy = Loop_library::get();
   const auto b0_softsusy = b0(softsusy);

   // no request: the current library is kept, without a message
   BOOST_CHECK(capture_cerr([] { Loop_library::set(-1); }).empty());
   BOOST_CHECK(Loop_library::get_type() == Loop_library::Library::Softsusy);

#ifdef ENABLE_COLLIER
   BOOST_CHECK(capture_cerr([] { Loop_library::set(1); }).empty());
   BOOST_CHECK(Loop_library::get_type() == Loop_library::Library::Collier);
   auto& collier = Loop_library::get();
   BOOST_CHECK(&collier != &softsusy);
   BOOST_CHECK_CLOSE(std::real(b0(collier)), std::real(b0_softsusy), 1e-8);

   // the earlier library is still usable
   BOOST_CHECK_EQUAL(b0(softsusy), b0_softsusy);

   // -1 keeps the current library
   Loop_library::set(-1);
   BOOST_CHECK(Loop_library::get_type() == Loop_library::Library::Collier);

   // switching back gives the same object
   Loop_library::set(0);
   BOOST_CHECK(Loop_library::get_type() == Loop_library::Library::Softsusy);
   BOOST_CHECK_EQUAL(&Loop_library::get(), &softsusy);

   // -1 with the environment variable switches to its library
   setenv("FLEXIBLESUSY_LOOP_LIBRARY", "1", 1);
   Loop_library::set(-1);
   unsetenv("FLEXIBLESUSY_LOOP_LIBRARY");
   BOOST_CHECK(Loop_library::get_type() == Loop_library::Library::Collier);
   BOOST_CHECK_EQUAL(&Loop_library::get(), &collier);
   Loop_library::set(0);
#endif

#ifdef ENABLE_LOOPTOOLS
   Loop_library::set(2);
   BOOST_CHECK(Loop_library::get_type() == Loop_library::Library::Looptools);
   BOOST_CHECK_CLOSE(std::real(b0(Loop_library::get())), std::real(b0_softsusy),
                     1e-8);
   Loop_library::set(0);
#endif

   // an invalid request keeps the current library, with an error
   const auto error = capture_cerr([] { Loop_library::set(7); });
   BOOST_CHECK(Loop_library::get_type() == Loop_library::Library::Softsusy);
   BOOST_CHECK_EQUAL(&Loop_library::get(), &softsusy);

   // a value of the environment variable that isn't an integer isn't
   // read as 0 (softsusy)
   setenv("FLEXIBLESUSY_LOOP_LIBRARY", "collier", 1);
   const auto error_env = capture_cerr([] { Loop_library::set(-1); });
   unsetenv("FLEXIBLESUSY_LOOP_LIBRARY");
   BOOST_CHECK(Loop_library::get_type() == Loop_library::Library::Softsusy);

#ifndef ENABLE_SILENT
   BOOST_TEST_MESSAGE("error: " << error);
   BOOST_CHECK(error.find("Keeping the current library") != std::string::npos);
   BOOST_CHECK(error_env.find("Keeping the current library") !=
               std::string::npos);
#endif
}
