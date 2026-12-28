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

// Errors reported by COLLIER through its error flag are passed on as a
// warning, once per error flag.

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_loop_library_collier_errors

#include <boost/test/unit_test.hpp>

#include "config.h"
#include "loop_libraries/loop_library.hpp"
#include "loop_libraries/loop_library_interface.hpp"

#include <complex>
#include <functional>
#include <iostream>
#include <sstream>
#include <string>

using namespace flexiblesusy;

namespace
{

std::string capture_cerr(const std::function<void()>& f)
{
   std::ostringstream captured;
   auto* const old_buf = std::cerr.rdbuf(captured.rdbuf());
   f();
   std::cerr.rdbuf(old_buf);
   return captured.str();
}

/// complex mass: for real masses D at zero momenta is calculated in closed
/// form, without COLLIER
constexpr std::complex<double> complex_mass2{2., -0.5};

/// D(0,...,0; 0,0,0,m^2), which COLLIER 1.2 doesn't support (error flag -6)
std::complex<double> unsupported_D0()
{
   return Loop_library::get().D0(0., 0., 0., 0., 0., 0., 0., 0., 0.,
                                 complex_mass2, 1.);
}

/// tensor coefficients of the same integral
void unsupported_D(looplibrary::Dcoeff_t& d)
{
   Loop_library::get().D(d, 0., 0., 0., 0., 0., 0., 0., 0., 0., complex_mass2,
                         1.);
}

std::complex<double> regular_C0()
{
   return Loop_library::get().C0(1., 2., 3., 4., 5., 6., 10.);
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_collier_error_reported_once)
{
   Loop_library::set(1);
   BOOST_REQUIRE(Loop_library::get_type() == Loop_library::Library::Collier);

   // no warning without an error
   BOOST_CHECK(capture_cerr([] { regular_C0(); }).empty());

   looplibrary::Dcoeff_t d{};
   const auto warning = capture_cerr([&d] { unsupported_D(d); });
   BOOST_TEST_MESSAGE("warning: " << warning);

#ifndef ENABLE_SILENT
   BOOST_CHECK(warning.find("COLLIER error -6") != std::string::npos);
   BOOST_CHECK(warning.find("D(0, 0, 0, 0, 0, 0, 0, 0, 0, 2-0.5i)") !=
               std::string::npos);
#endif

   // the error flag is reset: a following regular call is quiet
   BOOST_CHECK(capture_cerr([] { regular_C0(); }).empty());

   // the same error is reported only once, also by the scalar functions
   std::complex<double> d0{1., 1.};
   BOOST_CHECK(capture_cerr([&d0] { d0 = unsupported_D0(); }).empty());
   BOOST_TEST_MESSAGE("D0 = " << d0);
}
