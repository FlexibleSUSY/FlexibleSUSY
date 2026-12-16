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
#define BOOST_TEST_MODULE test_slha_format

#include <boost/test/unit_test.hpp>

#include "slha_format.hpp"

#include <algorithm>
#include <array>
#include <limits>
#include <string>

using namespace flexiblesusy;

namespace
{

long count_newlines(const std::string& s)
{
   return std::count(s.begin(), s.end(), '\n');
}

} // anonymous namespace

/// A SPINFO/DCINFO message is written in full, on one line, in the format
/// (1x,I5,3x,A) of the SLHA, also when it is longer than 200 characters.
BOOST_AUTO_TEST_CASE(test_long_spinfo_message)
{
   const std::string message(300, 'x');
   const std::string line = FORMAT_SPINFO(3, message);

   BOOST_CHECK_EQUAL(line, "     3   " + message + "\n");
   BOOST_CHECK_EQUAL(count_newlines(line), 1);
}

/// Line breaks in a message would start a new, malformed entry.
BOOST_AUTO_TEST_CASE(test_spinfo_message_on_one_line)
{
   BOOST_CHECK_EQUAL(FORMAT_SPINFO(4, "first\nsecond\tthird\r"),
                     "     4   first second third \n");
   BOOST_CHECK_EQUAL(FORMAT_OBSINFO(1, 2, std::string("a\nb")),
                     "     1     2   a b\n");
   BOOST_CHECK_EQUAL(FORMAT_SPINFO(1, "FlexibleSUSY"),
                     "     1   FlexibleSUSY\n");
}

/// Long comments of number and decay lines are kept, with the newline.
BOOST_AUTO_TEST_CASE(test_long_comments)
{
   const std::string name(250, 'n');

   const std::string mass = FORMAT_MASS(1000022, 100., name);
   BOOST_CHECK_EQUAL(mass, "   1000022     1.00000000E+02   # " + name + "\n");

   const std::string element = FORMAT_ELEMENT(1, 0.5, name);
   BOOST_CHECK_EQUAL(element, "     1     5.00000000E-01   # " + name + "\n");

   const std::array<int, 3> pids{1000022, 11, -11};
   const std::string decay = format_decay(0.25, pids, name);
   BOOST_CHECK_EQUAL(
      decay, "     2.50000000E-01   3     1000022        11       -11  # " +
                name + "\n");
}

/// The scale has no comment and no newline.
BOOST_AUTO_TEST_CASE(test_scale)
{
   BOOST_CHECK_EQUAL(FORMAT_SCALE(91.1876), "9.11876000E+01");
}

BOOST_AUTO_TEST_CASE(test_wilson_coefficient_not_calculated)
{
   const std::string line =
      FORMAT_WILSON_COEFFICIENTS("03051313", "4133", 0, 0, 1, 1.5, "C9");
   BOOST_CHECK_EQUAL(line,
                     " 03051313     4133   00   1     1.50000000E+00   # C9\n");

   // a coefficient that wasn't calculated is left out
   BOOST_CHECK(
      FORMAT_WILSON_COEFFICIENTS("03051313", "4133", 0, 0, 1,
                                 std::numeric_limits<double>::quiet_NaN(), "C9")
         .empty());
}
