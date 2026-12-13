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
#define BOOST_TEST_MODULE test_index_table

#include <boost/test/unit_test.hpp>

#include "index_table.hpp"

#include <complex>
#include <type_traits>

using namespace flexiblesusy;

BOOST_AUTO_TEST_CASE(test_rank_1)
{
   int calls = 0;
   const auto t = make_index_table<0, 3>([&](int i) {
      calls++;
      return 2.0 * i;
   });

   static_assert(std::is_same_v<std::remove_cvref_t<decltype(t(0))>, double>);
   BOOST_CHECK_EQUAL(calls, 4);

   for (int i = 0; i <= 3; i++) {
      BOOST_CHECK_EQUAL(t(i), 2.0 * i);
   }
}

BOOST_AUTO_TEST_CASE(test_rank_2_lower_bound)
{
   int calls = 0;
   const auto t = make_index_table<1, 2, 0, 3>([&](int i, int j) {
      calls++;
      return std::complex<double>(i, j);
   });

   static_assert(std::is_same_v<std::remove_cvref_t<decltype(t(1, 0))>,
                                std::complex<double>>);
   BOOST_CHECK_EQUAL(calls, 8);

   for (int i = 1; i <= 2; i++) {
      for (int j = 0; j <= 3; j++) {
         BOOST_CHECK_EQUAL(t(i, j), std::complex<double>(i, j));
      }
   }
}

BOOST_AUTO_TEST_CASE(test_rank_3)
{
   int calls = 0;
   const auto t = make_index_table<0, 1, 2, 4, 0, 0>([&](int i, int j, int k) {
      calls++;
      return 100 * i + 10 * j + k;
   });

   BOOST_CHECK_EQUAL(calls, 6);

   for (int i = 0; i <= 1; i++) {
      for (int j = 2; j <= 4; j++) {
         BOOST_CHECK_EQUAL(t(i, j, 0), 100 * i + 10 * j);
      }
   }
}
