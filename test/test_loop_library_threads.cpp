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
#define BOOST_TEST_MODULE test_loop_library_threads

#include <boost/test/unit_test.hpp>

#include "loop_libraries/loop_library.hpp"
#include "loop_libraries/loop_library_interface.hpp"

#include <atomic>
#include <complex>
#include <thread>
#include <vector>

using namespace flexiblesusy;

// Several threads use the loop library at the same time before it was
// set, as the threads of the pole-mass calculation do when a program
// doesn't call Loop_library::set() first.  Each thread must find one
// initialized library; before, each could create its own and destroy
// the one another thread was using (double free, crashes, hangs).
// The race is reliably detected with -fsanitize=thread.
BOOST_AUTO_TEST_CASE(test_concurrent_initialization)
{
   BOOST_REQUIRE(Loop_library::get_type() == Loop_library::Library::Undefined);

   const unsigned number_of_threads = 16;
   std::atomic<bool> start{false};
   std::vector<looplibrary::Loop_library_interface*> libs(number_of_threads,
                                                          nullptr);
   std::vector<std::complex<double>> results(number_of_threads);
   std::vector<std::thread> threads;
   threads.reserve(number_of_threads);

   for (unsigned i = 0; i < number_of_threads; i++) {
      threads.emplace_back([&, i] {
         while (!start.load()) {
            std::this_thread::yield();
         }
         auto& lib = Loop_library::get();
         libs[i] = &lib;
         results[i] = lib.B0(0., 100., 200., 300.);
      });
   }

   start.store(true);

   for (auto& t : threads) {
      t.join();
   }

   BOOST_CHECK(Loop_library::get_type() != Loop_library::Library::Undefined);

   for (unsigned i = 0; i < number_of_threads; i++) {
      BOOST_CHECK_EQUAL(libs[i], &Loop_library::get());
      BOOST_CHECK_EQUAL(results[i], results[0]);
   }
}
