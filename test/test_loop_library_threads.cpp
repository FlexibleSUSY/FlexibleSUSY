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

#include "config.h"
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

// One thread switches the loop library while others use it, as when a
// program chooses another library between calculations while threads
// of an earlier one still hold references to the previous library.
// Each thread must get a valid library: libraries are never destroyed.
BOOST_AUTO_TEST_CASE(test_switch_while_in_use)
{
   Loop_library::set(0);
   auto& softsusy = Loop_library::get();
   const auto reference = softsusy.B0(0., 100., 200., 300.);

   const unsigned number_of_threads = 8;
   const int number_of_switches = 2000;
   std::atomic<bool> stop{false};
   std::atomic<int> errors{0};
   std::vector<std::thread> threads;
   threads.reserve(number_of_threads);

   for (unsigned i = 0; i < number_of_threads; i++) {
      threads.emplace_back([&] {
         while (!stop.load()) {
            auto& lib = Loop_library::get();
            if (Loop_library::get_type() == Loop_library::Library::Undefined) {
               errors++;
            }
            // compute only with softsusy: the Fortran libraries aren't
            // meant to be called from several threads at once
            if (&lib == &softsusy &&
                lib.B0(0., 100., 200., 300.) != reference) {
               errors++;
            }
         }
      });
   }

   for (int i = 0; i < number_of_switches; i++) {
#ifdef ENABLE_COLLIER
      Loop_library::set(i % 2 == 0 ? 1 : 0);
#elif defined(ENABLE_LOOPTOOLS)
      Loop_library::set(i % 2 == 0 ? 2 : 0);
#else
      Loop_library::set(0);
#endif
   }

   stop.store(true);

   for (auto& t : threads) {
      t.join();
   }

   BOOST_CHECK_EQUAL(errors.load(), 0);
   Loop_library::set(0);
   BOOST_CHECK_EQUAL(&Loop_library::get(), &softsusy);
}
