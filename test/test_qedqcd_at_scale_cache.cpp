#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_qedqcd_at_scale_cache

#include <boost/test/unit_test.hpp>

#include "decays/qedqcd_at_scale_cache.hpp"
#include "lowe.h"

#include <array>
#include <thread>
#include <vector>

using namespace flexiblesusy;

namespace
{

void check_equal(const softsusy::QedQcd& a, const softsusy::QedQcd& b)
{
   BOOST_CHECK_EQUAL(a.get_scale(), b.get_scale());
   BOOST_CHECK_EQUAL(a.displayAlpha(softsusy::ALPHAS),
                     b.displayAlpha(softsusy::ALPHAS));
   BOOST_CHECK_EQUAL(a.displayAlpha(softsusy::ALPHA),
                     b.displayAlpha(softsusy::ALPHA));
   for (int i = 0; i < 3; ++i) {
      BOOST_CHECK_EQUAL(a.displayUpQuarkRunningMass(i),
                        b.displayUpQuarkRunningMass(i));
      BOOST_CHECK_EQUAL(a.displayDownQuarkRunningMass(i),
                        b.displayDownQuarkRunningMass(i));
   }
}

softsusy::QedQcd run_to(softsusy::QedQcd qedqcd, double scale)
{
   qedqcd.to(scale);
   return qedqcd;
}

} // anonymous namespace

// the cached QedQcd is the same as one run directly, bitwise
BOOST_AUTO_TEST_CASE(test_same_as_direct_run)
{
   const softsusy::QedQcd qedqcd;
   Qedqcd_at_scale_cache cache;

   for (const double scale : {125.0, 500.0, 125.0}) {
      check_equal(cache.get(qedqcd, scale), run_to(qedqcd, scale));
   }
}

// a scale is run to once: later requests return the same object
BOOST_AUTO_TEST_CASE(test_one_run_per_scale)
{
   const softsusy::QedQcd qedqcd;
   Qedqcd_at_scale_cache cache;

   const auto& first = cache.get(qedqcd, 125.0);
   const auto& other = cache.get(qedqcd, 500.0);

   BOOST_CHECK_EQUAL(&cache.get(qedqcd, 125.0), &first);
   BOOST_CHECK_NE(&other, &first);
}

// after clear() a changed input is used
BOOST_AUTO_TEST_CASE(test_clear)
{
   softsusy::QedQcd qedqcd;
   Qedqcd_at_scale_cache cache;

   const double as_old =
      cache.get(qedqcd, 125.0).displayAlpha(softsusy::ALPHAS);

   qedqcd.setAlphaSInput(0.12);
   qedqcd.setAlpha(softsusy::ALPHAS, 0.12);

   // without clear() the stale value is returned
   BOOST_CHECK_EQUAL(cache.get(qedqcd, 125.0).displayAlpha(softsusy::ALPHAS),
                     as_old);

   cache.clear();
   check_equal(cache.get(qedqcd, 125.0), run_to(qedqcd, 125.0));
   BOOST_CHECK_NE(cache.get(qedqcd, 125.0).displayAlpha(softsusy::ALPHAS),
                  as_old);
}

// a copy keeps the cached scales, and clearing it leaves the original
BOOST_AUTO_TEST_CASE(test_copy)
{
   const softsusy::QedQcd qedqcd;
   Qedqcd_at_scale_cache cache;
   const auto& original = cache.get(qedqcd, 125.0);

   Qedqcd_at_scale_cache copy(cache);
   check_equal(copy.get(qedqcd, 125.0), original);

   copy.clear();
   BOOST_CHECK_EQUAL(&cache.get(qedqcd, 125.0), &original);

   Qedqcd_at_scale_cache assigned;
   assigned = cache;
   check_equal(assigned.get(qedqcd, 125.0), original);
}

// concurrent requests (decays of several particles in parallel threads)
// give one object per scale, equal to a direct run
BOOST_AUTO_TEST_CASE(test_threads)
{
   const softsusy::QedQcd qedqcd;
   Qedqcd_at_scale_cache cache;
   const std::array<double, 3> scales{125.0, 300.0, 700.0};
   constexpr int n_threads = 8;
   std::vector<std::array<const softsusy::QedQcd*, 3>> results(n_threads);

   std::vector<std::thread> threads;
   threads.reserve(n_threads);
   for (int t = 0; t < n_threads; ++t) {
      threads.emplace_back([&, t] {
         for (int i = 0; i < 3; ++i) {
            const auto k = (i + t) % 3;
            results[t][k] = &cache.get(qedqcd, scales[k]);
         }
      });
   }
   for (auto& th : threads) {
      th.join();
   }

   for (int k = 0; k < 3; ++k) {
      for (int t = 1; t < n_threads; ++t) {
         BOOST_CHECK_EQUAL(results[t][k], results[0][k]);
      }
      check_equal(*results[0][k], run_to(qedqcd, scales[k]));
   }
}
