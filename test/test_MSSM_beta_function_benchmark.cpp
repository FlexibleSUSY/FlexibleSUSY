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

// Measures the run time of the MSSM beta functions at 1, 2 and 3 loops
// and of an RG running between the GUT and the SUSY scale. The run
// times are only printed, not checked, as they depend on the machine.

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_MSSM_beta_function_benchmark

#include <boost/test/unit_test.hpp>

#include "MSSM_soft_parameters.hpp"
#include "benchmark.hpp"

#include <Eigen/Core>

#include <algorithm>
#include <iostream>
#include <limits>

using namespace flexiblesusy;

namespace
{

constexpr int number_of_repetitions = 5;

/// a generic (flavour violating) parameter point at the GUT scale
MSSM_soft_parameters make_parameters()
{
   MSSM_soft_parameters p;

   Eigen::Matrix<double, 3, 3> Yu, Yd, Ye, offdiag;
   Yu << 1e-5, 2e-4, 1e-3, 1e-4, 3e-3, 4e-3, 2e-3, 3e-2, 0.6;
   Yd << 1e-4, 3e-5, 2e-4, 2e-5, 2e-3, 1e-3, 1e-4, 5e-4, 0.1;
   Ye << 3e-5, 1e-6, 2e-6, 1e-6, 6e-3, 1e-4, 3e-6, 2e-4, 0.1;
   offdiag << 0, 1, 2, 1, 0, 3, 2, 3, 0;

   const double m0 = 1000., m12 = 500., a0 = -1000.;
   const Eigen::Matrix<double, 3, 3> m2 =
      m0 * m0 * (Eigen::Matrix<double, 3, 3>::Identity() + 0.01 * offdiag);

   p.set_scale(2e16);
   p.set_g1(0.7);
   p.set_g2(0.7);
   p.set_g3(0.7);
   p.set_Yu(Yu);
   p.set_Yd(Yd);
   p.set_Ye(Ye);
   p.set_Mu(600.);
   p.set_vd(25.);
   p.set_vu(240.);
   p.set_TYu(a0 * Yu);
   p.set_TYd(a0 * Yd);
   p.set_TYe(a0 * Ye);
   p.set_BMu(1e5);
   p.set_mq2(m2);
   p.set_ml2(m2);
   p.set_mu2(m2);
   p.set_md2(m2);
   p.set_me2(m2);
   p.set_mHd2(m0 * m0);
   p.set_mHu2(m0 * m0);
   p.set_MassB(m12);
   p.set_MassWB(m12);
   p.set_MassG(m12);

   return p;
}

/// shortest of several run times of f, in seconds
template <class F>
double min_time_in_seconds(const F& f)
{
   double t = std::numeric_limits<double>::max();
   for (int i = 0; i < number_of_repetitions; i++) {
      t = std::min(t, time_in_seconds(f));
   }
   return t;
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_MSSM_beta_functions_time)
{
   const auto p = make_parameters();
   const int n_calls = 10000;

   for (int loops = 1; loops <= 3; loops++) {
      auto pl = p;
      pl.set_loops(loops);

      const double t = min_time_in_seconds([&pl] {
         for (int i = 0; i < n_calls; i++) {
            const auto beta = pl.calc_beta();
            do_not_optimize(beta);
         }
      });

      std::cout << "MSSM " << loops
                << "-loop beta functions: " << t / n_calls * 1e6
                << " us per call\n";

      BOOST_CHECK(pl.calc_beta().get().allFinite());
   }
}

BOOST_AUTO_TEST_CASE(test_MSSM_RG_running_time)
{
   const auto p = make_parameters();
   const int n_runs = 20;

   for (int loops = 1; loops <= 3; loops++) {
      auto pl = p;
      pl.set_loops(loops);

      const double t = min_time_in_seconds([&pl] {
         for (int i = 0; i < n_runs; i++) {
            auto pr = pl;
            pr.run_to(1000.);
            pr.run_to(2e16);
            do_not_optimize(pr);
         }
      });

      std::cout << "MSSM " << loops
                << "-loop RG running 2e16 GeV -> 1 TeV -> 2e16 GeV: "
                << t / n_runs * 1e3 << " ms\n";
   }
}
