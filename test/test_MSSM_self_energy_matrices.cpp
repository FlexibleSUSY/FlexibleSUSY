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

// Checks that the self-energy matrices, which store the loop functions
// and vertices in tables, are identical (to the last bit) to the
// matrices filled element by element with the functions of one element.

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_MSSM_self_energy_matrices

#include <boost/test/data/test_case.hpp>
#include <boost/test/unit_test.hpp>

#include "loop_libraries/loop_library.hpp"
#include "random_MSSM_dataset.hpp"
#include "wrappers.hpp"

#include <Eigen/Core>
#include <complex>

using namespace flexiblesusy;
using namespace boost_test_tools;

namespace
{

const int number_of_random_samples = 5;
Point_counter counter;

/// matrix filled element by element, as before the tables
template <int N, typename F>
Eigen::Matrix<std::complex<double>, N, N> fill(F element, bool hermitian)
{
   Eigen::Matrix<std::complex<double>, N, N> m;

   for (int i = 0; i < N; i++) {
      for (int k = hermitian ? i : 0; k < N; k++) {
         m(i, k) = element(i, k);
      }
   }

   if (hermitian) {
      Hermitianize(m);
   }

   return m;
}

template <int N>
void check_identical(const Eigen::Matrix<std::complex<double>, N, N>& matrix,
                     const Eigen::Matrix<std::complex<double>, N, N>& elements,
                     const char* name, double p)
{
   for (int i = 0; i < N; i++) {
      for (int k = 0; k < N; k++) {
         BOOST_CHECK_MESSAGE(matrix(i, k) == elements(i, k),
                             name << "(" << i << ", " << k << ") at p = " << p
                                  << ": matrix " << matrix(i, k)
                                  << " != element " << elements(i, k));
      }
   }
}

} // anonymous namespace

#define CHECK_SE(fun, N, hermitian)                                            \
   check_identical<N>(                                                         \
      model.fun(p),                                                            \
      fill<N>([&](int i, int k) { return model.fun(p, i, k); }, hermitian),    \
      #fun, p)

BOOST_DATA_TEST_CASE(test_self_energy_matrices,
                     random_MSSM_dataset(number_of_random_samples), index,
                     FS_TEST_MSSM_PARAMETER_SEQUENCE)
{
   Loop_library::set(0);
   const auto input = wrap_input_parameters(FS_TEST_MSSM_PARAMETER_SEQUENCE);
   const auto model = calculate_spectrum(input);

   if (model.get_problems().have_problem()) {
      BOOST_TEST_MESSAGE("Skipping point " << index << ": "
                                           << model.get_problems());
      return;
   }

   counter.add();

   for (const double p : {0.0, 91.0, 500.0, model.get_MSu(0), 3000.0}) {
      CHECK_SE(self_energy_Sd_1loop, 6, true);
      CHECK_SE(self_energy_Sv_1loop, 3, true);
      CHECK_SE(self_energy_Su_1loop, 6, true);
      CHECK_SE(self_energy_Se_1loop, 6, true);
      CHECK_SE(self_energy_hh_1loop, 2, true);
      CHECK_SE(self_energy_Ah_1loop, 2, true);
      CHECK_SE(self_energy_Hpm_1loop, 2, true);
      CHECK_SE(self_energy_hh_1loop_deriv_p2, 2, true);

      CHECK_SE(self_energy_Chi_1loop_1, 4, false);
      CHECK_SE(self_energy_Chi_1loop_PL, 4, false);
      CHECK_SE(self_energy_Chi_1loop_PR, 4, false);
      CHECK_SE(self_energy_Cha_1loop_1, 2, false);
      CHECK_SE(self_energy_Cha_1loop_PL, 2, false);
      CHECK_SE(self_energy_Cha_1loop_PR, 2, false);
      CHECK_SE(self_energy_Fe_1loop_1, 3, false);
      CHECK_SE(self_energy_Fe_1loop_PL, 3, false);
      CHECK_SE(self_energy_Fe_1loop_PR, 3, false);
      CHECK_SE(self_energy_Fd_1loop_1, 3, false);
      CHECK_SE(self_energy_Fd_1loop_PL, 3, false);
      CHECK_SE(self_energy_Fd_1loop_PR, 3, false);
      CHECK_SE(self_energy_Fu_1loop_1, 3, false);
      CHECK_SE(self_energy_Fu_1loop_PL, 3, false);
      CHECK_SE(self_energy_Fu_1loop_PR, 3, false);
      CHECK_SE(self_energy_Fv_1loop_1, 3, false);
      CHECK_SE(self_energy_Fv_1loop_PL, 3, false);
      CHECK_SE(self_energy_Fv_1loop_PR, 3, false);

      CHECK_SE(self_energy_Fe_1loop_1_heavy_rotated, 3, false);
      CHECK_SE(self_energy_Fe_1loop_PL_heavy_rotated, 3, false);
      CHECK_SE(self_energy_Fe_1loop_PR_heavy_rotated, 3, false);
      CHECK_SE(self_energy_Fd_1loop_1_heavy_rotated, 3, false);
      CHECK_SE(self_energy_Fd_1loop_PL_heavy_rotated, 3, false);
      CHECK_SE(self_energy_Fd_1loop_PR_heavy_rotated, 3, false);
      CHECK_SE(self_energy_Fu_1loop_1_heavy_rotated, 3, false);
      CHECK_SE(self_energy_Fu_1loop_PL_heavy_rotated, 3, false);
      CHECK_SE(self_energy_Fu_1loop_PR_heavy_rotated, 3, false);
      CHECK_SE(self_energy_Fu_1loop_1_heavy, 3, false);
      CHECK_SE(self_energy_Fu_1loop_PL_heavy, 3, false);
      CHECK_SE(self_energy_Fu_1loop_PR_heavy, 3, false);
   }
}

// must be the last test case
BOOST_AUTO_TEST_CASE(test_number_of_checked_points)
{
   counter.check(number_of_random_samples);
}
