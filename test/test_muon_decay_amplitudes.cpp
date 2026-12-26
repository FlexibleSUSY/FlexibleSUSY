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
#define BOOST_TEST_MODULE test_muon_decay_amplitudes

#include <boost/test/unit_test.hpp>

#include "error.hpp"
#include "muon_decay_amplitudes.hpp"

#include <Eigen/Core>
#include <Eigen/QR>

#include <array>
#include <cmath>
#include <complex>
#include <random>

using namespace flexiblesusy;

namespace
{

// fixed seed: the same matrices in every run
std::mt19937& generator()
{
   // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
   static std::mt19937 gen(42);
   return gen;
}

Eigen::MatrixXcd random_matrix(int n)
{
   std::uniform_real_distribution<double> dist(-1., 1.);
   Eigen::MatrixXcd m(n, n);
   for (int i = 0; i < n; i++) {
      for (int k = 0; k < n; k++) {
         m(i, k) = std::complex<double>(dist(generator()), dist(generator()));
      }
   }
   return m;
}

Eigen::MatrixXcd random_hermitian(int n)
{
   const Eigen::MatrixXcd m = random_matrix(n);
   return 0.5 * (m + m.adjoint());
}

Eigen::MatrixXcd random_unitary(int n)
{
   return Eigen::HouseholderQR<Eigen::MatrixXcd>(random_matrix(n))
      .householderQ();
}

} // anonymous namespace

// one neutrino per lepton (no mixing): delta = Re(L/T) - (sum of the
// four self-energies)/2, the analytic delta_VB of WeinbergAngle.m
BOOST_AUTO_TEST_CASE(test_diagonal)
{
   const int nu_e = 0, nu_mu = 1;
   Eigen::MatrixXcd tree = Eigen::MatrixXcd::Zero(3, 3);
   Eigen::MatrixXcd loop = Eigen::MatrixXcd::Zero(3, 3);
   Eigen::MatrixXcd sigma_nu = Eigen::MatrixXcd::Zero(3, 3);

   tree(nu_e, nu_mu) = std::complex<double>(0.3, 0.4);
   loop(nu_e, nu_mu) = std::complex<double>(2e-3, -1e-3);
   sigma_nu(nu_e, nu_e) = 5e-4;
   sigma_nu(nu_mu, nu_mu) = 7e-4;
   sigma_nu(2, 2) = 1.;
   // loops into final states without tree-level amplitude don't interfere
   loop(2, 2) = 1.;

   const std::complex<double> sigma_mu = 2e-4, sigma_e = 3e-4;

   const double expected =
      (loop(nu_e, nu_mu) / tree(nu_e, nu_mu)).real() -
      0.5 * (sigma_mu + sigma_e + sigma_nu(nu_e, nu_e) + sigma_nu(nu_mu, nu_mu))
               .real();

   BOOST_CHECK_CLOSE_FRACTION(
      muon_decay::delta_vb(tree, loop, sigma_mu, sigma_e, sigma_nu), expected,
      1e-14);
}

// the sum over the neutrinos doesn't depend on their basis: all
// amplitudes and the self-energy transform as X -> V^T X V^*
BOOST_AUTO_TEST_CASE(test_neutrino_basis_independence)
{
   for (int n = 1; n <= 4; n++) {
      const Eigen::MatrixXcd tree = random_matrix(n);
      const Eigen::MatrixXcd loop = 1e-3 * random_matrix(n);
      const Eigen::MatrixXcd sigma_nu = 1e-3 * random_hermitian(n);
      const std::complex<double> sigma_mu = 2e-4, sigma_e = 3e-4;
      const Eigen::MatrixXcd v = random_unitary(n);

      const auto rotate = [&](const Eigen::MatrixXcd& x) -> Eigen::MatrixXcd {
         return v.transpose() * x * v.conjugate();
      };

      const double delta =
         muon_decay::delta_vb(tree, loop, sigma_mu, sigma_e, sigma_nu);
      const double delta_rotated = muon_decay::delta_vb(
         rotate(tree), rotate(loop), sigma_mu, sigma_e, rotate(sigma_nu));

      BOOST_TEST_MESSAGE("n = " << n << ": delta = " << delta);
      BOOST_CHECK_CLOSE_FRACTION(delta, delta_rotated, 1e-12);
   }
}

// the overload with amplitude functions: only the neutrinos lighter than
// the muon, the vertex at the electron from the reversed process
BOOST_AUTO_TEST_CASE(test_amplitude_functions)
{
   const std::array<double, 3> m_lepton{0.000511, 0.1057, 1.777};
   const std::array<double, 4> m_neutrino{0., 1e-11, 5e-11, 1000.};
   const int n = 3; // light neutrinos

   const Eigen::MatrixXcd tree = random_matrix(n);
   const Eigen::MatrixXcd boxes = 1e-3 * random_matrix(n);
   const Eigen::MatrixXcd vertex_mu = 1e-3 * random_matrix(n);
   const Eigen::MatrixXcd vertex_e = 1e-3 * random_matrix(n);
   const Eigen::MatrixXcd sigma_nu = 1e-3 * random_hermitian(n);
   const std::complex<double> sigma_mu = 2e-4, sigma_e = 3e-4;

   const auto tree_fun =
      [&](const std::array<int, 4>& i) -> std::complex<double> {
      BOOST_REQUIRE(i[0] == 1 && i[3] == 0);
      return tree(i[1], i[2]);
   };
   const auto boxes_fun =
      [&](const std::array<int, 4>& i) -> std::complex<double> {
      BOOST_REQUIRE(i[0] == 1 && i[3] == 0);
      return boxes(i[1], i[2]);
   };
   // vertex(mu, j, k, e) and vertex(e, k, j, mu) = conj(vertex_e(j, k))
   const auto vertex_fun =
      [&](const std::array<int, 4>& i) -> std::complex<double> {
      if (i[0] == 1) {
         return vertex_mu(i[1], i[2]);
      }
      BOOST_REQUIRE(i[0] == 0 && i[3] == 1);
      return std::conj(vertex_e(i[2], i[1]));
   };
   const auto sigma_lepton_fun =
      [&](const std::array<int, 2>& i) -> std::complex<double> {
      BOOST_REQUIRE(i[0] == i[1]);
      return i[0] == 1 ? sigma_mu : sigma_e;
   };
   const auto sigma_neutrino_fun =
      [&](const std::array<int, 2>& i) -> std::complex<double> {
      BOOST_REQUIRE(i[0] < n && i[1] < n);
      return sigma_nu(i[0], i[1]);
   };

   const double expected = muon_decay::delta_vb(
      tree, boxes + vertex_mu + vertex_e, sigma_mu, sigma_e, sigma_nu);

   const auto delta =
      muon_decay::delta_vb(m_lepton, m_neutrino, tree_fun, boxes_fun,
                           vertex_fun, sigma_lepton_fun, sigma_neutrino_fun);

   BOOST_CHECK_CLOSE_FRACTION(delta.total(), expected, 1e-14);
   // the boxes separately, without legs
   BOOST_CHECK_CLOSE_FRACTION(delta.box, muon_decay::interference(tree, boxes),
                              1e-14);
   BOOST_CHECK_CLOSE_FRACTION(
      delta.box,
      muon_decay::delta_vb(tree, boxes, 0., 0., Eigen::MatrixXcd::Zero(n, n)),
      1e-14);
}

// the loop amplitudes are only needed where T != 0, the neutrino
// self-energies only between non-zero rows or columns of T: tree without
// mixing (only T(nu_mu, nu_e)) and with one zero row and column
BOOST_AUTO_TEST_CASE(test_skip_zero_tree_elements)
{
   const std::array<double, 2> m_lepton{0.000511, 0.1057};
   const std::array<double, 3> m_neutrino{0., 0., 0.};
   const int n = 3;

   Eigen::MatrixXcd no_mixing = Eigen::MatrixXcd::Zero(n, n);
   no_mixing(1, 0) = 0.3;
   Eigen::MatrixXcd partial = random_matrix(n);
   partial.row(2).setZero();
   partial.col(1).setZero();
   partial(0, 0) = 1e-14 * partial(0, 2); // below the threshold

   for (const Eigen::MatrixXcd& tree : {no_mixing, partial}) {
      const Eigen::MatrixXcd boxes = 1e-3 * random_matrix(n);
      const Eigen::MatrixXcd vertex_mu = 1e-3 * random_matrix(n);
      const Eigen::MatrixXcd vertex_e = 1e-3 * random_matrix(n);
      const Eigen::MatrixXcd sigma_nu = 1e-3 * random_hermitian(n);
      const std::complex<double> sigma_mu = 2e-4, sigma_e = 3e-4;
      const double t_min = 1e-12 * tree.cwiseAbs().maxCoeff();

      int calls_boxes = 0, calls_sigma = 0;

      const auto tree_fun = [&](const std::array<int, 4>& i) {
         return tree(i[1], i[2]);
      };
      const auto boxes_fun = [&](const std::array<int, 4>& i) {
         BOOST_CHECK_GT(std::abs(tree(i[1], i[2])), t_min);
         calls_boxes++;
         return boxes(i[1], i[2]);
      };
      const auto vertex_fun = [&](const std::array<int, 4>& i) {
         return i[0] == 1 ? vertex_mu(i[1], i[2])
                          : std::conj(vertex_e(i[2], i[1]));
      };
      const auto sigma_lepton_fun = [&](const std::array<int, 2>& i) {
         return i[0] == 1 ? sigma_mu : sigma_e;
      };
      const auto sigma_neutrino_fun = [&](const std::array<int, 2>& i) {
         calls_sigma++;
         return sigma_nu(i[0], i[1]);
      };

      // the tree element below the threshold contributes at O(1e-14)
      Eigen::MatrixXcd tree_cut = tree;
      for (int j = 0; j < n; j++) {
         for (int k = 0; k < n; k++) {
            if (std::abs(tree(j, k)) <= t_min) {
               tree_cut(j, k) = 0.;
            }
         }
      }

      const double expected = muon_decay::delta_vb(
         tree_cut, boxes + vertex_mu + vertex_e, sigma_mu, sigma_e, sigma_nu);

      BOOST_CHECK_CLOSE_FRACTION(
         muon_decay::delta_vb(m_lepton, m_neutrino, tree_fun, boxes_fun,
                              vertex_fun, sigma_lepton_fun, sigma_neutrino_fun)
            .total(),
         expected, 1e-14);

      const int nonzero = static_cast<int>((tree_cut.array() != 0.).count());
      BOOST_CHECK_EQUAL(calls_boxes, nonzero);
      BOOST_CHECK_LT(calls_sigma, n * n);
   }
}

BOOST_AUTO_TEST_CASE(test_errors)
{
   const Eigen::MatrixXcd zero = Eigen::MatrixXcd::Zero(2, 2);
   BOOST_CHECK_THROW(muon_decay::delta_vb(zero, zero, 0., 0., zero),
                     SetupError);
   BOOST_CHECK_THROW(muon_decay::interference(zero, zero), SetupError);

   const auto amplitude = [](const std::array<int, 4>&) {
      return std::complex<double>(1.);
   };
   const auto sigma = [](const std::array<int, 2>&) {
      return std::complex<double>(0.);
   };
   const std::array<double, 2> m_lepton{0.000511, 0.1057};
   const std::array<double, 1> heavy{1000.};
   BOOST_CHECK_THROW(muon_decay::delta_vb(m_lepton, heavy, amplitude, amplitude,
                                          amplitude, sigma, sigma),
                     SetupError);
}
