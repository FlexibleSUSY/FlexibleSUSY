
#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_ckm

#include <boost/test/unit_test.hpp>

#include "config.h"

#include "test.hpp"
#include "ckm.hpp"
#include "wrappers.hpp"
#include "linalg2.hpp"
#include "random_matrix.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <numbers>

#ifdef ENABLE_RANDOM
#include <random>
#endif

using namespace flexiblesusy;

bool is_orthogonal(
   const Eigen::Matrix<double, 3, 3>& m,
   double max_deviation = 10 * std::numeric_limits<double>::epsilon())
{
   const Eigen::Matrix<double,3,3> unity(m * m.transpose());

   bool result = is_equal(unity, Eigen::Matrix<double,3,3>::Identity(), max_deviation);

   if (!result)
      BOOST_TEST_MESSAGE("matrix is not orthogonal!"
                    "\n   Matrix = " << m <<
                    "\n   Matrix * Matrix^T = " << unity <<
                    "\n   Maximum allowed max_deviation from unity = " << max_deviation);

   return result;
}

bool is_unitary(const Eigen::Matrix<double, 3, 3>& m,
                double max_deviation = 10 *
                                       std::numeric_limits<double>::epsilon())
{
   return is_orthogonal(m, max_deviation);
}

bool is_unitary(const Eigen::Matrix<std::complex<double>, 3, 3>& m,
                double max_deviation = 10 *
                                       std::numeric_limits<double>::epsilon())
{
   const Eigen::Matrix<std::complex<double>,3,3> unity(m * m.adjoint());

   bool result = is_equal(unity, Eigen::Matrix<std::complex<double>,3,3>::Identity(), max_deviation);

   if (!result)
      BOOST_TEST_MESSAGE("matrix is not unitary!"
                    "\n   Matrix = " << m <<
                    "\n   Matrix * Matrix^+ = " << unity <<
                    "\n   Maximum allowed max_deviation from unity = " << max_deviation);

   return result;
}

BOOST_AUTO_TEST_CASE( test_CKM_unitarity_from_wolfenstein )
{
   CKM_parameters ckm_pars;

   const double lambda = 0.2272;
   const double A      = 0.818;
   const double rhobar = 0.221;
   const double etabar = 0.34;

   ckm_pars.set_from_wolfenstein(lambda, A, rhobar, etabar);

   const Eigen::Matrix<double,3,3> ckm(ckm_pars.get_real_ckm());

   BOOST_CHECK(is_unitary(ckm));
}

namespace
{

struct Wolfenstein {
   double lambda{0.}, A{0.}, rhobar{0.}, etabar{0.};
};

Wolfenstein get_wolfenstein(const CKM_parameters& ckm_pars)
{
   Wolfenstein w;
   ckm_pars.get_wolfenstein(w.lambda, w.A, w.rhobar, w.etabar);
   return w;
}

/// Wolfenstein parameters from the CKM matrix elements (PDG, Eq. (12.4))
Wolfenstein
wolfenstein_from_matrix(const Eigen::Matrix<std::complex<double>, 3, 3>& V)
{
   const double lambda =
      std::abs(V(0, 1)) / std::hypot(std::abs(V(0, 0)), std::abs(V(0, 1)));
   const double A = std::abs(V(1, 2)) / (lambda * std::abs(V(0, 1)));
   const std::complex<double> rpe =
      -V(0, 0) * std::conj(V(0, 2)) / (V(1, 0) * std::conj(V(1, 2)));
   return {lambda, A, std::real(rpe), std::imag(rpe)};
}

void check_close(const Wolfenstein& a, const Wolfenstein& b, double eps)
{
   BOOST_CHECK_CLOSE_FRACTION(a.lambda, b.lambda, eps);
   BOOST_CHECK_CLOSE_FRACTION(a.A, b.A, eps);
   BOOST_CHECK_CLOSE_FRACTION(a.rhobar, b.rhobar, eps);
   BOOST_CHECK_CLOSE_FRACTION(a.etabar, b.etabar, eps);
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_CKM_wolfenstein_round_trip)
{
   const Wolfenstein points[] = {
      {0.22501, 0.826, 0.159, 0.348}, // PDG 2024 global fit
      {0.22501, 0.826, -0.159, 0.348},  {0.22501, 0.826, 0.159, -0.348},
      {0.22501, 0.826, -0.159, -0.348}, {0.5, 0.9, 0.7, 0.2},
   };

   for (const auto& w : points) {
      CKM_parameters ckm_pars;
      ckm_pars.set_from_wolfenstein(w.lambda, w.A, w.rhobar, w.etabar);
      check_close(get_wolfenstein(ckm_pars), w, 1e-13);
   }
}

BOOST_AUTO_TEST_CASE(test_CKM_wolfenstein_from_matrix)
{
   CKM_parameters ckm_pars;
   ckm_pars.theta_12 = 0.2265;
   ckm_pars.theta_13 = 0.00369;
   ckm_pars.theta_23 = 0.0418;

   for (const double delta : {1.144, -1.144, 2.5, -2.5}) {
      ckm_pars.delta = delta;
      check_close(get_wolfenstein(ckm_pars),
                  wolfenstein_from_matrix(ckm_pars.get_complex_ckm()), 1e-13);
   }
}

BOOST_AUTO_TEST_CASE(test_CKM_wolfenstein_diagonal)
{
   CKM_parameters ckm_pars;
   ckm_pars.reset_to_diagonal();

   const auto w = get_wolfenstein(ckm_pars);

   BOOST_CHECK_EQUAL(w.lambda, 0.);
   BOOST_CHECK_EQUAL(w.A, 0.);
   BOOST_CHECK_EQUAL(w.rhobar, 0.);
   BOOST_CHECK_EQUAL(w.etabar, 0.);
}

BOOST_AUTO_TEST_CASE( test_CKM_unitarity_from_angles )
{
   CKM_parameters ckm_pars;

   ckm_pars.theta_12 = 0.229206;
   ckm_pars.theta_13 = 0.003960;
   ckm_pars.theta_23 = 0.042223;
   ckm_pars.delta    = 0.1;

   const Eigen::Matrix<double,3,3> ckm_real(ckm_pars.get_real_ckm());
   BOOST_CHECK(is_unitary(ckm_real));

   const Eigen::Matrix<std::complex<double>,3,3> ckm_cmpl(ckm_pars.get_complex_ckm());
   BOOST_CHECK(is_unitary(ckm_cmpl));
}

BOOST_AUTO_TEST_CASE( test_real_CKM_pdg_convention )
{
   // fermion mass matrices
   Eigen::Matrix<double,3,3> mu, md;
   mu << 1.0, 0.1, 0.2,
         0.3, 2.0, 0.4,
         0.5, 0.6, 3.0;
   md << 4.0, 0.2, 0.3,
         0.4, 5.0, 0.5,
         0.6, 0.7, 6.0;

   // mass eigenvalues
   Eigen::Array<double,3,1> su, sd;

   // mixing matrices
   Eigen::Matrix<double,3,3> vu, vd, uu, ud;

   // diagonalize mass matrices
   fs_svd(mu, su, uu, vu);
   fs_svd(md, sd, ud, vd);

   Eigen::Matrix<double,3,3> ckm = vu*vd.adjoint();

   // consistency checks
   BOOST_CHECK(is_equal(mu, uu.transpose() * su.matrix().asDiagonal() * vu, 1.e-10));
   BOOST_CHECK(is_equal(md, ud.transpose() * sd.matrix().asDiagonal() * vd, 1.e-10));
   BOOST_CHECK(is_equal(ckm, vu*vd.adjoint().eval(), 1.e-10));
   BOOST_CHECK(is_unitary(ckm, 1.e-10));

   // convert to non-PDG convention by makeing (0,1), (1,2) negative
   // by changing signs of mixing matrices
   if (ckm(0,1) > 0.0 || ckm(1,2) > 0.0) {
      uu *= -1.0;
      vu *= -1.0;
      ckm = vu*vd.adjoint();
   }

   // check that CKM matrix is in non-PDG convention
   BOOST_REQUIRE(ckm(0,1) < 0.0);
   BOOST_REQUIRE(ckm(1,2) < 0.0);

   // consistency checks
   BOOST_CHECK(is_equal(mu, uu.transpose() * su.matrix().asDiagonal() * vu, 1.e-10));
   BOOST_CHECK(is_equal(md, ud.transpose() * sd.matrix().asDiagonal() * vd, 1.e-10));
   BOOST_CHECK(is_equal(ckm, vu*vd.adjoint().eval(), 1.e-10));
   BOOST_CHECK(is_unitary(ckm, 1.e-10));

   // do conversion
   CKM_parameters::to_pdg_convention(ckm, vu, vd, uu, ud);

   // consistency checks
   BOOST_CHECK(is_equal(mu, uu.transpose() * su.matrix().asDiagonal() * vu, 1.e-10));
   BOOST_CHECK(is_equal(md, ud.transpose() * sd.matrix().asDiagonal() * vd, 1.e-10));
   BOOST_CHECK(is_equal(ckm, vu*vd.adjoint().eval(), 1.e-10));
   BOOST_CHECK(is_unitary(ckm, 1.e-10));

   // check that CKM matix is in PGD convention
   BOOST_CHECK(ckm(0,0) > 0.);
   BOOST_CHECK(ckm(1,1) > 0.);
   BOOST_CHECK(ckm(2,2) > 0.);
   BOOST_CHECK(ckm(0,1) > 0.);
   // BOOST_CHECK(ckm(0,2) < 0.); // 13 element is not made positive
   BOOST_CHECK(ckm(1,2) > 0.);
}

BOOST_AUTO_TEST_CASE( test_complex_CKM_pdg_convention )
{
   // fermion mass matrices
   const Eigen::Matrix<std::complex<double>,3,3>
      mu(Eigen::Matrix<std::complex<double>,3,3>::Random()),
      md(Eigen::Matrix<std::complex<double>,3,3>::Random());

   // mass eigenvalues
   Eigen::Array<double,3,1> su, sd;

   // mixing matrices
   Eigen::Matrix<std::complex<double>,3,3> vu, vd, uu, ud;

   fs_svd(mu, su, uu, vu);
   fs_svd(md, sd, ud, vd);

   BOOST_CHECK(is_equal(mu, uu.transpose() * su.matrix().asDiagonal() * vu, 1.e-10));
   BOOST_CHECK(is_equal(md, ud.transpose() * sd.matrix().asDiagonal() * vd, 1.e-10));

   Eigen::Matrix<std::complex<double>,3,3> ckm(vu*vd.adjoint());
   const Eigen::Matrix<double,3,3> ckm_squared_invariants(ckm.cwiseAbs2());

   CKM_parameters::to_pdg_convention(ckm, vu, vd, uu, ud);

   const Eigen::Matrix<double,3,3> ckm_squared_invariants_pdg(ckm.cwiseAbs2());

   BOOST_CHECK(is_unitary(ckm, 1.e-10));

   BOOST_CHECK(is_equal(mu, uu.transpose() * su.matrix().asDiagonal() * vu, 1.e-10));
   BOOST_CHECK(is_equal(md, ud.transpose() * sd.matrix().asDiagonal() * vd, 1.e-10));

   // check signs of sij & cij
   BOOST_CHECK_LT(std::abs(std::arg(ckm(0,0))), 1e-15);
   BOOST_CHECK_LT(std::abs(std::arg(ckm(0,1))), 1e-15);
   BOOST_CHECK_LT(std::abs(std::arg(ckm(1,2))), 1e-15);
   BOOST_CHECK_LT(std::abs(std::arg(ckm(2,2))), 1e-15);
   BOOST_CHECK((ckm.bottomLeftCorner<2,2>().imag().array() <= 0).all() ||
	       (ckm.bottomLeftCorner<2,2>().imag().array() >= 0).all());

   BOOST_CHECK(is_equal(ckm_squared_invariants, ckm_squared_invariants_pdg, 1.e-12));
}

/// largest absolute difference of the elements
double max_abs_diff(const Eigen::Matrix<std::complex<double>, 3, 3>& a,
                    const Eigen::Matrix<std::complex<double>, 3, 3>& b)
{
   return (a - b).cwiseAbs().maxCoeff();
}

// A complex CKM matrix with arbitrary quark phases must be brought to
// the PDG convention to machine precision, also for delta = 0 or pi,
// where sin(delta) = sqrt(1 - cos(delta)^2) would be ~1e-8 from rounding.
BOOST_AUTO_TEST_CASE(test_complex_CKM_pdg_convention_delta_precision)
{
   using CMat3 = Eigen::Matrix<std::complex<double>, 3, 3>;

   for (const double delta : {0., std::numbers::pi, 1.2, -2.5, 1e-6}) {
      BOOST_TEST_MESSAGE("delta = " << delta);

      CKM_parameters pars;
      pars.theta_12 = 0.22735;
      pars.theta_13 = 0.00369;
      pars.theta_23 = 0.04161;
      pars.delta = delta;
      const CMat3 expected = pars.get_complex_ckm();

      // rephase the quarks: ckm = Vu Vd^+ with Vu = P_u ckm_pdg Vd,
      // with phases spread over (-pi, pi)
      double max_diff = 0.;
      for (int k = 0; k < 1000; ++k) {
         const auto phase = [k](int i) {
            return std::polar(1., 3. * std::sin(1.3 * k + 2.1 * i));
         };
         const Eigen::DiagonalMatrix<std::complex<double>, 3> pu(
            phase(0), phase(1), phase(2));
         const Eigen::DiagonalMatrix<std::complex<double>, 3> pd(
            phase(3), phase(4), phase(5));
         CMat3 vd = pd.toDenseMatrix();
         CMat3 vu = pu * expected * vd;
         CMat3 uu = CMat3::Identity();
         CMat3 ud = CMat3::Identity();
         CMat3 ckm = vu * vd.adjoint();

         CKM_parameters::to_pdg_convention(ckm, vu, vd, uu, ud);

         max_diff = std::max(max_diff, max_abs_diff(ckm, expected));
      }

      BOOST_CHECK_LT(max_diff, 1e-14);
   }
}

#ifdef ENABLE_RANDOM

std::complex<double> random_phase()
{
   return std::polar(1., 2. * M_PI * rand() / RAND_MAX);
}

BOOST_AUTO_TEST_CASE( test_complex_CKM_pdg_convention_zero_c13 )
{
   Eigen::Matrix<std::complex<double>,2,2> ckmBL;
   Eigen::Matrix<std::complex<double>,3,3> vd;

   std::mt19937 generator;
   random_cue_matrix(ckmBL, generator);
   random_cue_matrix(vd, generator);

   Eigen::Matrix<std::complex<double>,3,3> ckm(
      Eigen::Matrix<std::complex<double>,3,3>::Zero());
   ckm(0,2) = random_phase();
   ckm.bottomLeftCorner<2,2>() = ckmBL;

   Eigen::Matrix<std::complex<double>,3,3> vu = ckm * vd;

   BOOST_REQUIRE(is_unitary(ckm, 1.e-14));
   BOOST_REQUIRE(is_unitary(vd, 1.e-14));
   BOOST_REQUIRE(is_unitary(vu, 1.e-14));
   BOOST_REQUIRE(is_equal(ckm, vu*vd.adjoint(), 1.e-15));

   // remaining mixing matrices
   Eigen::Matrix<std::complex<double>,3,3> uu;
   Eigen::Matrix<std::complex<double>,3,3> ud;

   random_cue_matrix(uu, generator);
   random_cue_matrix(ud, generator);

   BOOST_REQUIRE(is_unitary(uu, 1.e-14));
   BOOST_REQUIRE(is_unitary(ud, 1.e-14));

   // mass eigenvalues
   Eigen::Array<double,3,1> su(Eigen::Array<double,3,1>::Random().abs());
   Eigen::Array<double,3,1> sd(Eigen::Array<double,3,1>::Random().abs());
   std::sort(su.data(), su.data() + su.size());
   std::sort(sd.data(), sd.data() + sd.size());

   // mass matrices
   const Eigen::Matrix<std::complex<double>,3,3> mu(
      uu.transpose() * su.matrix().asDiagonal() * vu);
   const Eigen::Matrix<std::complex<double>,3,3> md(
      ud.transpose() * sd.matrix().asDiagonal() * vd);

   const Eigen::Matrix<double,3,3> ckm_squared_invariants(ckm.cwiseAbs2());

   CKM_parameters::to_pdg_convention(ckm, vu, vd, uu, ud);

   const Eigen::Matrix<double,3,3> ckm_squared_invariants_pdg(ckm.cwiseAbs2());

   BOOST_CHECK(is_unitary(ckm, 1.e-10));

   BOOST_CHECK(is_equal(mu, uu.transpose() * su.matrix().asDiagonal() * vu, 1.e-10));
   BOOST_CHECK(is_equal(md, ud.transpose() * sd.matrix().asDiagonal() * vd, 1.e-10));

   // check all elements are real
   BOOST_CHECK((ckm.imag().cwiseAbs().array() < 1.e-12).all());

   BOOST_CHECK(is_equal(ckm_squared_invariants, ckm_squared_invariants_pdg, 1.e-12));
}

// checks that converting a CKM matrix given in PDG convention leaves
// it unchanged
BOOST_AUTO_TEST_CASE( test_complex_CKM_pdg_convention_consistent )
{
   CKM_parameters ckm_pars;

   ckm_pars.theta_12 = 0.229206;
   ckm_pars.theta_13 = 0.003960;
   ckm_pars.theta_23 = 0.042223;
   ckm_pars.delta    = 0.1;

   const Eigen::Matrix<std::complex<double>,3,3> ckm_cmplx(ckm_pars.get_complex_ckm());
   Eigen::Matrix<std::complex<double>,3,3> ckm(ckm_cmplx);

   const Eigen::Matrix<std::complex<double>,3,3> md(Eigen::Matrix<std::complex<double>,3,3>::Random());
   Eigen::Array<double,3,1> sd;
   Eigen::Matrix<std::complex<double>,3,3> vd;
   Eigen::Matrix<std::complex<double>,3,3> ud;

   fs_svd(md, sd, ud, vd);

   Eigen::Array<double,3,1> su(Eigen::Array<double,3,1>::Random().abs());
   std::sort(su.data(), su.data() + su.size());

   std::mt19937 generator;
   Eigen::Matrix<std::complex<double>,3,3> vu(ckm*vd);
   Eigen::Matrix<std::complex<double>,3,3> uu;
   random_cue_matrix(uu, generator);

   const Eigen::Matrix<std::complex<double>,3,3> mu(
      uu.transpose() * su.matrix().asDiagonal() * vu);

   BOOST_REQUIRE(is_equal(ckm, vu*vd.adjoint(), 1.e-10));

   CKM_parameters::to_pdg_convention(ckm, vu, vd, uu, ud);

   BOOST_CHECK(is_equal(ckm, ckm_cmplx, 1.e-10));
}

#endif
