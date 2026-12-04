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
#define BOOST_TEST_MODULE test_MSSM_oblique_parameters

#include <boost/test/unit_test.hpp>

#include "MSSM_mass_eigenstates.hpp"
#include "observables/MSSM_oblique_parameters.hpp"

#include "config.h"
#include "loop_libraries/loop_library.hpp"
#include "lowe.h"

#include <cmath>
#include <array>
#include <complex>
#include <numbers>

using namespace flexiblesusy;

namespace
{

/// most precise available loop library: the cancellations between the
/// model and the SM reference need precise loop functions
double set_loop_library()
{
#if defined(ENABLE_COLLIER)
   Loop_library::set(1);
   return 1e-8;
#elif defined(ENABLE_LOOPTOOLS)
   Loop_library::set(2);
   return 1e-8;
#else
   Loop_library::set(0);
   return 1e-4;
#endif
}
} // anonymous namespace

namespace
{

constexpr double Pi = std::numbers::pi;

double sqr(double x) { return x * x; }

/// Veltman's function
double F0(double x, double y)
{
   if (std::abs(x - y) < 1e-12 * (x + y)) {
      return 0.;
   }
   return x + y - 2. * x * y / (x - y) * std::log(x / y);
}

struct Soft_masses {
   double mq12{}, mq3{}, mu3{}, md3{}, mu12{}, md12{}, ml{}, me{};
   double at{}, ab{}, atau{};
   double tb = 5.;
};

MSSM_mass_eigenstates make_model(const Soft_masses& s)
{
   const double v = 246.;
   const double vd = v / std::sqrt(1. + sqr(s.tb));
   const double vu = vd * s.tb;

   MSSM_mass_eigenstates m;
   m.set_scale(1000.);
   m.set_loops(1);
   m.set_g1(0.46);
   m.set_g2(0.64);
   m.set_g3(1.05);

   Eigen::Matrix<double, 3, 3> Yu = Eigen::Matrix<double, 3, 3>::Zero();
   Eigen::Matrix<double, 3, 3> Yd = Eigen::Matrix<double, 3, 3>::Zero();
   Eigen::Matrix<double, 3, 3> Ye = Eigen::Matrix<double, 3, 3>::Zero();
   const std::array<double, 3> mu{0.0012, 0.55, 150.}, md{0.0025, 0.05, 2.5},
      me{0.0005, 0.1, 1.75};
   for (int i = 0; i < 3; ++i) {
      Yu(i, i) = std::sqrt(2.) * mu[i] / vu;
      Yd(i, i) = std::sqrt(2.) * md[i] / vd;
      Ye(i, i) = std::sqrt(2.) * me[i] / vd;
   }
   m.set_Yu(Yu);
   m.set_Yd(Yd);
   m.set_Ye(Ye);
   m.set_TYu(Yu * s.at);
   m.set_TYd(Yd * s.ab);
   m.set_TYe(Ye * s.atau);

   const auto diag = [](double a, double b) {
      Eigen::Matrix<double, 3, 3> d = Eigen::Matrix<double, 3, 3>::Zero();
      d(0, 0) = d(1, 1) = sqr(a);
      d(2, 2) = sqr(b);
      return d;
   };
   m.set_mq2(diag(s.mq12, s.mq3));
   m.set_mu2(diag(s.mu12, s.mu3));
   m.set_md2(diag(s.md12, s.md3));
   m.set_ml2(diag(s.ml, s.ml));
   m.set_me2(diag(s.me, s.me));
   m.set_mHd2(sqr(3000.));
   m.set_mHu2(-sqr(2500.));
   m.set_MassB(3000.);
   m.set_MassWB(3200.);
   m.set_MassG(3000.);
   m.set_vd(vd);
   m.set_vu(vu);
   m.set_Mu(2600.);
   m.set_BMu(0.);
   m.solve_ewsb_tree_level();
   m.calculate_DRbar_masses();

   BOOST_REQUIRE(!m.get_problems().have_problem());

   return m;
}

/// overlap of the SU(2) doublet components of two sfermions
template <class A, class B>
double left_overlap2(const A& za, int i, const B& zb, int j)
{
   std::complex<double> sum = 0.;
   for (int k = 0; k < 3; ++k) {
      sum += za(i, k) * std::conj(zb(j, k));
   }
   return std::norm(sum);
}

/// T of a sfermion doublet with mixing (generalization of Drees, Hagiwara,
/// Phys. Rev. D 42 (1990) 1709, as in Heinemeyer, Hollik, Weiglein,
/// Phys. Rept. 425 (2006) 265)
template <class MU, class ZU, class MD, class ZD>
double T_sfermions(double nc, const MU& mu, const ZU& zu, const MD& md,
                   const ZD& zd)
{
   double sum = 0.;
   for (int i = 0; i < mu.size(); ++i) {
      for (int j = 0; j < md.size(); ++j) {
         sum += left_overlap2(zu, i, zd, j) * F0(sqr(mu(i)), sqr(md(j)));
      }
   }
   for (int i = 0; i < mu.size(); ++i) {
      for (int j = i + 1; j < mu.size(); ++j) {
         sum -= left_overlap2(zu, i, zu, j) * F0(sqr(mu(i)), sqr(mu(j)));
      }
   }
   for (int i = 0; i < md.size(); ++i) {
      for (int j = i + 1; j < md.size(); ++j) {
         sum -= left_overlap2(zd, i, zd, j) * F0(sqr(md(i)), sqr(md(j)));
      }
   }
   return nc * sum;
}

double T_sfermions(const MSSM_mass_eigenstates& m)
{
   const double mw = m.get_MVWm(), mz = m.get_MVZ();
   const double sw2 = 1. - sqr(mw / mz);
   const double sum =
      T_sfermions(3., m.get_MSu(), m.get_ZU(), m.get_MSd(), m.get_ZD()) +
      T_sfermions(1., m.get_MSv(), m.get_ZV(), m.get_MSe(), m.get_ZE());
   return sum / (16. * Pi * sw2 * sqr(mw));
}

const Soft_masses light{2000., 500., 400.,  700., 2000., 2000.,
                        300.,  250., 1200., 300., 200.};
const Soft_masses heavy{6000., 6000., 6000., 6000., 6000., 6000.,
                        6000., 6000., 0.,    0.,    0.};

} // anonymous namespace

// the sfermions only enter the self-energies, so the difference
// between two points with different sfermions is the sfermion
// contribution
BOOST_AUTO_TEST_CASE(test_sfermion_T)
{
   const double tol = set_loop_library();
   softsusy::QedQcd qedqcd;

   const auto m1 = make_model(light);
   const auto m2 = make_model(heavy);

   const auto r1 =
      MSSM_oblique_parameters::calculate_oblique_parameters(m1, qedqcd);
   const auto r2 =
      MSSM_oblique_parameters::calculate_oblique_parameters(m2, qedqcd);

   const double T1 = T_sfermions(m1), T2 = T_sfermions(m2);

   BOOST_TEST_MESSAGE("light sfermions: S = " << r1.S << ", T = " << r1.T
                                              << ", U = " << r1.U
                                              << ", T(sfermions) = " << T1);
   BOOST_TEST_MESSAGE("heavy sfermions: S = " << r2.S << ", T = " << r2.T
                                              << ", U = " << r2.U
                                              << ", T(sfermions) = " << T2);

   BOOST_CHECK_CLOSE_FRACTION(r1.T - r2.T, T1 - T2, 100. * tol);
}

// all SUSY particles and the heavy Higgs bosons at 6 TeV
BOOST_AUTO_TEST_CASE(test_decoupling)
{
   const double tol = set_loop_library();
   softsusy::QedQcd qedqcd;

   auto m = make_model(heavy);
   m.set_MassB(6000.);
   m.set_MassWB(6000.);
   m.set_mHd2(sqr(6000.));
   m.set_mHu2(-sqr(5000.));
   m.solve_ewsb_tree_level();
   m.calculate_DRbar_masses();

   const auto r =
      MSSM_oblique_parameters::calculate_oblique_parameters(m, qedqcd);

   BOOST_TEST_MESSAGE("decoupling: S = " << r.S << ", T = " << r.T
                                         << ", U = " << r.U);

   BOOST_CHECK_SMALL(r.S, 1e-3);
   BOOST_CHECK_SMALL(r.T, 1e-3);
   BOOST_CHECK_SMALL(r.U, 1e-4);
}

// UV finiteness: the result does not depend on the renormalization scale
BOOST_AUTO_TEST_CASE(test_scale_independence)
{
   const double tol = set_loop_library();
   softsusy::QedQcd qedqcd;

   const auto m1 = make_model(light);
   auto m2 = m1;
   m2.set_scale(91.);

   const auto r1 =
      MSSM_oblique_parameters::calculate_oblique_parameters(m1, qedqcd);
   const auto r2 =
      MSSM_oblique_parameters::calculate_oblique_parameters(m2, qedqcd);

   BOOST_CHECK_CLOSE_FRACTION(r1.S, r2.S, tol);
   BOOST_CHECK_CLOSE_FRACTION(r1.T, r2.T, tol);
   BOOST_CHECK_CLOSE_FRACTION(r1.U, r2.U, tol);
}
