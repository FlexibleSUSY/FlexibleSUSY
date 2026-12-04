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
#define BOOST_TEST_MODULE test_THDMII_oblique_parameters

#include <boost/test/unit_test.hpp>

#include "THDMII_mass_eigenstates.hpp"
#include "observables/THDMII_oblique_parameters.hpp"

#include "config.h"
#include "loop_libraries/loop_library.hpp"
#include "lowe.h"
#include "oblique_parameters.hpp"

#include <cmath>
#include <algorithm>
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

// ===== Grimus, Lavoura, Ogreid, Osland, Nucl. Phys. B 801 (2008) 81 =====

double F(double I, double J)
{
   if (std::abs(I - J) < 1e-12 * (I + J)) {
      return 0.;
   }
   return 0.5 * (I + J) - I * J / (I - J) * std::log(I / J);
}

double f(double t, double r)
{
   if (r > 0.) {
      const double sr = std::sqrt(r);
      return sr * std::log(std::abs((t - sr) / (t + sr)));
   }
   if (r == 0.) {
      return 0.;
   }
   const double sr = std::sqrt(-r);
   return 2. * sr * std::atan(sr / t);
}

double G(double I, double J, double Q)
{
   const double t = I + J - Q;
   const double r = sqr(Q) - 2. * Q * (I + J) + sqr(I - J);
   const double lnterm =
      std::abs(I - J) < 1e-10 * (I + J)
         ? 3. / Q * 2. * I
         : 3. / Q *
              ((sqr(I) + sqr(J)) / (I - J) - (sqr(I) - sqr(J)) / Q +
               std::pow(I - J, 3) / (3. * sqr(Q))) *
              std::log(I / J);
   return -16. / 3. + 5. * (I + J) / Q - 2. * sqr(I - J) / sqr(Q) + lnterm +
          r / std::pow(Q, 3) * f(t, r);
}

double Gtilde(double I, double J, double Q)
{
   const double t = I + J - Q;
   const double r = sqr(Q) - 2. * Q * (I + J) + sqr(I - J);
   return -2. + ((I - J) / Q - (I + J) / (I - J)) * std::log(I / J) +
          f(t, r) / Q;
}

double Ghat(double I, double Q) { return G(I, Q, Q) + 12. * Gtilde(I, Q, Q); }

struct THDM_spectrum {
   double g{}, sw2{}, mW{}, mZ{};
   std::array<double, 2> mh{}, kappa2{}; ///< CP-even masses, (g_hZZ/g_hZZ^SM)^2
   double mA{}, mHp{}, mh_ref{};
};

/// S, T, U of the CP-conserving 2HDM, eqs. (28), (30), (31)
oblique_parameters::Oblique_parameters grimus(const THDM_spectrum& s)
{
   const double cw2 = 1. - s.sw2;
   const double alpha = sqr(s.g) * s.sw2 / (4. * Pi);
   const double mW2 = sqr(s.mW), mZ2 = sqr(s.mZ);
   const double mA2 = sqr(s.mA), mp2 = sqr(s.mHp), mr2 = sqr(s.mh_ref);

   double Tb = F(mp2, mA2) - 3. * (F(mZ2, mr2) - F(mW2, mr2));
   double Sb = sqr(2. * s.sw2 - 1.) * G(mp2, mp2, mZ2) - 2. * std::log(mp2) +
               std::log(mA2) - std::log(mr2);
   double Ub = G(mp2, mA2, mW2) - sqr(2. * s.sw2 - 1.) * G(mp2, mp2, mZ2) -
               Ghat(mr2, mW2) + Ghat(mr2, mZ2);

   for (int b = 0; b < 2; ++b) {
      const double m2 = sqr(s.mh[b]), k = s.kappa2[b];
      Tb += (1. - k) * F(mp2, m2) - (1. - k) * F(m2, mA2) +
            3. * k * (F(mZ2, m2) - F(mW2, m2));
      Sb += (1. - k) * G(m2, mA2, mZ2) + std::log(m2) +
            k * (Ghat(m2, mZ2) - Ghat(mr2, mZ2));
      Ub += (1. - k) * G(mp2, m2, mW2) - (1. - k) * G(m2, mA2, mZ2) +
            k * (Ghat(m2, mW2) - Ghat(m2, mZ2));
   }

   Tb *= sqr(s.g) / (64. * sqr(Pi) * mW2);
   Sb *= sqr(s.g) / (384. * sqr(Pi) * cw2);
   Ub *= sqr(s.g) / (384. * sqr(Pi));

   return {Sb * 4. * s.sw2 * cw2 / alpha, Tb / alpha, Ub * 4. * s.sw2 / alpha};
}

// ===== FlexibleSUSY =====

THDMII_mass_eigenstates make_model(double tb, double M122,
                                   const std::array<double, 5>& lambda)
{
   const double v = 246.;
   const double v1 = v / std::sqrt(1. + sqr(tb));
   const double v2 = v1 * tb;

   THDMII_mass_eigenstates m;
   m.set_scale(173.);
   m.set_loops(1);
   m.set_g1(0.358 / std::sqrt(0.6));
   m.set_g2(0.648);
   m.set_g3(1.166);

   Eigen::Matrix<double, 3, 3> Yu = Eigen::Matrix<double, 3, 3>::Zero();
   Eigen::Matrix<double, 3, 3> Yd = Eigen::Matrix<double, 3, 3>::Zero();
   Eigen::Matrix<double, 3, 3> Ye = Eigen::Matrix<double, 3, 3>::Zero();
   const std::array<double, 3> mu{0.0013, 0.62, 163.}, md{0.0028, 0.055, 2.8},
      me{0.000511, 0.105, 1.77};
   for (int i = 0; i < 3; ++i) {
      Yu(i, i) = std::sqrt(2.) * mu[i] / v2;
      Yd(i, i) = std::sqrt(2.) * md[i] / v1;
      Ye(i, i) = std::sqrt(2.) * me[i] / v1;
   }
   m.set_Yu(Yu);
   m.set_Yd(Yd);
   m.set_Ye(Ye);
   m.set_Lambda1(lambda[0]);
   m.set_Lambda2(lambda[1]);
   m.set_Lambda3(lambda[2]);
   m.set_Lambda4(lambda[3]);
   m.set_Lambda5(lambda[4]);
   m.set_Lambda6(0.);
   m.set_Lambda7(0.);
   m.set_M122(M122);
   m.set_v1(v1);
   m.set_v2(v2);
   m.solve_ewsb_tree_level();
   m.calculate_DRbar_masses();
   m.reorder_DRbar_masses(); // Goldstone bosons first

   BOOST_REQUIRE(!m.get_problems().have_problem());

   return m;
}

THDM_spectrum make_spectrum(const THDMII_mass_eigenstates& m)
{
   THDM_spectrum s;
   s.mW = m.get_MVWm();
   s.mZ = m.get_MVZ();
   s.sw2 = 1. - sqr(s.mW / s.mZ);
   s.g = m.get_g2();
   const double v = std::sqrt(sqr(m.get_v1()) + sqr(m.get_v2()));
   for (int i = 0; i < 2; ++i) {
      s.mh[i] = m.get_Mhh(i);
      s.kappa2[i] =
         sqr((m.get_v1() * m.get_ZH(i, 0) + m.get_v2() * m.get_ZH(i, 1)) / v);
   }
   s.mA = m.get_MAh(1);
   s.mHp = m.get_MHm(1);
   s.mh_ref = s.kappa2[0] > s.kappa2[1] ? s.mh[0] : s.mh[1];
   return s;
}

/// new physics part of the self-energies in the PDG sign convention
struct Delta_self_energies {
   explicit Delta_self_energies(const THDMII_mass_eigenstates& m_)
      : m(m_), sm(THDMII_oblique_parameters::make_sm_reference(m_)),
        sign(THDMII_oblique_parameters::photon_z_sign(m_))
   {
   }
   double zz(double p) const
   {
      return -(std::real(m.self_energy_VZ_1loop(p)) -
               oblique_parameters::sm_self_energy_zz(sm, p));
   }
   double ww(double p) const
   {
      return -(std::real(m.self_energy_VWm_1loop(p)) -
               oblique_parameters::sm_self_energy_ww(sm, p));
   }
   double aa(double p) const
   {
      return -(std::real(m.self_energy_VP_1loop(p)) -
               oblique_parameters::sm_self_energy_aa(sm, p));
   }
   double az(double p) const
   {
      return -(sign * std::real(m.self_energy_VPVZ_1loop(p)) -
               oblique_parameters::sm_self_energy_az(sm, p));
   }
   const THDMII_mass_eigenstates& m;
   oblique_parameters::SM_reference sm;
   double sign{};
};

/// S, T, U with derivatives at q^2 = 0 for A_gg and A_gZ, Grimus et al. eqs.
/// (1)-(3)
oblique_parameters::Oblique_parameters
stu_maksymyk(const THDMII_mass_eigenstates& m)
{
   const Delta_self_energies d(m);
   const double mz = m.get_MVZ(), mw = m.get_MVWm();
   const double cw2 = sqr(mw / mz), sw2 = 1. - cw2, sw = std::sqrt(sw2),
                cw = std::sqrt(cw2);
   const double alpha = sqr(d.sm.e) / (4. * Pi);
   const double h = 0.1; // momentum for the derivatives at q^2 = 0
   const double daa = (d.aa(h) - d.aa(0.)) / sqr(h);
   const double daz = (d.az(h) - d.az(0.)) / sqr(h);
   const double dzz = (d.zz(mz) - d.zz(0.)) / sqr(mz);
   const double dww = (d.ww(mw) - d.ww(0.)) / sqr(mw);

   oblique_parameters::Oblique_parameters r;
   r.T = (d.ww(0.) / sqr(mw) - d.zz(0.) / sqr(mz)) / alpha;
   r.S = 4. * sw2 * cw2 / alpha * (dzz - daa - (cw2 - sw2) / (sw * cw) * daz);
   r.U = 4. * sw2 / alpha * (dww - cw2 * dzz - sw2 * daa - 2. * sw * cw * daz);
   return r;
}

/// S, T, U in the PDG definition from the self-energies
oblique_parameters::Oblique_parameters stu_pdg(const THDMII_mass_eigenstates& m,
                                               double mz_ext, double mw_ext)
{
   const Delta_self_energies d(m);
   const double mz = m.get_MVZ(), mw = m.get_MVWm();
   const double cw2 = sqr(mw / mz), sw2 = 1. - cw2, sw = std::sqrt(sw2),
                cw = std::sqrt(cw2);
   const double alpha = sqr(d.sm.e) / (4. * Pi);
   const double mz2 = sqr(mz_ext), mw2 = sqr(mw_ext);
   const double dzz = (d.zz(mz_ext) - d.zz(0.)) / mz2;
   const double dww = (d.ww(mw_ext) - d.ww(0.)) / mw2;

   oblique_parameters::Oblique_parameters r;
   r.T = (d.ww(0.) / sqr(mw) - d.zz(0.) / sqr(mz)) / alpha;
   r.S =
      4. * sw2 * cw2 / alpha *
      (dzz - (cw2 - sw2) / (sw * cw) * d.az(mz_ext) / mz2 - d.aa(mz_ext) / mz2);
   r.U = 4. * sw2 / alpha *
         (dww - cw2 * dzz - 2. * sw * cw * d.az(mz_ext) / mz2 -
          sw2 * d.aa(mz_ext) / mz2);
   return r;
}

struct Point {
   double tb, M122;
   std::array<double, 5> lambda;
};

const std::array<Point, 4> points{{
   {10., 15800., {1.30, 0.12, 6.03, -3.22, -1.49}},
   {2., 40000., {0.5, 0.26, 2.0, 1.0, -2.0}},
   {5., 5000., {2.0, 0.26, 1.0, -0.5, 0.3}},
   {1.5, 90000., {1.0, 0.50, 3.0, -1.0, 0.5}},
}};

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_grimus_et_al)
{
   const double tol = set_loop_library();

   for (const auto& p : points) {
      const auto m = make_model(p.tb, p.M122, p.lambda);
      const auto s = make_spectrum(m);
      const auto ref = grimus(s);
      const auto fs = stu_maksymyk(m);

      BOOST_TEST_MESSAGE("mh = " << s.mh[0] << ", mH = " << s.mh[1]
                                 << ", mA = " << s.mA << ", mH+ = " << s.mHp
                                 << ", kappa_h^2 = " << s.kappa2[0]);
      BOOST_TEST_MESSAGE("FS:     S = " << fs.S << ", T = " << fs.T
                                        << ", U = " << fs.U);
      BOOST_TEST_MESSAGE("Grimus: S = " << ref.S << ", T = " << ref.T
                                        << ", U = " << ref.U);

      BOOST_CHECK_CLOSE_FRACTION(fs.T, ref.T, 10. * tol);
      BOOST_CHECK_CLOSE_FRACTION(fs.S, ref.S, std::max(1e-5, tol));
      BOOST_CHECK_SMALL(fs.U - ref.U, 1e-6);
   }
}

BOOST_AUTO_TEST_CASE(test_observable)
{
   const double tol = set_loop_library();

   softsusy::QedQcd qedqcd;

   for (const auto& p : points) {
      const auto m = make_model(p.tb, p.M122, p.lambda);
      const auto obs =
         THDMII_oblique_parameters::calculate_oblique_parameters(m, qedqcd);
      const auto pdg =
         stu_pdg(m, qedqcd.displayPoleMZ(), qedqcd.displayPoleMW());

      BOOST_TEST_MESSAGE("PDG:    S = " << obs.S << ", T = " << obs.T
                                        << ", U = " << obs.U);

      BOOST_CHECK_CLOSE_FRACTION(obs.S, pdg.S, 1e-10);
      BOOST_CHECK_CLOSE_FRACTION(obs.T, pdg.T, 1e-10);
      BOOST_CHECK_CLOSE_FRACTION(obs.U, pdg.U, 1e-10);

      // UV finiteness: no dependence on the renormalization scale
      auto m2 = m;
      m2.set_scale(1000.);
      const auto obs2 =
         THDMII_oblique_parameters::calculate_oblique_parameters(m2, qedqcd);
      BOOST_CHECK_CLOSE_FRACTION(obs.S, obs2.S, tol);
      BOOST_CHECK_CLOSE_FRACTION(obs.T, obs2.T, tol);
      BOOST_CHECK_CLOSE_FRACTION(obs.U, obs2.U, tol);
   }
}
