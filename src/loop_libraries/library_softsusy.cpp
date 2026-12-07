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

#include "library_softsusy.hpp"
#include "numerics.h"

#include <cmath>
#include <complex>
#include <limits>

#define NAN_Q std::numeric_limits<double>::quiet_NaN()
#define UNDEFINED(R, ARGS, NAME)                                               \
   std::complex<double> Softsusy::NAME ARGS noexcept { return {NAN_Q, NAN_Q}; }

namespace flexiblesusy
{
namespace looplibrary
{

namespace
{

/// masses below this value are treated as zero (as in softsusy::c0 and d0)
constexpr double zero_mass = 1e-11;

/**
 * C0 at zero momenta with two massless lines and one line of squared
 * mass M2, IR divergent.  In dimensional regularization with the IR
 * and UV scales equal to Q, as COLLIER uses and consistent with
 * B0(0; 0, 0) = 0:
 * C0(0, 0, M2) = (1 - log(M2/Q2))/M2.
 */
double c0_two_massless(double M2, double q2) noexcept
{
   return (1.0 - std::log(M2 / q2)) / M2;
}

/**
 * C0 at zero momenta.  The IR divergent cases with two or three
 * massless lines are evaluated in dimensional regularization with
 * mu_IR = mu_UV = Q (scaleless integrals vanish), otherwise
 * softsusy::c0() is used.
 */
double c0_zero_momenta(double m12, double m22, double m32, double q2) noexcept
{
   const double ms[] = {m12, m22, m32};
   int nzero = 0;
   double M2 = 0.;
   for (const double m2 : ms) {
      if (std::sqrt(m2) < zero_mass) {
         nzero++;
      } else {
         M2 = m2;
      }
   }

   if (nzero == 3) {
      return 0.;
   }
   if (nzero == 2) {
      return c0_two_massless(M2, q2);
   }

   return softsusy::c0(std::sqrt(m12), std::sqrt(m22), std::sqrt(m32));
}

/**
 * D0 at zero momenta.  The IR divergent cases with two or more
 * massless lines are evaluated in dimensional regularization with
 * mu_IR = mu_UV = Q, from C0 by partial fractions:
 * D0(0, 0, a, b) = (C0(0, 0, a) - C0(0, 0, b))/(a - b),
 * D0(0, 0, 0, a) = C0(0, 0, a)/a (the scaleless C0(0, 0, 0) vanishes),
 * D0(0, 0, 0, 0) = 0.  COLLIER agrees, except for D0(0, 0, 0, a), where
 * it returns 0.  Otherwise softsusy::d0() is used.
 */
double d0_zero_momenta(double m12, double m22, double m32, double m42,
                       double q2) noexcept
{
   const double ms[] = {m12, m22, m32, m42};
   double massive[4] = {};
   int nmassive = 0;
   for (const double m2 : ms) {
      if (std::sqrt(m2) >= zero_mass) {
         massive[nmassive++] = m2;
      }
   }

   if (nmassive == 0) {
      return 0.;
   }
   if (nmassive == 1) {
      return c0_two_massless(massive[0], q2) / massive[0];
   }
   if (nmassive == 2) {
      // (C0(0, 0, a) - C0(0, 0, b))/(a - b), written with
      // log1p(r)/r, r = (a - b)/b, to be stable for a -> b
      const double a = massive[0];
      const double b = massive[1];
      const double r = (a - b) / b;
      const double log1p_r_over_r = r == 0. ? 1. : std::log1p(r) / r;
      return -(1.0 - std::log(b / q2) + log1p_r_over_r) / (a * b);
   }

   return softsusy::d0(std::sqrt(m12), std::sqrt(m22), std::sqrt(m32),
                       std::sqrt(m42));
}

} // anonymous namespace

std::complex<double> Softsusy::A0(A_ARGS) noexcept
{
   const double m2 = m02_in.real();
   const double q2 = scl2_in;

   return {softsusy::rea0(m2, q2), 0.0};
}

std::complex<double> Softsusy::B0(B_ARGS) noexcept
{
   const double p = std::sqrt(p10_in.real());
   const double m1 = std::sqrt(m02_in.real());
   const double m2 = std::sqrt(m12_in.real());
   const double q = std::sqrt(scl2_in);

   return {softsusy::b0(p, m1, m2, q), 0.0};
}

std::complex<double> Softsusy::B1(B_ARGS) noexcept
{
   const double p = std::sqrt(p10_in.real());
   const double m1 = std::sqrt(m02_in.real());
   const double m2 = std::sqrt(m12_in.real());
   const double q = std::sqrt(scl2_in);

   return {(-1) * softsusy::b1(p, m1, m2, q), 0.0};
}

std::complex<double> Softsusy::B00(B_ARGS) noexcept
{
   const double p = std::sqrt(p10_in.real());
   const double m1 = std::sqrt(m02_in.real());
   const double m2 = std::sqrt(m12_in.real());
   const double q = std::sqrt(scl2_in);

   return {softsusy::b22(p, m1, m2, q), 0.0};
}


std::complex<double> Softsusy::DB0(DB_ARGS) noexcept
{
   const double p = p10_in.real();
   const double m1 = m02_in.real();
   const double m2 = m12_in.real();

   return {softsusy::db0(p, m1, m2), 0.0};
}

BOOST_PP_SEQ_FOR_EACH(UNDEFINED, (DB_ARGS), (DB1)(DB00))

std::complex<double> Softsusy::C0(C_ARGS) noexcept
{
   return {
      c0_zero_momenta(m02_in.real(), m12_in.real(), m22_in.real(), scl2_in),
      0.0};
}

std::complex<double> Softsusy::C00(C_ARGS) noexcept
{
   const double m1 = std::sqrt(m02_in.real());
   const double m2 = std::sqrt(m12_in.real());
   const double m3 = std::sqrt(m22_in.real());
   const double q = std::sqrt(scl2_in);

   return {softsusy::c00(m1, m2, m3, q), 0.0};
}

BOOST_PP_SEQ_FOR_EACH(UNDEFINED, (C_ARGS), (C1)(C2)(C11)(C12)(C22))

std::complex<double> Softsusy::D0(D_ARGS) noexcept
{
   return {d0_zero_momenta(m02_in.real(), m12_in.real(), m22_in.real(),
                           m32_in.real(), scl2_in),
           0.0};
}

std::complex<double> Softsusy::D00(D_ARGS) noexcept
{
   const double m1 = std::sqrt(m02_in.real());
   const double m2 = std::sqrt(m12_in.real());
   const double m3 = std::sqrt(m22_in.real());
   const double m4 = std::sqrt(m32_in.real());

   return {softsusy::d27(m1, m2, m3, m4), 0.0};
}

BOOST_PP_SEQ_FOR_EACH(UNDEFINED, (D_ARGS),
                      (D1)(D11)(D12)(D13)(D2)(D22)(D23)(D3)(D33))

void Softsusy::A(Acoeff_t& a, A_ARGS) noexcept
{
   const double m = std::sqrt(m02_in.real());
   const double q = std::sqrt(scl2_in);

   a.at(0) = {softsusy::a0(m, q), 0.0};
}

void Softsusy::DB(DBcoeff_t& db, DB_ARGS) noexcept
{
   const double p = p10_in.real();
   const double m1 = m02_in.real();
   const double m2 = m12_in.real();

   static constexpr std::complex<double> undefined = {NAN_Q, NAN_Q};
   db.at(0) = {softsusy::db0(p, m1, m2), 0.};
   db.at(1) = undefined;
   db.at(2) = undefined;
}

void Softsusy::B(Bcoeff_t& b, B_ARGS) noexcept
{
   const double p = std::sqrt(p10_in.real());
   const double m1 = std::sqrt(m02_in.real());
   const double m2 = std::sqrt(m12_in.real());
   const double q = std::sqrt(scl2_in);

   b.at(0) = {softsusy::b0(p, m1, m2, q), 0.0};
   b.at(1) = {(-1) * softsusy::b1(p, m1, m2, q), 0.0};
   b.at(2) = {softsusy::b22(p, m1, m2, q), 0.0};
}

void Softsusy::C(Ccoeff_t& c, C_ARGS) noexcept
{
   const double m1 = std::sqrt(m02_in.real());
   const double m2 = std::sqrt(m12_in.real());
   const double m3 = std::sqrt(m22_in.real());
   const double q = std::sqrt(scl2_in);
   std::complex<double> undefined = {NAN_Q, NAN_Q};

   c.at(0) = {
      c0_zero_momenta(m02_in.real(), m12_in.real(), m22_in.real(), scl2_in),
      0.0};
   c.at(1) = undefined;
   c.at(2) = undefined;
   c.at(3) = {softsusy::c00(m1, m2, m3, q), 0.0};
   c.at(4) = undefined;
   c.at(5) = undefined;
   c.at(6) = undefined;
}

void Softsusy::D(Dcoeff_t& d, D_ARGS) noexcept
{
   const double m1 = std::sqrt(m02_in.real());
   const double m2 = std::sqrt(m12_in.real());
   const double m3 = std::sqrt(m22_in.real());
   const double m4 = std::sqrt(m32_in.real());
   std::complex<double> undefined = {NAN_Q, NAN_Q};

   d.at(0) = {d0_zero_momenta(m02_in.real(), m12_in.real(), m22_in.real(),
                              m32_in.real(), scl2_in),
              0.0};
   d.at(1) = undefined;
   d.at(2) = undefined;
   d.at(3) = undefined;
   d.at(4) = {softsusy::d27(m1, m2, m3, m4), 0.0};
   d.at(5) = undefined;
   d.at(6) = undefined;
   d.at(7) = undefined;
   d.at(8) = undefined;
   d.at(9) = undefined;
   d.at(10) = undefined;
}

} // namespace looplibrary
} // namespace flexiblesusy
