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

#include "ffv_dipole_exact.hpp"
#include "logger.hpp"

#include <gsl/gsl_errno.h>
#include <gsl/gsl_integration.h>
#include <gsl/gsl_math.h>

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <memory>

namespace flexiblesusy
{
namespace ffv_loop_functions
{
namespace exact_dipole
{

namespace
{

/// squared masses of the denominator
/// Delta = (1-z) ma2 + z mb2 - z (x mj2 + y mi2)
struct Masses {
   double ma2{};
   double mb2{};
   double mj2{};
   double mi2{};
};

/// integrals over t in [0,1] of 1/(alpha - beta t) and t/(alpha - beta t)
struct T_integrals {
   double t0{};
   double t1{};
};

/**
 * With x = (1-z) t, y = (1-z) (1-t) the denominator is linear in t,
 * Delta = alpha - beta t, and the t integral is done analytically.
 * Below threshold alpha > 0 and alpha - beta > 0 for z in (0,1).
 */
T_integrals t_integrals(const Masses& m, double z)
{
   const double omz = 1. - z;
   const double alpha = omz * m.ma2 + z * m.mb2 - z * omz * m.mi2;
   const double beta = z * omz * (m.mj2 - m.mi2);
   const double rho = beta / alpha;

   if (std::abs(rho) < 0.25) {
      // series in rho: t0 = 1/alpha sum_n rho^n/(n+1),
      // t1 = 1/alpha sum_n rho^n/(n+2)
      double s0 = 0., s1 = 0., rho_n = 1.;
      for (int n = 0; n < 60; ++n) {
         const double d0 = rho_n / (n + 1);
         s0 += d0;
         s1 += rho_n / (n + 2);
         if (std::abs(d0) <= 1e-17 * std::abs(s0)) {
            break;
         }
         rho_n *= rho;
      }
      return {s0 / alpha, s1 / alpha};
   }

   const double t0 = -std::log1p(-rho) / beta;
   return {t0, (alpha * t0 - 1.) / beta};
}

enum class Weight { zx, zy, z, one_minus_z };

struct Integrand_parameters {
   Masses masses;
   Weight weight{Weight::z};
};

/// integrand in z, including the Jacobian (1-z) of x, y -> z, t
double integrand(double z, void* params)
{
   const auto* p = static_cast<const Integrand_parameters*>(params);
   const auto t = t_integrals(p->masses, z);
   const double omz = 1. - z;

   switch (p->weight) {
   case Weight::zx:
      return omz * omz * z * t.t1;
   case Weight::zy:
      return omz * omz * z * (t.t0 - t.t1);
   case Weight::z:
      return omz * z * t.t0;
   case Weight::one_minus_z:
      return omz * omz * t.t0;
   }

   return 0.;
}

double integrate(const Masses& masses, Weight weight)
{
   constexpr std::size_t limit = 1000;
   constexpr double epsrel = 1e-10;

   Integrand_parameters params{masses, weight};
   gsl_function f;
   f.function = &integrand;
   f.params = &params;

   const std::unique_ptr<gsl_integration_workspace,
                         decltype(&gsl_integration_workspace_free)>
      workspace(gsl_integration_workspace_alloc(limit),
                gsl_integration_workspace_free);

   double result = 0., abserr = 0.;
   gsl_error_handler_t* error_handler = gsl_set_error_handler_off();
   const int status =
      gsl_integration_qag(&f, 0., 1., 0., epsrel, limit, GSL_INTEG_GAUSS21,
                          workspace.get(), &result, &abserr);
   gsl_set_error_handler(error_handler);

   if (status != GSL_SUCCESS) {
      WARNING("exact FFV dipole form factor: integration over Feynman"
              " parameters did not converge: "
              << gsl_strerror(status) << " (result = " << result
              << ", estimated error = " << abserr << ")");
   }

   return result;
}

void warn_untested(const char* topology, double mj, double mi, double mF,
                   double mB)
{
   WARNING("FFV dipole form factor ("
           << topology << " diagram): the loop particles (mF = " << mF
           << ", mB = " << mB
           << ") are light compared to the external fermions (mj = " << mj
           << ", mi = " << mi
           << "), so the exact dependence on the external masses is used."
              " This contribution is not tested in this regime.");
}

} // anonymous namespace

bool use_exact(double mj, double mi, double mF, double mB)
{
   const double m_ext = std::max(std::abs(mj), std::abs(mi));
   const double m_loop = std::max(std::abs(mF), std::abs(mB));

   if (!(m_ext * m_ext > light_ratio * m_loop * m_loop)) {
      return false;
   }

   if (m_ext >= std::abs(mF) + std::abs(mB)) {
      WARNING("FFV dipole form factor: the loop particles (mF = "
              << mF << ", mB = " << mB
              << ") are light compared to the external fermions (mj = " << mj
              << ", mi = " << mi
              << "), but the diagram is above threshold, which is not"
                 " implemented. The expansion in the external masses is"
                 " used outside its range of validity.");
      return false;
   }

   return true;
}

bool use_exact(const Couplings& a, const Couplings& b, double mj, double mi,
               double mF, double mB)
{
   const auto vanish = [](const Couplings& c) {
      return c[0] == 0. && c[1] == 0.;
   };

   if (vanish(a) || vanish(b)) {
      return false;
   }

   return use_exact(mj, mi, mF, mB);
}

Integrals integrals(double ma, double mb, double mj, double mi)
{
   const Masses masses{ma * ma, mb * mb, mj * mj, mi * mi};

   Integrals res;
   res.zx = integrate(masses, Weight::zx);
   res.zy = integrate(masses, Weight::zy);
   res.z = integrate(masses, Weight::z);
   // diverges for ma = 0, where it is multiplied by mF = ma = 0
   res.one_minus_z = ma != 0. ? integrate(masses, Weight::one_minus_z) : 0.;

   return res;
}

Form_factors A2_SSF(const Couplings& a, const Couplings& b, double mj,
                    double mi, double mF, double mS)
{
   warn_untested("SSF", mj, mi, mF, mS);

   const auto [aL, aR] = a;
   const auto [bL, bR] = b;
   const auto I = integrals(mS, mF, mj, mi);

   return {-2. * (bL * aR * I.zx + mi / mj * bR * aL * I.zy +
                  mF / mj * bL * aL * I.z),
           -2. * (bR * aL * I.zx + mi / mj * bL * aR * I.zy +
                  mF / mj * bR * aR * I.z)};
}

Form_factors A2_FFS(const Couplings& a, const Couplings& b, double mj,
                    double mi, double mF, double mS)
{
   warn_untested("FFS", mj, mi, mF, mS);

   const auto [aL, aR] = a;
   const auto [bL, bR] = b;
   const auto I = integrals(mF, mS, mj, mi);

   return {-2. * (bL * aR * I.zx + mi / mj * bR * aL * I.zy +
                  mF / mj * bL * aL * I.one_minus_z),
           -2. * (bR * aL * I.zx + mi / mj * bL * aR * I.zy +
                  mF / mj * bR * aR * I.one_minus_z)};
}

Form_factors A2_FFV(const Couplings& a, const Couplings& b, double mj,
                    double mi, double mF, double mV)
{
   warn_untested("FFV", mj, mi, mF, mV);

   const auto [aL, aR] = a;
   const auto [bL, bR] = b;
   const auto I = integrals(mF, mV, mj, mi);

   return {4. * (bR * aR * (I.z - I.zx) + mi / mj * bL * aL * (I.z - I.zy)) -
              8. * mF / mj * bR * aL * I.z,
           4. * (bL * aL * (I.z - I.zx) + mi / mj * bR * aR * (I.z - I.zy)) -
              8. * mF / mj * bL * aR * I.z};
}

} // namespace exact_dipole
} // namespace ffv_loop_functions
} // namespace flexiblesusy
