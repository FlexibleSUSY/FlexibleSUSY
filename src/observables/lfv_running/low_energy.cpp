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

#include "observables/lfv_running/low_energy.hpp"

#include "lowe.h"
#include "observables/lfv_running/running.hpp"
#include "observables/lfv_running/wet_adm.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace flexiblesusy::lfv_running
{

softsusy::QedQcd initialize_running(const softsusy::QedQcd& qedqcd)
{
   softsusy::QedQcd q(qedqcd);
   q.to(q.displayPoleMZ());
   return q;
}

namespace
{

/// scale below which softsusy::QedQcd keeps m_u, m_d and m_s fixed
/// (they are defined at 2 GeV, see QedQcd::massBeta)
constexpr double light_quark_mass_scale = 2.;

/**
 * m(scale)/m(light_quark_mass_scale) of the u, d and s quarks (MS-bar)
 * with 3 flavours, from the mass c function to three loops
 * [Chetyrkin, hep-ph/9703278], as QedQcd runs the masses above
 * 2 GeV
 */
double light_quark_mass_ratio(double alpha_s, double alpha_s_2GeV)
{
   const auto c = [](double alpha) {
      const double x = alpha / std::numbers::pi;
      return std::pow(x, 4. / 9.) * (1. + x * (0.895062 + x * 1.37143));
   };
   return c(alpha_s) / c(alpha_s_2GeV);
}

} // anonymous namespace

Parameters get_parameters(const softsusy::QedQcd& qedqcd, double scale)
{
   softsusy::QedQcd q(qedqcd);
   q.run_to(scale);

   Parameters p;
   p.alpha_s = q.displayAlpha(softsusy::ALPHAS);
   p.alpha_e = qedqcd.displayAlphaEmInput();
   p.m_u = q.displayMass(softsusy::mUp);
   p.m_d = q.displayMass(softsusy::mDown);
   p.m_s = q.displayMass(softsusy::mStrange);
   p.m_c = q.displayMass(softsusy::mCharm);
   p.m_b = q.displayMass(softsusy::mBottom);
   p.m_e = qedqcd.displayPoleMel();
   p.m_mu = qedqcd.displayPoleMmuon();
   p.m_tau = qedqcd.displayPoleMtau();

   if (scale < light_quark_mass_scale) {
      softsusy::QedQcd q2(qedqcd);
      q2.run_to(light_quark_mass_scale);
      const double r =
         light_quark_mass_ratio(p.alpha_s, q2.displayAlpha(softsusy::ALPHAS));
      p.m_u = r * q2.displayMass(softsusy::mUp);
      p.m_d = r * q2.displayMass(softsusy::mDown);
      p.m_s = r * q2.displayMass(softsusy::mStrange);
   }

   return p;
}

double get_alpha_em(const softsusy::QedQcd& qedqcd, double scale)
{
   softsusy::QedQcd q = initialize_running(qedqcd);
   q.run_to(std::max(scale, qcd_scale_min));
   const double alpha = q.displayAlpha(softsusy::ALPHA);

   if (scale >= qcd_scale_min) {
      return alpha;
   }

   // below qcd_scale_min: one-loop running with the electron and the muon
   // (above its mass), d(1/alpha)/dlog(mu) = -2/(3 pi) per lepton
   double inv_alpha = 1. / alpha;
   for (const double m : {qedqcd.displayPoleMel(), qedqcd.displayPoleMmuon()}) {
      if (m < qcd_scale_min) {
         inv_alpha -= 2. / (3. * std::numbers::pi) *
                      std::log(std::max(scale, m) / qcd_scale_min);
      }
   }
   return 1. / inv_alpha;
}

Coefficients run_to_lepton_mass(Sector sector, const Coefficients& c,
                                double scale_in, double mass,
                                const softsusy::QedQcd& qedqcd, QED_log qed_log)
{
   const Thresholds thresholds{};
   const double low = std::max(mass, qcd_scale_min);
   const softsusy::QedQcd q = initialize_running(qedqcd);

   if (scale_in <= low) {
      return run_qed_leptonic(sector, c, scale_in, mass,
                              get_parameters(q, scale_in));
   }

   const int f_out = low > thresholds.m_c ? 4 : 3;
   const auto parameters = [&q](double scale, int /* f */) {
      return get_parameters(q, scale);
   };

   Coefficients result =
      run(sector, c, scale_in, low, f_out, parameters, thresholds, qed_log);

   if (mass < low) {
      result =
         run_qed_leptonic(sector, result, low, mass, get_parameters(q, low));
   }

   return result;
}

Conversion_coefficients run_to_conversion_scale(const Coefficients& c,
                                                double scale_in,
                                                const softsusy::QedQcd& qedqcd,
                                                QED_log qed_log)
{
   const Thresholds thresholds{};
   const softsusy::QedQcd q = initialize_running(qedqcd);
   const auto parameters = [&q](double scale, int /* f */) {
      return get_parameters(q, scale);
   };

   Conversion_coefficients result;
   double scale = scale_in;

   // runs down to target in the theory with f flavours, if target is below
   const auto step = [&](const Coefficients& in, double target, int f) {
      if (scale <= target) {
         return in;
      }
      Coefficients out = run(Sector::mue, in, scale, target, f, parameters,
                             thresholds, qed_log);
      scale = target;
      return out;
   };

   result.at_m_b = step(c, thresholds.m_b, 5);
   result.p_m_b = parameters(scale, 5);
   result.at_m_c = step(result.at_m_b, thresholds.m_c, 4);
   result.p_m_c = parameters(scale, 4);
   result.low = step(result.at_m_c, conversion_scale, 3);
   result.p_low = parameters(scale, 3);

   return result;
}

} // namespace flexiblesusy::lfv_running
