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

#include "neutron_edm.hpp"
#include "lowe.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <numbers>
#include <vector>

/**
 * @file neutron_edm.cpp
 *
 * Neutron EDM from the electric and chromo-electric dipole moments of
 * the light quarks.
 *
 * QCD running at leading order, see e.g. Degrassi, Franco, Marchetti,
 * Silvestrini [hep-ph/0510137]: with the masses factored out the
 * dipole operators run as the b -> s gamma operators O7, O8
 * (gamma_77 = 32/3, gamma_88 = 28/3, gamma_87 = 32/3 Q_q).  Without
 * the masses (gamma_m = 8) the anomalous dimensions of d_q and cd_q
 * are gamma_e = 8/3, gamma_c = 4/3, and cd_q mixes into d_q with
 * gamma_ce = 32/3 Q_q:
 *
 *    mu d(d_q)/d(mu)  = alpha_s/(4 Pi) (gamma_e d_q + gamma_ce cd_q)
 *    mu d(cd_q)/d(mu) = alpha_s/(4 Pi) gamma_c cd_q
 *
 * Hadronic matrix elements:
 *
 * - quark EDMs: tensor charges of the proton from lattice QCD at 2 GeV
 *   (MS-bar), FLAG 2019/2021 average of PNDME [1808.07597]:
 *   g_T^u = 0.784(30), g_T^d = -0.204(15), g_T^s = -0.0027(16); the
 *   neutron follows by exchanging u and d.
 *
 * - quark chromo-EDMs: QCD sum rules with the Peccei-Quinn mechanism,
 *   Pospelov, Ritz [hep-ph/0010037], eq. (25), at 1 GeV:
 *   d_n = (1 +- 0.5) 1.1 e (cd_d + 0.5 cd_u); the strange chromo-EDM
 *   cancels with the Peccei-Quinn mechanism.
 *
 * Not included: the Weinberg operator and CP-odd four-quark operators.
 */

namespace flexiblesusy
{
namespace neutron_edm
{

namespace
{

// tensor charges of the proton at 2 GeV (MS-bar)
constexpr double gT_u = 0.784;
constexpr double gT_d = -0.204;
constexpr double gT_s = -0.0027;

// QCD sum rule coefficients of the chromo-EDMs at 1 GeV
constexpr double sum_rule_cd_d = 1.1;
constexpr double sum_rule_cd_u = 0.55;

constexpr double Q_u = 2. / 3.;
constexpr double Q_d = -1. / 3.;

// anomalous dimensions of the EDM, the chromo-EDM and the mixing
// (divided by the quark charge)
constexpr double gamma_e = 8. / 3.;
constexpr double gamma_c = 4. / 3.;
constexpr double gamma_ce = 32. / 3.;

struct Thresholds {
   double mc{}, mb{}, mt{};
};

Thresholds get_thresholds(const softsusy::QedQcd& qedqcd)
{
   return {qedqcd.displayMcMc(), qedqcd.displayMbMb(), qedqcd.displayPoleMt()};
}

int number_of_flavours(double scale, const Thresholds& th)
{
   return 3 + static_cast<int>(scale > th.mc) +
          static_cast<int>(scale > th.mb) + static_cast<int>(scale > th.mt);
}

double beta0(int nf) { return 11. - 2. * nf / 3.; }

/// one-loop running of alpha_s from scale_from to scale_to with nf flavours
double run_alpha_s(double alpha_s, double scale_from, double scale_to, int nf)
{
   return 1. / (1. / alpha_s + beta0(nf) / (2 * std::numbers::pi) *
                                  std::log(scale_to / scale_from));
}

/// scales of the flavour thresholds strictly between the two scales,
/// ordered from scale_from to scale_to, including both end points
std::vector<double> scales_between(double scale_from, double scale_to,
                                   const Thresholds& th)
{
   std::vector<double> scales{scale_from};
   std::vector<double> ths{th.mc, th.mb, th.mt};
   const double lo = std::min(scale_from, scale_to);
   const double hi = std::max(scale_from, scale_to);

   ths.erase(std::remove_if(ths.begin(), ths.end(),
                            [lo, hi](double m) { return m <= lo || m >= hi; }),
             ths.end());

   if (scale_from > scale_to) {
      std::sort(ths.begin(), ths.end(), std::greater<>());
   } else {
      std::sort(ths.begin(), ths.end());
   }

   scales.insert(scales.end(), ths.begin(), ths.end());
   scales.push_back(scale_to);

   return scales;
}

/// evolution factors eta^(gamma/(2 beta0)) of the EDM and the chromo-EDM
/// over one interval without thresholds, eta = alpha_s(from)/alpha_s(to)
struct Evolution {
   double eta_e{};
   double eta_c{};
};

Evolution make_evolution(double eta, int nf)
{
   return {std::pow(eta, gamma_e / (2 * beta0(nf))),
           std::pow(eta, gamma_c / (2 * beta0(nf)))};
}

/// EDM and chromo-EDM of one quark
struct Dipole {
   double d{};
   double cd{};
};

/// running of the dipoles of a quark with charge Q over one interval
Dipole run_interval(const Dipole& dip, const Evolution& ev, double Q)
{
   return {ev.eta_e * dip.d + Q * gamma_ce / (gamma_c - gamma_e) *
                                 (ev.eta_c - ev.eta_e) * dip.cd,
           ev.eta_c * dip.cd};
}

} // anonymous namespace

double alpha_s_lo(double scale, const softsusy::QedQcd& qedqcd)
{
   const auto th = get_thresholds(qedqcd);
   const double mz = qedqcd.displayPoleMZ();
   const auto scales = scales_between(mz, scale, th);
   double alpha_s = qedqcd.displayAlphaSInput();

   for (std::size_t i = 0; i + 1 < scales.size(); i++) {
      const double mid = std::sqrt(scales[i] * scales[i + 1]);
      alpha_s = run_alpha_s(alpha_s, scales[i], scales[i + 1],
                            number_of_flavours(mid, th));
   }

   return alpha_s;
}

Quark_dipoles run_dipoles(const Quark_dipoles& dipoles, double scale_from,
                          double scale_to, const softsusy::QedQcd& qedqcd)
{
   const auto th = get_thresholds(qedqcd);
   const auto scales = scales_between(scale_from, scale_to, th);
   Quark_dipoles result = dipoles;

   for (std::size_t i = 0; i + 1 < scales.size(); i++) {
      const double mid = std::sqrt(scales[i] * scales[i + 1]);
      const int nf = number_of_flavours(mid, th);
      const double eta =
         alpha_s_lo(scales[i], qedqcd) / alpha_s_lo(scales[i + 1], qedqcd);
      const auto ev = make_evolution(eta, nf);
      const auto u = run_interval({result.d_u, result.cd_u}, ev, Q_u);
      const auto d = run_interval({result.d_d, result.cd_d}, ev, Q_d);
      const auto st = run_interval({result.d_s, result.cd_s}, ev, Q_d);
      result = {u.d, d.d, st.d, u.cd, d.cd, st.cd};
   }

   return result;
}

double calculate_neutron_edm(const Quark_dipoles& dipoles, double scale,
                             const softsusy::QedQcd& qedqcd)
{
   // EDMs at the scale of the tensor charges, chromo-EDMs at the scale of the
   // sum rules
   const auto at_tensor_scale =
      run_dipoles(dipoles, scale, scale_tensor_charges, qedqcd);
   const auto at_sum_rule_scale = run_dipoles(
      at_tensor_scale, scale_tensor_charges, scale_sum_rules, qedqcd);

   // neutron: proton tensor charges with u <-> d
   const double edm_part = gT_u * at_tensor_scale.d_d +
                           gT_d * at_tensor_scale.d_u +
                           gT_s * at_tensor_scale.d_s;
   const double cedm_part = sum_rule_cd_d * at_sum_rule_scale.cd_d +
                            sum_rule_cd_u * at_sum_rule_scale.cd_u;

   return edm_part + cedm_part;
}

} // namespace neutron_edm
} // namespace flexiblesusy
