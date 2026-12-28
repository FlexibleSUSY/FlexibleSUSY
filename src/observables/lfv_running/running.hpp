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

/**
 * @file running.hpp
 * @brief Renormalization group running of the lepton-flavour-violating
 *        Wilson coefficients of the weak effective theory below the
 *        electroweak scale.
 *
 * The sectors mue, mutau and taue (lepton dipoles, four-lepton and
 * semileptonic operators with one flavour-changing lepton current, 74
 * operators each) are run with the one-loop QCD and QED anomalous
 * dimensions of Jenkins, Manohar, Stoffer [arXiv:1711.05270], in the
 * same way as the Python package wilson [arXiv:1804.05033], which flavio
 * uses: QCD resummed, QED to first order in alpha_e, with the b and c
 * quark thresholds.  The anomalous dimensions are generated from wilson
 * (utils/generate_lfv_wet_running.py), so that the results agree with
 * wilson and flavio.
 */

#ifndef LFV_RUNNING_RUNNING_H
#define LFV_RUNNING_RUNNING_H

#include "observables/lfv_running/wet_adm.hpp"

#include <functional>
#include <string_view>

namespace flexiblesusy::lfv_running
{

/// returns the index of an operator in the JMS basis, or -1
int index_jms(Sector, std::string_view);

/// returns the index of an operator in the flavio basis, or -1
int index_flavio(Sector, std::string_view);

/// translates coefficients from the flavio to the JMS basis
Coefficients flavio_to_jms(Sector, const Coefficients&);

/// translates coefficients from the JMS to the flavio basis
Coefficients jms_to_flavio(Sector, const Coefficients&);

/**
 * How the logarithm of the QED running (first order in alpha_e) is
 * counted.  wilson integrates the QED part in the variable alpha_s with
 * the one-loop beta function, i.e. it uses
 * (2 pi/beta_0) (1/alpha_s(out) - 1/alpha_s(in)) for log(mu_out/mu_in),
 * while alpha_s comes from the 3-loop running.  This exceeds the
 * logarithm by 6% (m_b < mu, 5 flavours), 17% (4 flavours) and 32%
 * (1 GeV < mu < m_c), about 10% of the QED running from the electroweak
 * scale to 1 GeV (1% in BR(mu -> e gamma)).  The difference is of
 * next-to-leading logarithmic order.
 */
enum class QED_log {
   exact,        ///< log(mu_out/mu_in): exact to first order in alpha_e
                 ///< for operators without QCD running (the leptonic ones)
   alpha_s_clock ///< as wilson/flavio (for comparisons with them)
};

/**
 * Runs the coefficients (JMS basis) within the effective theory with f
 * active quark flavours (wilson's rge.run_sector).  The coefficients of
 * operators that don't exist for f flavours are ignored and set to 0.
 *
 * @param sector sector
 * @param c coefficients at the input scale (JMS basis)
 * @param f number of active quark flavours (3, 4, 5)
 * @param p_in running parameters at the input scale
 * @param p_out running parameters at the output scale
 * @param qed_factor factor of the QED part (1: as wilson; the ratio of
 *        log(mu_out/mu_in) to wilson's logarithm for QED_log::exact)
 *
 * @return coefficients at the output scale (JMS basis)
 */
Coefficients run_segment(Sector sector, const Coefficients& c, int f,
                         const Parameters& p_in, const Parameters& p_out,
                         double qed_factor = 1.);

/**
 * wilson's logarithm of the QED running in the theory with f flavours,
 * (2 pi/beta_0) (1/alpha_s(out) - 1/alpha_s(in))
 */
double alpha_s_clock_log(int f, const Parameters& p_in,
                         const Parameters& p_out);

/// thresholds where the b and c quarks are integrated out
struct Thresholds {
   double m_b{4.2}; ///< WET -> WET-4 (wilson's mb_matchingscale)
   double m_c{1.3}; ///< WET-4 -> WET-3 (wilson's mc_matchingscale)
};

/// running parameters at a scale in the theory with f quark flavours
using Parameter_function = std::function<Parameters(double scale, int f)>;

/**
 * Runs the coefficients (JMS basis) from scale_in (in the 5-flavour
 * theory if scale_in > m_b) down to scale_out in the theory with f_out
 * quark flavours, integrating out the b and c quarks at the thresholds
 * on the way (their operators are dropped, as in wilson's matching
 * WET -> WET-4 -> WET-3).  As in flavio, f_out needn't be the number of
 * quarks lighter than scale_out (flavio runs the mu decays to 1 GeV with
 * f_out = 4).  The tau sectors don't exist for f_out = 3.  qed_log
 * selects how the QED logarithm is counted (QED_log::alpha_s_clock
 * reproduces wilson).
 *
 * @return coefficients at scale_out (JMS basis)
 */
Coefficients run(Sector sector, const Coefficients& c, double scale_in,
                 double scale_out, int f_out,
                 const Parameter_function& parameters,
                 const Thresholds& thresholds = {},
                 QED_log qed_log = QED_log::exact);

/**
 * Runs the leptonic part of the coefficients (JMS basis: dipoles and
 * four-lepton operators) from scale_in down to scale_out with QED only,
 * to first order in alpha_e, as in the QED part of run_segment.  This is
 * meant for scales below about 1 GeV, where the quarks are no longer
 * degrees of freedom and alpha_s (which run_segment needs) isn't defined:
 * the semileptonic operators are dropped, and so are the operators that
 * don't exist in the theory with the fewest quarks (the tau operators of
 * the mue sector).  The mixing of the scalar
 * four-lepton operators into the dipoles through a lepton loop, which
 * wilson includes in the QCD anomalous dimensions of the dipoles
 * normalized by g_s^2/(e m), is converted to the unnormalized dipoles,
 * where it doesn't depend on alpha_s.
 *
 * @param sector sector
 * @param c coefficients at scale_in (JMS basis)
 * @param scale_in input scale
 * @param scale_out output scale
 * @param p parameters (alpha_e, lepton masses; the quark masses are
 *          not used)
 *
 * @return leptonic coefficients at scale_out (JMS basis)
 */
Coefficients run_qed_leptonic(Sector sector, const Coefficients& c,
                              double scale_in, double scale_out,
                              const Parameters& p);

} // namespace flexiblesusy::lfv_running

#endif
