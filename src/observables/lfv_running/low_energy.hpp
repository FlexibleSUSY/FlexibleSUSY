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

#ifndef LFV_RUNNING_LOW_ENERGY_H
#define LFV_RUNNING_LOW_ENERGY_H

#include "observables/lfv_running/running.hpp"
#include "observables/lfv_running/wet_adm.hpp"

namespace softsusy
{
class QedQcd;
} // namespace softsusy

namespace flexiblesusy::lfv_running
{

/// scale below which the coefficients are run with QED only [GeV]
constexpr double qcd_scale_min = 1.;

/**
 * Copy of the low-energy data with the running parameters (alpha_s, quark
 * masses, ...) determined at M_Z (QedQcd::to).  The observables receive
 * the input data, whose running masses are given at different scales.
 */
softsusy::QedQcd initialize_running(const softsusy::QedQcd& qedqcd);

/**
 * Parameters of the running at the given scale: alpha_s and the quark
 * masses (MS-bar) at the scale from the low-energy data; alpha_e (MS-bar
 * at M_Z) and the lepton (pole) masses fixed, as in wilson, whose QED
 * anomalous dimensions of the dipoles, normalized by e m, contain their
 * running.  qedqcd must be initialized (initialize_running).
 */
Parameters get_parameters(const softsusy::QedQcd& qedqcd, double scale);

/**
 * Runs the coefficients (JMS basis) from scale_in down to the mass of
 * the decaying lepton, with the parameters from the low-energy input
 * data (initialized internally with initialize_running): with the QCD and QED
 * anomalous dimensions down to max(mass, qcd_scale_min), integrating out the b
 * and c quarks, then with QED only (run_qed_leptonic), which drops the
 * semileptonic operators.  qed_log selects how the QED logarithm is counted
 * above qcd_scale_min (below it is always exact).
 */
Coefficients run_to_lepton_mass(Sector sector, const Coefficients& c,
                                double scale_in, double mass,
                                const softsusy::QedQcd& qedqcd,
                                QED_log qed_log = QED_log::exact);

/// scale of mu -> e conversion in nuclei [GeV] (as in flavio)
constexpr double conversion_scale = 1.;

/**
 * Coefficients (JMS basis) of mu -> e conversion: at the scale of the
 * conversion in the theory with 3 quark flavours, and at the b and c
 * thresholds, where the scalar coefficients of the heavy quarks are
 * taken for their gluonic contribution (with the running parameters at
 * these scales).
 */
struct Conversion_coefficients {
   Coefficients at_m_b; ///< at m_b, 5 flavours
   Coefficients at_m_c; ///< at m_c, 4 flavours
   Coefficients low;    ///< at conversion_scale, 3 flavours
   Parameters p_m_b;    ///< running parameters at m_b
   Parameters p_m_c;    ///< running parameters at m_c
   Parameters p_low;    ///< running parameters at conversion_scale
};

/**
 * Runs the coefficients (JMS basis) of the sector mue from scale_in down
 * to conversion_scale with the QCD and QED anomalous dimensions,
 * integrating out the b and c quarks, as flavio does for mu -> e
 * conversion.  A threshold (or conversion_scale) above scale_in is
 * replaced by scale_in, without running.
 */
Conversion_coefficients
run_to_conversion_scale(const Coefficients& c, double scale_in,
                        const softsusy::QedQcd& qedqcd,
                        QED_log qed_log = QED_log::exact);

/**
 * alpha_e (MS-bar) at the scale from the low-energy data (input data,
 * initialized internally); below
 * qcd_scale_min, where the quarks are no longer degrees of freedom (and
 * QedQcd can't run alpha_s), run from qcd_scale_min at one loop with the
 * electron and the muon.
 */
double get_alpha_em(const softsusy::QedQcd& qedqcd, double scale);

} // namespace flexiblesusy::lfv_running

#endif
