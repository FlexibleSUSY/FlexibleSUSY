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
 * @file experimental_constraints.hpp
 *
 * @brief contains Higgs effective coupling calculation and interfaces to
 * HiggsTools and Lilith
 */

#ifndef DECAYS_EXPERIMENTAL_CONSTRAINTS_H
#define DECAYS_EXPERIMENTAL_CONSTRAINTS_H

#include "config.h"

#include "decays/decay.hpp"
#include "physical_input.hpp"
#include "lowe.h"
#include "spectrum_generator_settings.hpp"
#include "decays/flexibledecay_settings.hpp"

#include <complex>
#include <map>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#ifdef ENABLE_HIGGSTOOLS
namespace Higgs::predictions
{
class Predictions;
} // namespace Higgs::predictions
#endif

namespace flexiblesusy {

EffectiveCoupling_list get_normalized_effective_couplings(
  EffectiveCoupling_list const& bsm_input,
  Physical_input const& physical_input,
  softsusy::QedQcd const& qedqcd,
  Spectrum_generator_settings const& spectrum_generator_settings,
  FlexibleDecay_settings const& flexibledecay_settings);

struct SignalResult {
   std::size_t ndof {};
   double mhRef {};
   double chi2BSM {};
   // SM chi2 for Physical_input::mh_pole
   double chi2SM {};
   double pval1d {};
   double pval2d {};
};

double chi2_to_pval(double /* chi2BSM */, double /* chi2SM */, int /*dim*/);

/**
 * @brief Input for the collider constraints on a singly or doubly
 * charged Higgs boson.
 *
 * The production couplings and cross sections are given in the
 * conventions of the HiggsTools functions they are passed to, see
 * add_charged_higgs() in experimental_constraints.cpp. A quantity left
 * at 0 is a production mode that doesn't contribute.
 */
struct ChargedHiggsInput {
   /// cross section in pb at each LHC energy
   struct LHC_cxn {
      double lhc8{};
      double lhc13{};
      double lhc13p6{};
      double lhc14{};
   };
   /// absolute values of the left- and right-handed H^+ q qbar'
   /// couplings, eqs. (1-2) of arXiv:2109.10366
   struct Chiral_coupling {
      double left{};
      double right{};
   };
   /// pp -> H^± φ with a neutral state φ of the EffectiveCoupling_list
   struct Neutral_partner {
      std::string particle{}; ///< name of φ
      double
         coupling{}; ///< g(H^± W^∓ φ)/(g/2), eqs. (10-11) of arXiv:2103.07484
   };
   /// pp -> H^{±} X, with X another state of the ChargedHiggsInput list
   /// (e.g. H^{±±} H^{∓})
   struct Charged_partner {
      std::string particle{}; ///< name of X
      LHC_cxn cxn{};
   };

   std::string particle{}; ///< name, unique among all states
   int pdgid{};            ///< PDG code of the positively charged state
   int charge{1};          ///< electric charge, 1 or 2
   double mass{};          ///< in GeV
   /// decays of the positively (or negatively) charged state
   Decays_list decays{0};

   // only for a singly charged state:

   double br_t_to_Hb{}; ///< BR(t -> H^+ b)
   /// κ_t^± and κ_b^± of eq. (13) of arXiv:2006.06007 for pp -> H^± t b
   double kappa_t{};
   double kappa_b{};
   /// q qbar' -> H^± (and H^± γ)
   Chiral_coupling g_ud{}, g_us{}, g_ub{}, g_cd{}, g_cs{}, g_cb{};
   LHC_cxn cxn_vbf{}; ///< pp -> q q H^± (VBF)
   LHC_cxn cxn_W{};   ///< pp -> H^± W^∓
   LHC_cxn cxn_Z{};   ///< pp -> H^± Z
   /// σ(e+ e- -> H^+ H^-) relative to that of the charged Higgs of a
   /// 2HDM in the alignment limit
   double lep_pair_ratio{};
   std::vector<Neutral_partner> neutral_partners{};

   // for a singly and doubly charged state:

   LHC_cxn cxn_pair{}; ///< non-resonant pp -> H^+ H^- (or H^++ H^--)
   std::vector<Charged_partner> charged_partners{};
};

/**
 * @brief SM couplings at the decay scale of a charged Higgs boson, to
 * which its couplings to quarks are normalized.
 *
 * They are those of the SM that the decoupling scheme of the decays
 * matches to, not of the BSM model, where v or M_W can get extra
 * contributions (e.g. from the vev of an SU(2) triplet).
 */
struct SM_reference_couplings {
   double yt{}; ///< top Yukawa coupling, m_t = yt v/√2
   double yb{}; ///< bottom Yukawa coupling, m_b = yb v/√2
   double g2{}; ///< SU(2)_L gauge coupling
   double gY{}; ///< U(1)_Y gauge coupling (not GUT normalized)
};

/// Γ(t -> H^+ b) at tree level for the interaction
/// b̄ (c_L P_L + c_R P_R) t H^- + h.c.
double width_t_to_Hb(double mt, double mb, double mH, std::complex<double> cL,
                     std::complex<double> cR);

/// Γ(t -> W^+ b) in the SM at tree level, for m_b = 0
double width_t_to_Wb(double mt, double mW, double GF, double abs_Vtb);

/// σ(e+ e- -> H^+ H^-) relative to that of the charged Higgs of a 2HDM,
/// from the s-channel photon and Z exchange.  pL and pR are
/// g(Z e_X e_X) g(Z H^+ H^-) / [g(γ e e) g(γ H^+ H^-)] for left- and
/// right-handed electrons (X = L, R); sw2 is sin^2 θ_W.
double lep_charged_pair_ratio(double pL, double pR, double sw2, double mZ);

/**
 * Sets ChargedHiggsInput::br_t_to_Hb of the singly charged states,
 * given the widths Γ(t -> H_i^+ b) in the same order and Γ(t -> W b).
 * The total width of the top quark is the sum of these.
 */
void set_br_t_to_Hb(std::vector<ChargedHiggsInput>&,
                    std::vector<double> const& widths_t_to_Hb,
                    double width_t_to_Wb);

#ifdef ENABLE_HIGGSTOOLS
/// adds the neutral and charged states to HiggsTools' predictions and
/// returns the PDG code of each state, by its name
std::map<std::string, int>
fill_higgstools_predictions(Higgs::predictions::Predictions&,
                            EffectiveCoupling_list const&,
                            std::vector<ChargedHiggsInput> const&);

std::tuple<std::optional<SignalResult>, std::vector<std::tuple<int, double, double, std::string>>> call_higgstools(
   EffectiveCoupling_list const&,
   Physical_input const&,
   std::string const& higgsbounds_dataset, std::string const& higgssignals_dataset);

std::tuple<std::optional<SignalResult>,
           std::vector<std::tuple<int, double, double, std::string>>>
call_higgstools(EffectiveCoupling_list const&,
                std::vector<ChargedHiggsInput> const&, Physical_input const&,
                std::string const& higgsbounds_dataset,
                std::string const& higgssignals_dataset);
#endif

#ifdef ENABLE_LILITH
std::optional<SignalResult>
call_lilith(EffectiveCoupling_list const&, Physical_input const&, std::string const&);
#endif

} // flexiblesusy

#endif
