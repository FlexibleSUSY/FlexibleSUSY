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
#include "decays/flexibledecay_settings.hpp"
#include "decays/higgs_constraint_results.hpp"
#include "lowe.h"
#include "physical_input.hpp"
#include "spectrum_generator_settings.hpp"

#include <optional>
#include <string>
#include <tuple>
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

double chi2_to_pval(double /* chi2BSM */, double /* chi2SM */, int /*dim*/);

#ifdef ENABLE_HIGGSTOOLS
/// adds the neutral Higgs bosons to HiggsTools' predictions
void fill_higgstools_predictions(Higgs::predictions::Predictions&,
                                 EffectiveCoupling_list const&);

/// HiggsBounds and HiggsSignals; throws if the HiggsBounds dataset is
/// empty, warns and leaves out the part whose dataset doesn't exist
std::tuple<std::optional<SignalResult>, std::vector<HiggsBoundsLimit>>
call_higgstools(EffectiveCoupling_list const&, Physical_input const&,
                std::string const& higgsbounds_dataset,
                std::string const& higgssignals_dataset);

/// HiggsBounds alone: the most sensitive limit for each neutral Higgs
/// boson; throws SetupError if the dataset doesn't exist
std::vector<HiggsBoundsLimit>
call_higgsbounds(EffectiveCoupling_list const&,
                 std::string const& higgsbounds_dataset);

/// HiggsSignals alone: chi^2 and p-values relative to the SM; throws
/// SetupError if the dataset doesn't exist
SignalResult call_higgssignals(EffectiveCoupling_list const&,
                               Physical_input const&,
                               std::string const& higgssignals_dataset);
#endif

#ifdef ENABLE_LILITH
std::optional<SignalResult>
call_lilith(EffectiveCoupling_list const&, Physical_input const&, std::string const&);
#endif

} // flexiblesusy

#endif
