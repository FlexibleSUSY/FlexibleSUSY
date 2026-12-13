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
 * @file higgs_constraint_results.hpp
 *
 * @brief results of HiggsTools (HiggsSignals, HiggsBounds) and Lilith, as
 * written to the SLHA output and returned to Mathematica
 */

#ifndef DECAYS_HIGGS_CONSTRAINT_RESULTS_H
#define DECAYS_HIGGS_CONSTRAINT_RESULTS_H

#include <cstddef>
#include <string>

namespace flexiblesusy
{

/// result of HiggsSignals or Lilith
struct SignalResult {
   std::size_t ndof{}; ///< number of degrees of freedom
   double mhRef{};     ///< SM Higgs mass for which chi2SM is calculated
   double chi2BSM{};
   double chi2SM{}; ///< SM chi2 for Physical_input::mh_pole
   double pval1d{};
   double pval2d{};
};

/// most sensitive HiggsBounds limit on a neutral Higgs boson
struct HiggsBoundsLimit {
   int pdgid{};          ///< PDG code of the Higgs boson
   double obsRatio{};    ///< ratio of the prediction to the observed limit
   double expRatio{};    ///< ratio of the prediction to the expected limit
   std::string analysis; ///< description of the limit (analysis)

   bool operator==(HiggsBoundsLimit const& other) const
   {
      return pdgid == other.pdgid && obsRatio == other.obsRatio &&
             expRatio == other.expRatio && analysis == other.analysis;
   }
};

} // namespace flexiblesusy

#endif
