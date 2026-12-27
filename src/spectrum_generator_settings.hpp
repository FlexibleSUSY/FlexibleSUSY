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

#ifndef SPECTRUM_GENERATOR_SETTINGS_H
#define SPECTRUM_GENERATOR_SETTINGS_H

#include "loop_corrections.hpp"
#include "threshold_corrections.hpp"
#include <Eigen/Core>
#include <array>
#include <iosfwd>
#include <string>
#include <vector>

namespace flexiblesusy {

/**
 * @class Spectrum_generator_settings
 * @brief stores the spectrum generator settings
 *
 * This class stores all spectrum generator settings which can be
 * changed via the SLHA input file.
 */
class Spectrum_generator_settings {
public:
   /// Spectrum generator settings
   enum Settings : int {
      precision,             ///< [0] overall precision goal
      max_iterations,        ///< [1] maximum number of iterations (0 = automatic)
      solver,                ///< [2] RG solver algorithm (0 = two-scale)
      calculate_sm_masses,   ///< [3] calculate Standard Model pole masses
      pole_mass_loop_order,  ///< [4] loop-order for calculation of pole masses
      ewsb_loop_order,       ///< [5] loop-order for solving the EWSB eqs.
      beta_loop_order,       ///< [6] loop-order of beta-functions
      threshold_corrections_loop_order, ///< [7]  threshold corrections loop order
      higgs_2loop_correction_at_as,     ///< [8]  Higgs 2-loop correction O(alpha_t alpha_s)
      higgs_2loop_correction_ab_as,     ///< [9]  Higgs 2-loop correction O(alpha_b alpha_s)
      higgs_2loop_correction_at_at,     ///< [10] Higgs 2-loop correction O(alpha_t alpha_t + alpha_t alpha_b + alpha_b alpha_b)
      higgs_2loop_correction_atau_atau, ///< [11] Higgs 2-loop correction O(alpha_tau alpha_tau)
      force_output,          ///< [12] force output
      top_pole_qcd_corrections,         ///< [13] Top-quark pole mass QCD corrections
      beta_zero_threshold,   ///< [14] beta function zero threshold
      calculate_observables, ///< [15] calculate all observables
      force_positive_masses, ///< [16] force positive masses of majoran fermions
      pole_mass_scale,       ///< [17] renormalization scale at which the pole masses are calculated
      eft_pole_mass_scale,   ///< [18] renormalization scale at which the pole masses are calculated in the EFT
      eft_matching_scale,    ///< [19] renormalization scale at which the EFT is matched to the full model
      unused_20,             ///< [20] unused (was the loop order of the upwards matching), keeps the numbers of the following settings
      eft_matching_loop_order_down, ///< [21] loop order of the matching between the full model and the SM (both directions)
      eft_higgs_index,       ///< [22] index of SM-Higgs in Higgs multiplet
      calculate_bsm_masses,  ///< [23] calculate BSM pole masses
      threshold_corrections, ///< [24] individual threshold correction loop orders
      higgs_3loop_ren_scheme_atb_as2,///< [25] Renormalization scheme for Higgs 3-loop corrections O(alpha_t alpha_s^2 + alpha_b alpha_s^2)
      higgs_3loop_correction_at_as2, ///< [26] Higgs 3-loop correction O(alpha_t alpha_s^2)
      higgs_3loop_correction_ab_as2, ///< [27] Higgs 3-loop correction O(alpha_b alpha_s^2)
      higgs_3loop_correction_at2_as, ///< [28] Higgs 3-loop correction O(alpha_t^2 alpha_s)
      higgs_3loop_correction_at3,    ///< [29] Higgs 3-loop correction O(alpha_t^3)
      higgs_4loop_correction_at_as3, ///< [30] Higgs 4-loop correction O(alpha_t alpha_s^3)
      loop_library, ///< [31] Loop library (0 = Softsusy)
      calculate_amm, ///< [32] Calculate AMM
      NUMBER_OF_OPTIONS      ///< number of possible options
   };

   /// number of settings that are kept only for the numbering
   static constexpr int NUMBER_OF_UNUSED_OPTIONS = 1;

   using Settings_t = Eigen::Array<double,NUMBER_OF_OPTIONS,1>;

   /// returns true for settings that are kept only for the numbering
   static constexpr bool is_unused(Settings o) { return o == unused_20; }

   Spectrum_generator_settings();

   double get(Settings) const; ///< get value of spectrum generator setting
   Settings_t get() const;     ///< get all spectrum generator settings
   std::string get_description(Settings) const; ///< get description of spectrum generator setting
   void set(Settings, double); ///< set value of spectrum generator setting
   void set(const Settings_t&);///< set all spectrum generator settings
   void reset();               ///< resets all settings to their defaults

   Loop_corrections get_loop_corrections() const;
   void set_loop_corrections(const Loop_corrections&);
   Threshold_corrections get_threshold_corrections() const;
   void set_threshold_corrections(const Threshold_corrections&);

private:
   std::array<double, NUMBER_OF_OPTIONS> values; ///< spectrum generator settings
};

std::ostream& operator<<(std::ostream&, const Spectrum_generator_settings&);

/**
 * @brief Loop orders of the Higgs self-energies and tadpoles of a model
 *
 * Index L of the arrays is the loop order (index 0 is unused).  The
 * default describes a model with all orders up to max_loop_order and
 * separate tadpoles.
 */
struct Higgs_loop_orders {
   static constexpr int max_loop_order = 4;
   using Orders = std::array<bool, max_loop_order + 1>;

   /// highest loop order of the tadpoles in the EWSB conditions
   int max_tadpole_order{max_loop_order};
   /// self_energy[L]: the L-loop Higgs self-energy is available
   Orders self_energy{{true, true, true, true, true}};
   /// contains_tadpoles[L]: the L-loop Higgs mass correction contains the
   /// L-loop tadpoles (e.g. the SM 2-, 3- and 4-loop corrections), so it
   /// needs no tadpoles in the EWSB conditions
   Orders contains_tadpoles{};
};

/// returns warnings about inconsistent combinations of settings
std::vector<std::string>
get_inconsistency_warnings(const Spectrum_generator_settings&,
                           const Higgs_loop_orders& = Higgs_loop_orders{});

/// prints each warning of get_inconsistency_warnings() once per process
void warn_about_inconsistent_settings(
   const Spectrum_generator_settings&,
   const Higgs_loop_orders& = Higgs_loop_orders{});

} // namespace flexiblesusy

#endif
