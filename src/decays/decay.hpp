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

#ifndef DECAY_H
#define DECAY_H

#include <algorithm>
#include <array>
#include <cmath>
#include <initializer_list>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include <boost/core/demangle.hpp>

#include "wrappers.hpp"
#include "always_false.hpp"
#include "cxx_qft/fields.hpp"
#include "cxx_qft/vertices.hpp"

namespace flexiblesusy {

/// branching ratio of the Z boson into neutrinos, Gamma(invisible)/Gamma(Z)
/// (PDG: 20.000 +- 0.055 %); used for the invisible width of h -> Z LSP LSP
constexpr double BR_Z_to_invisible = 0.2;

class Decay {
public:

template <typename T>
   Decay(
      int pid_in_, std::initializer_list<int> pids_out_, double width_, T&& proc_string_)
      : pid_in{pid_in_}
      , pids_out{pids_out_}
      , width{width_}
      , proc_string{std::forward<T>(proc_string_)}
   {
      std::sort(pids_out.begin(), pids_out.end());
   }
   ~Decay() = default;
   Decay(const Decay&) = default;
   Decay(Decay&&) = default;
   Decay& operator=(const Decay&) = default;
   Decay& operator=(Decay&&) = default;

   int get_initial_particle_id() const { return pid_in; }
   const std::vector<int>& get_final_state_particle_ids() const {
      return pids_out;
   }
   std::size_t get_final_state_size() const { return pids_out.size(); }

   double get_width() const { return width; }
   const std::string& get_proc_string() const { return proc_string; }
   void set_width(double w) { width = w; }

private:
   int pid_in{0};
   std::vector<int> pids_out{};
   double width{0.};
   std::string proc_string;
};

/// CP property of a neutral Higgs boson
enum class CP_property {
   even,     ///< CP-even
   odd,      ///< CP-odd
   undefined ///< not a CP eigenstate (CP violation)
};

class Decays_list;

class NeutralHiggsEffectiveCouplings {
public:
   std::string particle {};
   int pdgid {};
   double mass {};
   double width {};
   double width_sm {};
   double invWidth {0.};
   CP_property CP{CP_property::undefined};
   std::pair<std::string, std::complex<double>> dd {};
   std::pair<std::string, std::complex<double>> uu {};
   std::pair<std::string, std::complex<double>> ss {};
   std::pair<std::string, std::complex<double>> cc {};
   std::pair<std::string, std::complex<double>> bb {};
   std::pair<std::string, std::complex<double>> tt {};
   std::pair<std::string, std::complex<double>> ee {};
   std::pair<std::string, std::complex<double>> mumu {};
   std::pair<std::string, std::complex<double>> tautau {};
   // sums of the partial widths of both charge combinations, in GeV
   double emu_width {0.};
   double etau_width {0.};
   double mutau_width {0.};
   std::pair<std::string, double> WW {};
   std::pair<std::string, double> ZZ {};
   std::pair<std::string, double> Zgam {};
   std::pair<std::string, double> gamgam {};
   std::pair<std::string, double> gg = {};
   double lam {};
   double undetectedWidth {0.};
   /// partial widths of the two-body decays, in GeV, by the PDG codes
   /// of the final state; used to pass the decays into other Higgs
   /// bosons (φ -> φ1 φ2, φ -> Z φ1) to HiggsTools
   std::vector<std::pair<std::array<int, 2>, double>> two_body_widths;

   double get_undetected_width() const { return undetectedWidth; }
   /// sets two_body_widths from the decays of the particle
   void set_two_body_widths(Decays_list const&);
   /// adds the total width minus the invisible width to the
   /// undetected width (from which the widths of the channels passed
   /// to HiggsTools and Lilith were subtracted); a negative result is
   /// set to 0, with a warning if it is larger than rounding errors
   void calculate_undetected_br();
   /// sets the total, undetected and two-body widths from the decays of
   /// the particle; to be called once, when all its decays (also the
   /// three-body ones) are calculated and the unphysical widths removed
   void set_widths(Decays_list const&);
};

/// Whether a decay of a neutral Higgs boson into the fermions bar(F)[i1]
/// F[i2] is a channel of EffectiveCoupling_list (HiggsTools, Lilith): both
/// fermions must be SM members of F (members 1-3 of an SM fermion field;
/// heavier members, such as vector-like leptons or the munuSSM charginos,
/// are BSM), and of the same flavour unless flavour_violation_allowed (lepton
/// flavour violating channels are passed as widths). Other channels have no
/// entry and are counted as undetected.
template <typename F, typename Indices1, typename Indices2>
bool is_effective_coupling_channel(Indices1 const& i1, Indices2 const& i2,
                                   bool flavour_violation_allowed)
{
   if (!cxx_diagrams::isSMField<F>(i1) || !cxx_diagrams::isSMField<F>(i2)) {
      return false;
   }
   if constexpr (F::numberOfGenerations > 1) {
      // the first field index is the generation
      return flavour_violation_allowed || i1.at(0) == i2.at(0);
   }
   return true;
}

class EffectiveCoupling_list {
public:
   EffectiveCoupling_list() = default;
   ~EffectiveCoupling_list() = default;

   std::vector<NeutralHiggsEffectiveCouplings>::iterator begin() noexcept { return effective_coupling_list.begin(); }
   std::vector<NeutralHiggsEffectiveCouplings>::const_iterator begin() const noexcept { return effective_coupling_list.begin(); }
   std::vector<NeutralHiggsEffectiveCouplings>::const_iterator cbegin() const noexcept { return effective_coupling_list.cbegin(); }
   std::vector<NeutralHiggsEffectiveCouplings>::iterator end() noexcept { return effective_coupling_list.end(); }
   std::vector<NeutralHiggsEffectiveCouplings>::const_iterator end() const noexcept { return effective_coupling_list.end(); }
   std::vector<NeutralHiggsEffectiveCouplings>::const_iterator cend() const noexcept { return effective_coupling_list.end(); }

   NeutralHiggsEffectiveCouplings const& operator[](int index) const {
      return effective_coupling_list[index];
   }

   /// adds the effective coupling and the partial width of a decay of
   /// particle p into the final state fs (PDG codes); for the lepton
   /// flavour violating final states (e mu, e tau, mu tau) only the
   /// partial width is used, as HiggsTools takes widths for them; an
   /// unknown final state gives a warning, as callers pass only channels
   /// for which is_effective_coupling_channel() holds
   void add_coupling(std::string const& p, std::array<int, 2> const& fs,
                     std::pair<std::string, double> const&, double partialW);
   void add_coupling(std::string const& p, std::array<int, 2> const& fs,
                     std::pair<std::string, std::complex<double>> const&,
                     double partialW);
   void set_invisible_width(std::string const& p, double);
   /// adds to the invisible width of p (e.g. of a three-body decay)
   void add_invisible_width(std::string const& p, double);
   /// calls NeutralHiggsEffectiveCouplings::set_widths() for each particle
   /// with its list of decays in decay_table (a range of Decays_list),
   /// found by the PDG code; particles without PDG code (whose calculation
   /// was interrupted) are left out
   template <typename Decay_table>
   void set_widths(Decay_table const& decay_table);
   void push_back(NeutralHiggsEffectiveCouplings el)
   {
      effective_coupling_list.push_back(std::move(el));
   }

   std::size_t size() const noexcept { return effective_coupling_list.size(); }

private:
   std::vector<NeutralHiggsEffectiveCouplings> effective_coupling_list {};

   /// the entry of particle p, added if there is none
   NeutralHiggsEffectiveCouplings& find_or_create(std::string const& p);
};

/**
 * Whether a channel has a negative partial width that is more than
 * rounding noise, i.e. whose branching ratio (relative to the total
 * width, which is the sum of the absolute partial widths) is below
 * -1e-11.  Such channels are unphysical and are left out of the
 * output.
 */
bool has_unphysical_negative_width(const Decay&, double total_width);

class Decays_list {
private:
   /// channels keyed by the sorted PDG codes of their final state (the
   /// initial particle is the same for all of them), so that the order
   /// of the channels is the same on every platform
   using List_type = std::map<std::vector<int>, Decay>;

public:
   using iterator = List_type::iterator;
   using const_iterator = List_type::const_iterator;

   explicit Decays_list(int);
   ~Decays_list() = default;
   Decays_list(const Decays_list&) = default;
   Decays_list(Decays_list&&) = default;
   Decays_list& operator=(const Decays_list&) = default;
   Decays_list& operator=(Decays_list&&) = default;

   iterator begin() noexcept { return decays.begin(); }
   const_iterator begin() const noexcept { return decays.begin(); }
   const_iterator cbegin() const noexcept { return decays.cbegin(); }
   iterator end() noexcept { return decays.end(); }
   const_iterator end() const noexcept { return decays.end(); }
   const_iterator cend() const noexcept { return decays.end(); }

   std::size_t size() const noexcept { return decays.size(); }

   void clear();

   template <typename T>
   void set_decay(double width, std::initializer_list<int> pids_out, T&& proc_string)
   {
      Decay decay(initial_pdg, pids_out, width, std::forward<T>(proc_string));
      std::vector<int> key = decay.get_final_state_particle_ids();

      const auto pos = decays.find(key);
      if (pos != std::end(decays)) {
         total_width -= std::abs(pos->second.get_width());
         pos->second.set_width(width);
      } else {
         decays.emplace_hint(pos, std::move(key), std::move(decay));
      }

      // some channels give small negative withs
      // we later check if for channels with width < 0
      // |width/total_width| < threshold
      // for that it makes more sense to calculate total_width
      // as the sum of |width|
      total_width += std::abs(width);
   }

   int get_particle_id() const { return initial_pdg; }
   const Decay& get_decay(std::initializer_list<int> products) const;
   double get_total_width() const { return total_width; }

   /**
    * Sets the partial widths of all channels with an unphysical
    * negative width (see has_unphysical_negative_width()) to zero and
    * removes them from the total width.
    *
    * @return a warning for each such channel
    */
   std::vector<std::string> remove_unphysical_negative_widths();

   /**
    * Sets the partial widths of all channels with a NaN or infinite
    * width (a failed numerical calculation) to zero and recalculates
    * the total width from the remaining channels.
    *
    * @return a problem description for each such channel
    */
   std::vector<std::string> remove_non_finite_widths();

private:
   int initial_pdg{0};
   List_type decays{};
   double total_width{0.};
};

template <typename Decay_table>
void EffectiveCoupling_list::set_widths(Decay_table const& decay_table)
{
   for (auto& effC : effective_coupling_list) {
      if (effC.pdgid == 0) {
         continue;
      }
      const auto decays =
         std::find_if(std::begin(decay_table), std::end(decay_table),
                      [&effC](Decays_list const& d) {
                         return d.get_particle_id() == effC.pdgid;
                      });
      if (decays != std::end(decay_table)) {
         effC.set_widths(*decays);
      }
   }
}

/// sort decays w.r.t. their width
std::vector<Decay> sort_decays_list(const Decays_list&);

std::string strip_field_namespace(std::string const&);

template<typename Field>
std::string field_as_string(std::array<int, Field::numberOfFieldIndices> const& idx) {
   const std::string field = strip_field_namespace(boost::core::demangle(typeid(Field).name()));
   if constexpr (Field::numberOfFieldIndices == 0) {
      return field;
   }
   else if constexpr (Field::numberOfFieldIndices == 1) {
      // in the output we count particles from 1 (not 0)
      return field + "(" + std::to_string(idx[0]+1) + ")";
   }
   else {
      static_assert(always_false<Field>, "Field is expected to have 0 or 1 index");
   }
}

template<typename FieldIn, typename FieldOut1, typename FieldOut2>
std::string create_process_string(
      std::array<int, FieldIn::numberOfFieldIndices> const in,
      std::array<int, FieldOut1::numberOfFieldIndices> const out1,
      std::array<int, FieldOut2::numberOfFieldIndices> const out2) {

   std::string process_string =
      field_as_string<FieldIn>(in) + " -> " +
      field_as_string<FieldOut1>(out1) + " " + field_as_string<FieldOut2>(out2);

   return process_string;
}

template <typename FieldIn, typename FieldOut1, typename FieldOut2,
          typename FieldOut3>
std::string create_process_string(
   std::array<int, FieldIn::numberOfFieldIndices> const in,
   std::array<int, FieldOut1::numberOfFieldIndices> const out1,
   std::array<int, FieldOut2::numberOfFieldIndices> const out2,
   std::array<int, FieldOut3::numberOfFieldIndices> const out3)
{
   return field_as_string<FieldIn>(in) + " -> " +
          field_as_string<FieldOut1>(out1) + " " +
          field_as_string<FieldOut2>(out2) + " " +
          field_as_string<FieldOut3>(out3);
}

/**
 * Mass of a vector boson in the final state of a decay amplitude: 0 for a
 * massless vector, the input pole mass of the Z boson (PDG code 23) for the
 * Z, and the physical mass otherwise.
 *
 * The Z boson mass is an input: it fixes parameters such as the gauge
 * couplings and the VEV, from which the pole mass is then recomputed, but
 * the recomputed mass never recovers the input value exactly. So the input
 * value is used for the Z boson.
 *
 * @param context context of the model
 * @param mz_pole input pole mass of the Z boson
 * @param indices field indices of the vector boson
 */
template <class Vector, class Context>
double final_state_vector_mass(
   const Context& context, double mz_pole,
   const typename cxx_diagrams::field_indices<Vector>::type& indices)
{
   static_assert(cxx_diagrams::fields::is_vector<Vector>::value,
                 "final_state_vector_mass: the field must be a vector boson");

   if constexpr (cxx_diagrams::fields::is_massless<Vector>) {
      return 0.;
   } else {
      const int generation = Vector::numberOfGenerations > 1 ? indices[0] : 0;
      if (std::abs(Vector::pdgids[generation]) == 23) {
         return mz_pole;
      }
      return context.template physical_mass<Vector>(indices);
   }
}

/**
 * Mass of a particle in the final state of a decay: for a vector boson
 * final_state_vector_mass(), otherwise the physical mass.
 *
 * @param context context of the model
 * @param mz_pole input pole mass of the Z boson
 * @param indices field indices of the particle
 */
template <class Field, class Context>
double final_state_mass(
   const Context& context, double mz_pole,
   const typename cxx_diagrams::field_indices<Field>::type& indices)
{
   if constexpr (cxx_diagrams::fields::is_vector<Field>::value) {
      return final_state_vector_mass<Field>(context, mz_pole, indices);
   } else {
      return context.template physical_mass<Field>(indices);
   }
}

// returns a squared color generator for a 3 point amplitude with FieldIn, FieldOut1 and FieldOut2
// averaged over inital state colors
// the generator is guessed from color representations of FieldIn, FieldOut1 and FieldOut2
// This is not a bulletproof solution and might fail in general but is enough for
// decays of color singlets

template<typename FieldIn, typename FieldOut1, typename FieldOut2>
constexpr double squared_color_generator() noexcept {
   if constexpr (cxx_diagrams::fields::is_singlet<FieldIn>) {
      // 1 -> 1, 1
      if constexpr (cxx_diagrams::fields::is_singlet<FieldOut1> && cxx_diagrams::fields::is_singlet<FieldOut2>) {
         return 1.;
      }
      // 1 -> 3, -3
      else if constexpr (
         (cxx_diagrams::fields::is_triplet<FieldOut1> && cxx_diagrams::fields::is_anti_triplet<FieldOut2>)
         || (cxx_diagrams::fields::is_anti_triplet<FieldOut1> && cxx_diagrams::fields::is_triplet<FieldOut2>)
      ) {
         return 3.;
      }
      // 1 -> 8, 8
      else if constexpr (cxx_diagrams::fields::is_octet<FieldOut1> && cxx_diagrams::fields::is_octet<FieldOut2>) {
         return 8.;
      }
      else {
         static_assert(always_false<FieldIn, FieldOut1, FieldOut2>,
                       "Unknown colour structure in decay");
      }
   }
   else if constexpr (cxx_diagrams::fields::is_triplet<FieldIn>) {
      // 3 -> 1, 3
      if constexpr (
         (cxx_diagrams::fields::is_triplet<FieldOut1> && cxx_diagrams::fields::is_singlet<FieldOut2>)
         || (cxx_diagrams::fields::is_singlet<FieldOut1> && cxx_diagrams::fields::is_triplet<FieldOut2>)
      ) {
         return 1.;
      }
      // 3 -> 3, 8
      else if constexpr ((cxx_diagrams::fields::is_triplet<FieldOut1> &&
                          cxx_diagrams::fields::is_octet<FieldOut2>) ||
                         (cxx_diagrams::fields::is_octet<FieldOut1> &&
                          cxx_diagrams::fields::is_triplet<FieldOut2>)) {
         return 16/3.;
      } else {
         static_assert(always_false<FieldIn, FieldOut1, FieldOut2>,
                       "Unknown colour structure in decay");
      }
   }
   else if constexpr (cxx_diagrams::fields::is_anti_triplet<FieldIn>) {
      // -3 -> 1, -3
      if constexpr (
         (cxx_diagrams::fields::is_anti_triplet<FieldOut1> && cxx_diagrams::fields::is_singlet<FieldOut2>)
         || (cxx_diagrams::fields::is_singlet<FieldOut1> && cxx_diagrams::fields::is_anti_triplet<FieldOut2>)
      ) {
         return 1.;
      }
      // -3 -> -3, 8
      else if constexpr ((cxx_diagrams::fields::is_anti_triplet<FieldOut1> &&
                          cxx_diagrams::fields::is_octet<FieldOut2>) ||
                         (cxx_diagrams::fields::is_octet<FieldOut1> &&
                          cxx_diagrams::fields::is_anti_triplet<FieldOut2>)) {
         return 16/3.;
      } else {
         static_assert(always_false<FieldIn, FieldOut1, FieldOut2>,
                       "Unknown colour structure in decay");
      }
   }
   else if constexpr (cxx_diagrams::fields::is_octet<FieldIn>) {
      // 8 -> 1, 8
      if constexpr (
         (cxx_diagrams::fields::is_octet<FieldOut1> && cxx_diagrams::fields::is_singlet<FieldOut2>)
         || (cxx_diagrams::fields::is_singlet<FieldOut1> && cxx_diagrams::fields::is_octet<FieldOut2>)
      ) {
         return 1.;
      }
      else if constexpr (
         (cxx_diagrams::fields::is_triplet<FieldOut1> && cxx_diagrams::fields::is_anti_triplet<FieldOut2>)
         || (cxx_diagrams::fields::is_anti_triplet<FieldOut1> && cxx_diagrams::fields::is_triplet<FieldOut2>)
      ) {
         return 2.;
      }
      // 8 -> 8, 8 with identical particles in the final state
      // because of symmetry of the final state it must be proportional to d^2
      else if constexpr (
         cxx_diagrams::fields::is_octet<FieldOut1> && cxx_diagrams::fields::is_octet<FieldOut2> && std::is_same_v<FieldOut1, FieldOut2>
      ) {
         // color:   d^2 = (2 (4 - 5 Nc^2 + Nc^4) TR)/Nc = 40/3
         // average: 1/8
         return 40/24.;
      }
      // 8 -> 8, 8 with different particles in the final state: only
      // generated at tree level, where the vertex is proportional to f
      // (a loop-induced amplitude would have an f and a d part)
      else if constexpr (
         cxx_diagrams::fields::is_octet<FieldOut1> && cxx_diagrams::fields::is_octet<FieldOut2> && !std::is_same_v<FieldOut1, FieldOut2>
      ) {
         // color:   f^2 = 2 Nc (-1 + Nc^2) TR = 24
         // average: 1/8
         return 3.;
      }
      else {
         static_assert(always_false<FieldIn, FieldOut1, FieldOut2>,
                       "Unknown colour structure in decay");
      }
   }
}

template <typename Field1, typename Field2>
double final_state_symmetry_factor(typename cxx_diagrams::field_indices<Field1>::type const& idx1,
                            typename cxx_diagrams::field_indices<Field2>::type const& idx2)
{
   if constexpr (!std::is_same_v<Field1, Field2>) {
      return 1.;
   }
   else {
      if (idx1 == idx2) {
         return 0.5;
      }
      else {
         return 1.;
      }
   }
}

// utility functions for H->V*V*
struct HVV_4body_result {
   double value {};
   double error {};
};
HVV_4body_result hVV_4body(double mH, double mV, double GammaV);

/**
 * Width of H -> VV (V = W, Z) for x = mV^2/mH^2, combined from the double
 * off-shell (4-body), single off-shell (3-body) and on-shell (2-body) results
 * according to FlexibleDecay[4] (offshell_VV_decays).
 *
 * The results are switched where they are equal, so that the width is
 * continuous at the thresholds:
 *
 * - The on-shell width vanishes at the VV threshold, the double off-shell
 *   width doesn't.  Above the threshold, the larger of the two is used
 *   (offshell_VV_decays != 0).  They cross at x ~ 0.246 for W and Z, i.e.
 *   1.2 (W) and 1.4 (Z) GeV above the threshold, and the on-shell width is
 *   the larger one from there on, so the double off-shell width is only
 *   calculated for x > 0.24.
 * - The single off-shell width (offshell_VV_decays = 1) treats one vector
 *   boson as on-shell with zero width, so it diverges at the VV threshold.
 *   For x < 0.3 the smaller of the single and double off-shell widths is
 *   used.  They cross at x ~ 0.272 for W and Z.
 *
 * Below the single vector threshold (x >= 1) the double off-shell width is
 * used if offshell_VV_decays != 0.  With offshell_VV_decays = 1 the width
 * jumps there from the double off-shell width to the single off-shell one,
 * which vanishes at x = 1.  This step is small: 1.3e-6 GeV (W) and 1.0e-6
 * GeV (Z) for an SM-like coupling.
 *
 * @param x mV^2/mH^2
 * @param offshell_VV_decays value of FlexibleDecay[4]
 * @param four_body function returning the double off-shell width and the
 *    absolute error of its integration
 * @param three_body function returning the single off-shell width
 * @param two_body function returning the on-shell width
 *
 * @return width, and the absolute integration error if the double off-shell
 *    width is used (0 otherwise)
 */
template <typename FourBody, typename ThreeBody, typename TwoBody>
HVV_4body_result hVV_width(double x, int offshell_VV_decays,
                           const FourBody& four_body,
                           const ThreeBody& three_body, const TwoBody& two_body)
{
   static constexpr double x_min_four_body = 0.24;
   static constexpr double x_max_three_body = 0.3;

   if (4. * x < 1.) {
      const double on_shell = two_body();
      if (offshell_VV_decays != 0 && x > x_min_four_body) {
         const HVV_4body_result double_off_shell = four_body();
         if (double_off_shell.value > on_shell) {
            return double_off_shell;
         }
      }
      return {on_shell, 0.};
   }

   if (offshell_VV_decays == 0) {
      return {};
   }

   if (offshell_VV_decays == 2 || x >= 1.) {
      return four_body();
   }

   const double single_off_shell = three_body();
   if (x < x_max_three_body) {
      const HVV_4body_result double_off_shell = four_body();
      // the negation also replaces a NaN at x = 1/4
      if (!(single_off_shell <= double_off_shell.value)) {
         return double_off_shell;
      }
   }
   return {single_off_shell, 0.};
}

} // namespace flexiblesusy

#endif
