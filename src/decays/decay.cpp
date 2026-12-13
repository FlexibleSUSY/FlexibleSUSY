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

#include "decay.hpp"
#include "error.hpp"
#include "logger.hpp"
#include "wrappers.hpp"

#include <gsl/gsl_errno.h>
#include <gsl/gsl_integration.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <ios>
#include <memory>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "string_utils.hpp"

namespace flexiblesusy {

constexpr std::array<int, 2> pdg_id_pairs[PDG_id_pairs::NUMBER_OF_PDG_IDS] = {
   {-1, 1},   {-2, 2},   {-3, 3},   {-4, 4},   {-5, 5},   {-6, 6},
   {-11, 11}, {-13, 13}, {-15, 15}, {-24, 24}, {23, 23},  {22, 22},
   {22, 23},  {21, 21},  {-11, 13}, {-11, 15}, {-13, 15},
};

Decays_list::Decays_list(int initial_pdg_)
   : initial_pdg(initial_pdg_)
{
}

void Decays_list::clear()
{
   decays.clear();
   total_width = 0.;
}

const Decay& Decays_list::get_decay(
   std::initializer_list<int> product_pdgs) const
{
   std::vector<int> key(product_pdgs);
   std::sort(key.begin(), key.end());

   const auto pos = decays.find(key);

   if (pos == std::end(decays)) {
      std::ostringstream msg;
      msg << "Decay of particle " << initial_pdg
          << " into particles {"
          << concat(product_pdgs.begin(), product_pdgs.end(), ", ")
          << "} not found\n";

      throw OutOfBoundsError(msg.str());
   }

   return pos->second;
}

/**
 * Sort decays of every particle according to their width
 */
std::vector<Decay> sort_decays_list(const Decays_list& decays_list) {
   std::vector<Decay> decays_list_as_vector;
   decays_list_as_vector.reserve(decays_list.size());
   for (const auto& el : decays_list) {
      decays_list_as_vector.push_back(el.second);
   }

   // stable: channels with equal widths keep the order of their PDG codes
   std::stable_sort(decays_list_as_vector.begin(), decays_list_as_vector.end(),
                    [](const auto& d1, const auto& d2) {
                       return d1.get_width() > d2.get_width();
                    });

   return decays_list_as_vector;
}

bool has_unphysical_negative_width(const Decay& decay, double total_width)
{
   static constexpr double negative_br_tolerance = 1e-11;
   const double width = decay.get_width();

   if (width >= 0.) {
      return false;
   }

   // with total_width = 0 every negative width is significant
   return total_width <= 0. || -width / total_width > negative_br_tolerance;
}

std::vector<std::string> Decays_list::remove_unphysical_negative_widths()
{
   std::vector<std::string> warnings;
   const double width = total_width;

   for (auto& el : decays) {
      auto& decay = el.second;
      if (has_unphysical_negative_width(decay, width)) {
         std::ostringstream ostr;
         ostr << decay.get_proc_string() << ": partial width is negative ("
              << std::scientific << decay.get_width()
              << " GeV), the channel is set to zero";
         warnings.push_back(ostr.str());
         total_width -= std::abs(decay.get_width());
         decay.set_width(0.);
      }
   }

   return warnings;
}

std::vector<std::string> Decays_list::remove_non_finite_widths()
{
   std::vector<std::string> problems;

   for (auto& el : decays) {
      auto& decay = el.second;
      if (!std::isfinite(decay.get_width())) {
         std::ostringstream ostr;
         ostr << decay.get_proc_string() << ": partial width is "
              << decay.get_width() << ", the channel is set to zero";
         problems.push_back(ostr.str());
         decay.set_width(0.);
      }
   }

   // a non-finite partial width makes the total width non-finite, so
   // it must be recalculated rather than corrected
   if (!problems.empty()) {
      total_width = 0.;
      for (const auto& el : decays) {
         total_width += std::abs(el.second.get_width());
      }
   }

   return problems;
}

std::string strip_field_namespace(std::string const& s) {
   std::string result = s.substr(s.find_last_of(':')+1);
   if (s.find("bar") != std::string::npos) {
      result.pop_back();
      return "bar" + result;
   } else if (s.find("conj") != std::string::npos) {
      result.pop_back();
      return "conj" + result;
   } else {
      return result;
   }
}

namespace {

constexpr double hVV_4body_rel_tolerance = 1e-3;
constexpr std::size_t hVV_4body_max_intervals = 200;

struct HVV_4body_parameters {
   double mH{};
   double mV_sq{};
   double mV_GammaV{};
   gsl_integration_workspace* inner_workspace{nullptr};
   double q1_sq{};

   double t_from_q_sq(double q_sq) const { return std::atan((q_sq - mV_sq)/mV_GammaV); }
   double q_sq_from_t(double t) const { return mV_sq + mV_GammaV*std::tan(t); }
};

double hVV_4body_inner(double t2, void* params)
{
   const auto* p = static_cast<const HVV_4body_parameters*>(params);
   const double mH_sq = Sqr(p->mH);
   const double q2_sq = p->q_sq_from_t(t2);
   const double kl = KallenLambda(1., p->q1_sq/mH_sq, q2_sq/mH_sq);

   return kl > 0. ? std::sqrt(kl)*(kl + 12.*p->q1_sq*q2_sq/Power4(p->mH)) : 0.;
}

double hVV_4body_outer(double t1, void* params)
{
   auto* p = static_cast<HVV_4body_parameters*>(params);
   p->q1_sq = p->q_sq_from_t(t1);

   if (p->q1_sq <= 0. || p->q1_sq >= Sqr(p->mH)) {
      return 0.;
   }

   gsl_function inner;
   inner.function = &hVV_4body_inner;
   inner.params = params;

   double result = 0.;
   double error = 0.;
   gsl_integration_qag(
      &inner, p->t_from_q_sq(0.), p->t_from_q_sq(Sqr(p->mH - std::sqrt(p->q1_sq))),
      0., hVV_4body_rel_tolerance/3., hVV_4body_max_intervals, GSL_INTEG_GAUSS21,
      p->inner_workspace, &result, &error);

   return result;
}

} // anonymous namespace

/**
 * Integral over the virtualities of both vector bosons in H -> V* V*.
 *
 * The substitution q^2 = mV^2 + mV GammaV tan(t) turns each Breit-Wigner
 * factor times dq^2 into dt, which removes the resonance peaks from the
 * integrand.
 *
 * @param mH mass of the decaying Higgs boson
 * @param mV mass of the vector boson
 * @param GammaV width of the vector boson
 *
 * @return value of the integral and estimate of its absolute error
 */
HVV_4body_result hVV_4body(double mH, double mV, double GammaV)
{
   using Workspace = std::unique_ptr<gsl_integration_workspace, decltype(&gsl_integration_workspace_free)>;

   const Workspace outer_workspace(
      gsl_integration_workspace_alloc(hVV_4body_max_intervals), &gsl_integration_workspace_free);
   const Workspace inner_workspace(
      gsl_integration_workspace_alloc(hVV_4body_max_intervals), &gsl_integration_workspace_free);

   HVV_4body_parameters params{mH, Sqr(mV), mV*GammaV, inner_workspace.get()};

   gsl_function outer;
   outer.function = &hVV_4body_outer;
   outer.params = &params;

   HVV_4body_result result;

   // By default, GSL aborts if the requested precision is not reached.
   // The caller checks the error estimate instead.
   gsl_error_handler_t* error_handler = gsl_set_error_handler_off();
   const int status = gsl_integration_qag(
      &outer, params.t_from_q_sq(0.), params.t_from_q_sq(Sqr(mH)),
      0., hVV_4body_rel_tolerance, hVV_4body_max_intervals, GSL_INTEG_GAUSS21,
      outer_workspace.get(), &result.value, &result.error);
   gsl_set_error_handler(error_handler);

   if (status != GSL_SUCCESS) {
      result.error = std::max(result.error, std::abs(result.value));
   }

   return result;
}

void NeutralHiggsEffectiveCouplings::calculate_undetected_br()
{
   undetectedWidth += width - invWidth;

   if (undetectedWidth < 0.) {
      // The subtracted channels are part of the total width, so only
      // rounding errors can make the undetected width negative.  A larger
      // negative value points to an inconsistency in the bookkeeping;
      // don't pass it on to HiggsTools or Lilith.
      if (std::abs(undetectedWidth) > 1e-10 * std::abs(width)) {
         WARNING("Negative undetected width " << undetectedWidth << " GeV of "
                                              << particle << " (total width "
                                              << width << " GeV), set to 0.");
      }
      undetectedWidth = 0.;
   }
}

void NeutralHiggsEffectiveCouplings::set_two_body_widths(
   Decays_list const& decays)
{
   two_body_widths.clear();
   for (auto const& d : decays) {
      auto const& pids = d.second.get_final_state_particle_ids();
      if (pids.size() == 2) {
         two_body_widths.push_back(
            {{pids[0], pids[1]}, std::max(d.second.get_width(), 0.)});
      }
   }
}

namespace
{

using Real_coupling =
   std::pair<std::string, double> NeutralHiggsEffectiveCouplings::*;
using Complex_coupling = std::pair<std::string, std::complex<double>>
   NeutralHiggsEffectiveCouplings::*;
using Width = double NeutralHiggsEffectiveCouplings::*;

template <typename Member>
struct Channel {
   PDG_id_pairs final_state;
   Member member;
};

/// channels whose coupling is passed as a real number
constexpr std::array<Channel<Real_coupling>, 5> real_couplings = {{
   {PDG_id_pairs::gg, &NeutralHiggsEffectiveCouplings::gg},
   {PDG_id_pairs::gamgam, &NeutralHiggsEffectiveCouplings::gamgam},
   {PDG_id_pairs::ZZ, &NeutralHiggsEffectiveCouplings::ZZ},
   {PDG_id_pairs::WW, &NeutralHiggsEffectiveCouplings::WW},
   {PDG_id_pairs::Zgam, &NeutralHiggsEffectiveCouplings::Zgam},
}};

/// channels whose coupling is passed as a complex number
constexpr std::array<Channel<Complex_coupling>, 9> complex_couplings = {{
   {PDG_id_pairs::dd, &NeutralHiggsEffectiveCouplings::dd},
   {PDG_id_pairs::uu, &NeutralHiggsEffectiveCouplings::uu},
   {PDG_id_pairs::ss, &NeutralHiggsEffectiveCouplings::ss},
   {PDG_id_pairs::cc, &NeutralHiggsEffectiveCouplings::cc},
   {PDG_id_pairs::bb, &NeutralHiggsEffectiveCouplings::bb},
   {PDG_id_pairs::tt, &NeutralHiggsEffectiveCouplings::tt},
   {PDG_id_pairs::ee, &NeutralHiggsEffectiveCouplings::ee},
   {PDG_id_pairs::mumu, &NeutralHiggsEffectiveCouplings::mumu},
   {PDG_id_pairs::tautau, &NeutralHiggsEffectiveCouplings::tautau},
}};

/// lepton flavour violating channels, for which only the sum of the
/// partial widths of both charge combinations is passed
constexpr std::array<Channel<Width>, 3> lfv_widths = {{
   {PDG_id_pairs::emu, &NeutralHiggsEffectiveCouplings::emu_width},
   {PDG_id_pairs::etau, &NeutralHiggsEffectiveCouplings::etau_width},
   {PDG_id_pairs::mutau, &NeutralHiggsEffectiveCouplings::mutau_width},
}};

/// whether the final states agree, in any order of the particles
bool is_final_state(std::array<int, 2> const& fs, PDG_id_pairs id)
{
   auto const& ref = pdg_id_pairs[id];
   return std::is_permutation(fs.begin(), fs.end(), ref.begin(), ref.end());
}

/// whether the final states agree up to charge conjugation
bool is_final_state_or_conjugate(std::array<int, 2> const& fs, PDG_id_pairs id)
{
   return is_final_state(fs, id) || is_final_state({-fs[0], -fs[1]}, id);
}

template <typename Member, std::size_t N>
Member find_channel(std::array<Channel<Member>, N> const& channels,
                    std::array<int, 2> const& fs,
                    bool (*matches)(std::array<int, 2> const&, PDG_id_pairs))
{
   for (auto const& ch : channels) {
      if (matches(fs, ch.final_state)) {
         return ch.member;
      }
   }
   return nullptr;
}

void warn_unknown_channel(std::array<int, 2> const& fs)
{
   WARNING(
      "HiggsTools interface warning: trying to add an unknown decay channel {" +
      std::to_string(fs[0]) + ", " + std::to_string(fs[1]) + "}");
}

} // anonymous namespace

NeutralHiggsEffectiveCouplings&
EffectiveCoupling_list::find_or_create(std::string const& p)
{
   const auto found = std::find_if(
      std::begin(effective_coupling_list), std::end(effective_coupling_list),
      [&p](NeutralHiggsEffectiveCouplings const& effC) {
         return effC.particle == p;
      });
   if (found != std::end(effective_coupling_list)) {
      return *found;
   }
   auto& effC = effective_coupling_list.emplace_back();
   effC.particle = p;
   return effC;
}

void EffectiveCoupling_list::set_invisible_width(std::string const& p, double c)
{
   find_or_create(p).invWidth = c;
}

void EffectiveCoupling_list::add_invisible_width(std::string const& p, double c)
{
   find_or_create(p).invWidth += c;
}

void EffectiveCoupling_list::add_coupling(
   std::string const& p, std::array<int, 2> const& fs,
   std::pair<std::string, double> const& c, double partialW)
{
   auto& effC = find_or_create(p);
   if (const auto member = find_channel(real_couplings, fs, is_final_state)) {
      effC.*member = c;
      effC.undetectedWidth -= partialW;
   } else {
      warn_unknown_channel(fs);
   }
}

void EffectiveCoupling_list::add_coupling(
   std::string const& p, std::array<int, 2> const& fs,
   std::pair<std::string, std::complex<double>> const& c, double partialW)
{
   auto& effC = find_or_create(p);
   if (const auto member =
          find_channel(complex_couplings, fs, is_final_state)) {
      effC.*member = c;
      effC.undetectedWidth -= partialW;
   } else if (const auto width =
                 find_channel(lfv_widths, fs, is_final_state_or_conjugate)) {
      effC.*width += partialW;
      effC.undetectedWidth -= partialW;
   } else {
      warn_unknown_channel(fs);
   }
}

} // namespace flexiblesusy
