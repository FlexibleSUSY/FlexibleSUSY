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
#include <gsl/gsl_math.h>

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

   // a non-finite partial width makes the total width non-finite, also if
   // set_decay() replaced it by a finite one afterwards, so the total width
   // must be recalculated rather than corrected
   if (!std::isfinite(total_width)) {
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

struct HVV_4body_integral {
   double value{};
   double error{};
   int status{GSL_SUCCESS};
};

/// integrand f(t) on [a, b] after the substitution t = b - (b - a) u^2
struct Sqrt_endpoint_integrand {
   const gsl_function* f{nullptr};
   double a{};
   double b{};

   static double eval(double u, void* params)
   {
      const auto* p = static_cast<const Sqrt_endpoint_integrand*>(params);
      const double length = p->b - p->a;
      const double t = p->b - length * u * u;
      return GSL_FN_EVAL(p->f, t) * 2. * length * u;
   }
};

/**
 * Integrates f over [a, b] with adaptive Gauss-Kronrod (21 points).
 *
 * If f behaves like sqrt(b - t) at the upper limit, as at a kinematic
 * boundary, the substitution t = b - (b - a) u^2 gives a smooth integrand,
 * which needs far fewer subdivisions.
 */
HVV_4body_integral integrate(const gsl_function& f, double a, double b,
                             bool sqrt_at_upper_limit, double rel_tolerance,
                             gsl_integration_workspace* workspace)
{
   HVV_4body_integral result;

   if (sqrt_at_upper_limit) {
      Sqrt_endpoint_integrand substituted{.f = &f, .a = a, .b = b};
      gsl_function g;
      g.function = &Sqrt_endpoint_integrand::eval;
      g.params = &substituted;
      result.status = gsl_integration_qag(
         &g, 0., 1., 0., rel_tolerance, hVV_4body_max_intervals,
         GSL_INTEG_GAUSS21, workspace, &result.value, &result.error);
   } else {
      result.status = gsl_integration_qag(
         &f, a, b, 0., rel_tolerance, hVV_4body_max_intervals,
         GSL_INTEG_GAUSS21, workspace, &result.value, &result.error);
   }

   return result;
}

struct HVV_4body_parameters {
   double mH{};
   double mH_sq{};
   double mV_sq{};
   double mV_GammaV{};
   double t_min{}; ///< t at q^2 = 0
   gsl_integration_workspace* inner_workspace{nullptr};
   double q1_sq{};

   double t_from_q_sq(double q_sq) const { return std::atan((q_sq - mV_sq)/mV_GammaV); }
   double q_sq_from_t(double t) const { return mV_sq + mV_GammaV*std::tan(t); }
};

double hVV_4body_inner(double t2, void* params)
{
   const auto* p = static_cast<const HVV_4body_parameters*>(params);
   const double x1 = p->q1_sq / p->mH_sq;
   const double x2 = p->q_sq_from_t(t2) / p->mH_sq;
   const double kl = KallenLambda(1., x1, x2);

   return kl > 0. ? std::sqrt(kl) * (kl + 12. * x1 * x2) : 0.;
}

/// integral over q2 < min(q1, mH - q1) for given q1
double hVV_4body_outer(double t1, void* params)
{
   auto* p = static_cast<HVV_4body_parameters*>(params);
   p->q1_sq = p->q_sq_from_t(t1);

   if (p->q1_sq <= 0. || p->q1_sq >= p->mH_sq) {
      return 0.;
   }

   const double q1 = std::sqrt(p->q1_sq);
   // beyond q1 = mH/2 the upper limit is the kinematic boundary
   const bool at_boundary = 2. * q1 > p->mH;
   const double q2_max = at_boundary ? p->mH - q1 : q1;

   gsl_function inner;
   inner.function = &hVV_4body_inner;
   inner.params = params;

   return integrate(inner, p->t_min, p->t_from_q_sq(Sqr(q2_max)), at_boundary,
                    hVV_4body_rel_tolerance / 3., p->inner_workspace)
      .value;
}

} // anonymous namespace

/**
 * Integral over the virtualities of both vector bosons in H -> V* V*.
 *
 * The substitution q^2 = mV^2 + mV GammaV tan(t) turns each Breit-Wigner
 * factor times dq^2 into dt, which removes the resonance peaks from the
 * integrand.
 *
 * The integrand is symmetric in q1 <-> q2, so only the region q2 < q1 is
 * integrated.  The outer integral is split at q1 = mH/2, where the upper
 * limit of q2 changes from q1 to the kinematic boundary q1 + q2 = mH.  The
 * integrand vanishes like a square root at that boundary, which a
 * substitution removes (see integrate()).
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

   HVV_4body_parameters params{
      .mH = mH,
      .mH_sq = Sqr(mH),
      .mV_sq = Sqr(mV),
      .mV_GammaV = mV * GammaV,
      .inner_workspace = inner_workspace.get(),
   };
   params.t_min = params.t_from_q_sq(0.);
   const double t_half = params.t_from_q_sq(0.25 * params.mH_sq);
   const double t_max = params.t_from_q_sq(params.mH_sq);

   gsl_function outer;
   outer.function = &hVV_4body_outer;
   outer.params = &params;

   // By default, GSL aborts if the requested precision is not reached.
   // The caller checks the error estimate instead.
   gsl_error_handler_t* error_handler = gsl_set_error_handler_off();
   const HVV_4body_integral below_half =
      integrate(outer, params.t_min, t_half, false, hVV_4body_rel_tolerance,
                outer_workspace.get());
   const HVV_4body_integral above_half =
      integrate(outer, t_half, t_max, true, hVV_4body_rel_tolerance,
                outer_workspace.get());
   gsl_set_error_handler(error_handler);

   // factor 2 from the region q2 > q1
   HVV_4body_result result{
      .value = 2. * (below_half.value + above_half.value),
      .error = 2. * (below_half.error + above_half.error),
   };

   if (below_half.status != GSL_SUCCESS || above_half.status != GSL_SUCCESS) {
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

void NeutralHiggsEffectiveCouplings::set_widths(Decays_list const& decays)
{
   width = decays.get_total_width();
   calculate_undetected_br();
   set_two_body_widths(decays);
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
   std::array<int, 2> final_state; ///< PDG codes
   Member member;
};

/// channels whose coupling is passed as a real number
constexpr std::array<Channel<Real_coupling>, 5> real_couplings = {{
   {{21, 21}, &NeutralHiggsEffectiveCouplings::gg},
   {{22, 22}, &NeutralHiggsEffectiveCouplings::gamgam},
   {{23, 23}, &NeutralHiggsEffectiveCouplings::ZZ},
   {{-24, 24}, &NeutralHiggsEffectiveCouplings::WW},
   {{22, 23}, &NeutralHiggsEffectiveCouplings::Zgam},
}};

/// channels whose coupling is passed as a complex number
constexpr std::array<Channel<Complex_coupling>, 9> complex_couplings = {{
   {{-1, 1}, &NeutralHiggsEffectiveCouplings::dd},
   {{-2, 2}, &NeutralHiggsEffectiveCouplings::uu},
   {{-3, 3}, &NeutralHiggsEffectiveCouplings::ss},
   {{-4, 4}, &NeutralHiggsEffectiveCouplings::cc},
   {{-5, 5}, &NeutralHiggsEffectiveCouplings::bb},
   {{-6, 6}, &NeutralHiggsEffectiveCouplings::tt},
   {{-11, 11}, &NeutralHiggsEffectiveCouplings::ee},
   {{-13, 13}, &NeutralHiggsEffectiveCouplings::mumu},
   {{-15, 15}, &NeutralHiggsEffectiveCouplings::tautau},
}};

/// lepton flavour violating channels, for which only the sum of the
/// partial widths of both charge combinations is passed
constexpr std::array<Channel<Width>, 3> lfv_widths = {{
   {{-11, 13}, &NeutralHiggsEffectiveCouplings::emu_width},
   {{-11, 15}, &NeutralHiggsEffectiveCouplings::etau_width},
   {{-13, 15}, &NeutralHiggsEffectiveCouplings::mutau_width},
}};

/// whether the final states agree, in any order of the particles
bool is_final_state(std::array<int, 2> const& fs, std::array<int, 2> const& ref)
{
   return std::is_permutation(fs.begin(), fs.end(), ref.begin(), ref.end());
}

/// whether the final states agree up to charge conjugation
bool is_final_state_or_conjugate(std::array<int, 2> const& fs,
                                 std::array<int, 2> const& ref)
{
   return is_final_state(fs, ref) || is_final_state({-fs[0], -fs[1]}, ref);
}

template <typename Member, std::size_t N>
Member find_channel(std::array<Channel<Member>, N> const& channels,
                    std::array<int, 2> const& fs,
                    bool (*matches)(std::array<int, 2> const&,
                                    std::array<int, 2> const&))
{
   for (auto const& ch : channels) {
      if (matches(fs, ch.final_state)) {
         return ch.member;
      }
   }
   return nullptr;
}

/// the partial width as it enters the total width in the end: channels
/// with a non-finite or negative width are removed from the total width
/// (see Decays_list::remove_non_finite_widths() and
/// remove_unphysical_negative_widths())
double physical_width(double partial_width)
{
   return std::isfinite(partial_width) ? std::max(partial_width, 0.) : 0.;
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
   find_or_create(p).invWidth = physical_width(c);
}

void EffectiveCoupling_list::add_invisible_width(std::string const& p, double c)
{
   find_or_create(p).invWidth += physical_width(c);
}

void EffectiveCoupling_list::add_coupling(
   std::string const& p, std::array<int, 2> const& fs,
   std::pair<std::string, double> const& c, double partialW)
{
   auto& effC = find_or_create(p);
   if (const auto member = find_channel(real_couplings, fs, is_final_state)) {
      effC.*member = c;
      effC.undetectedWidth -= physical_width(partialW);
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
      effC.undetectedWidth -= physical_width(partialW);
   } else if (const auto width =
                 find_channel(lfv_widths, fs, is_final_state_or_conjugate)) {
      effC.*width += physical_width(partialW);
      effC.undetectedWidth -= physical_width(partialW);
   } else {
      warn_unknown_channel(fs);
   }
}

} // namespace flexiblesusy
