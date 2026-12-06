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
 * @file HiggsTools_interface.cpp
 *
 * @brief contains interface to HiggsTools
 */

#include "config.h"

#ifdef ENABLE_LILITH
#include "decays/lilith_interface.hpp"
#endif

#include "experimental_constraints.hpp"
#include "decays/decay.hpp"
#include "decays/standard_model_decays.hpp"
#include "error.hpp"
#include "logger.hpp"
#include "wrappers.hpp"

#include <gsl/gsl_min.h>
#include <gsl/gsl_errno.h>
#include <boost/math/distributions/chi_squared.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <optional>
#include <random>
#include <string>
#include <system_error>
#include <tuple>
#include <utility>
#include <vector>

#ifdef ENABLE_HIGGSTOOLS
#include "Higgs/Predictions.hpp"
#include "Higgs/Bounds.hpp"
#include "Higgs/Signals.hpp"
namespace HP = Higgs::predictions;
#endif

namespace flexiblesusy {

namespace {

#ifdef ENABLE_HIGGSTOOLS
/// converts the CP property to the one of HiggsTools
HP::CP to_higgstools_cp(CP_property cp)
{
   switch (cp) {
   case CP_property::even:
      return HP::CP::even;
   case CP_property::odd:
      return HP::CP::odd;
   case CP_property::undefined:
      return HP::CP::undefined;
   }
   throw SetupError("Unknown CP property of a Higgs boson");
}

/// doesn't throw if the existence of the path can't be determined
bool path_exists(const std::string& path) noexcept
{
   std::error_code ec;
   return std::filesystem::exists(path, ec);
}

// Whether to calculate the X->gaga and X->gg decay widths in terms of the
// effective tree-level couplings (calcHgamgam=calcggH=true) or by rescaling
// the X->gaga and X->gg decay by the squared of the effective gamgam and gg
// couplings (calcHgamgam=calcggH=false). True would make sense only if we
// would not compute those loop-induced decays ourself.
constexpr bool calcggH     = false;
constexpr bool calcHgamgam = false;

// relative BSM Higgs-like state mass uncertainty
// example: 0.03 means 3% uncertainty
constexpr double relMassError = 0.03;

// Ref. model for computing brs and xsections on the HiggsTools side
constexpr auto refModel = HP::ReferenceModel::SMHiggsInterp;

// HiggsTools identifies the final states of BSM decays by the ids of the
// particles in the predictions: a width set with setDecayWidth(id1, id2, w)
// (or with a ChainDecay and an id) is matched by HiggsBounds to the
// searches for these particles, with their masses and decays.  The id
// "Undetected" is a dummy, not a particle in the predictions and not
// special in HiggsTools: decays passed under it only add to the total
// width (and so lower the other BRs), and no search ever applies to them.
constexpr const char* undetected_id = "Undetected";

// Loading a dataset takes much longer than evaluating it (HBDataSet 1.7:
// 0.5 s vs. 2 ms), so the datasets are loaded once per path and kept
// for the lifetime of the process, which matters when the constraints
// are calculated for many points through the Mathematica or Python
// interface.  Changes of the dataset files after the first call are
// therefore not seen.

/// decay of a neutral Higgs boson into another one and a Z boson
/// (chain_Z), or into two of them, by their names
struct Decay_into_higgs_bosons {
   bool chain_Z{};
   std::string daughter1;
   std::string daughter2;
   bool operator<(Decay_into_higgs_bosons const& other) const
   {
      return std::tie(chain_Z, daughter1, daughter2) <
             std::tie(other.chain_Z, other.daughter1, other.daughter2);
   }
};

/// the partial widths of the decays of el into the Higgs bosons of
/// the list (both charge-conjugate final states summed up), which
/// HiggsTools takes as widths, as it has no effective couplings for them
std::map<Decay_into_higgs_bosons, double>
decays_into_higgs_bosons(NeutralHiggsEffectiveCouplings const& el,
                         EffectiveCoupling_list const& states)
{
   constexpr int Z_pdg = 23;

   const auto find_state = [&states](int pdgid) -> std::optional<std::string> {
      for (auto const& state : states) {
         if (state.pdgid != 0 && state.pdgid == std::abs(pdgid)) {
            return state.particle;
         }
      }
      return std::nullopt;
   };

   std::map<Decay_into_higgs_bosons, double> decays;
   for (auto const& [pids, width] : el.two_body_widths) {
      const auto state0 = find_state(pids[0]);
      const auto state1 = find_state(pids[1]);
      if (state0 && state1) {
         const auto names = std::minmax(*state0, *state1);
         decays[{.chain_Z = false,
                 .daughter1 = names.first,
                 .daughter2 = names.second}] += width;
      } else if (state0 && std::abs(pids[1]) == Z_pdg) {
         decays[{.chain_Z = true, .daughter1 = *state0}] += width;
      } else if (state1 && std::abs(pids[0]) == Z_pdg) {
         decays[{.chain_Z = true, .daughter1 = *state1}] += width;
      }
   }
   return decays;
}

const Higgs::Bounds& get_higgsbounds(std::string const& higgsbounds_dataset)
{
   static std::map<std::string, Higgs::Bounds> bounds;
   return bounds.try_emplace(higgsbounds_dataset, higgsbounds_dataset)
      .first->second;
}

const Higgs::Signals& get_higgssignals(std::string const& higgssignals_dataset)
{
   static std::map<std::string, Higgs::Signals> signals;
   return signals.try_emplace(higgssignals_dataset, higgssignals_dataset)
      .first->second;
}

double calculate_minChi2SM_hs(const double mhSM,
                              std::string const& higgssignals_dataset)
{
   const auto& signals = get_higgssignals(higgssignals_dataset);

   auto pred = Higgs::Predictions();
   auto& s = pred.addParticle(HP::BsmParticle("hSM", HP::ECharge::neutral, HP::CP::even));
   auto effc = HP::scaledSMlikeEffCouplings(1.0);
   s.setMass(mhSM);
   s.setMassUnc(0.);
   effectiveCouplingInput(
      s, effc,
      refModel,
      calcggH, calcHgamgam
   );
   return signals(pred);
}

/// chi^2 of the SM, which depends only on the Higgs mass and the dataset
double minChi2SM_hs(const double mhSM, std::string const& higgssignals_dataset)
{
   static std::map<std::pair<std::string, double>, double> chi2;
   const auto key = std::make_pair(higgssignals_dataset, mhSM);
   const auto it = chi2.find(key);
   if (it != chi2.end()) {
      return it->second;
   }
   const double result = calculate_minChi2SM_hs(mhSM, higgssignals_dataset);
   chi2.emplace(key, result);
   return result;
}
#endif

#ifdef ENABLE_LILITH
double minChi2SM_lilith(const double mhSM, bool cpEvenHiggs, const std::string& lilithdb) {

// Lilith fails in LO precision when ZZ = 1
// added tiny offset

   const std::string XMLinputstring =
      R"(<?xml version="1.0"?>
<lilithinput>
<reducedcouplings part="h">
<mass>)" + std::to_string(mhSM) + R"(</mass>
<C to="gammagamma">1.0</C>
<C to="Zgamma">1.0</C>
<C to="gg">1.0</C>
<C to="WW">1.0</C>
<C to="ZZ">1.00001</C>
<C to="ff" part="re">1.0</C>
<C to="ff" part="im">0.0</C>
<precision>)" + (cpEvenHiggs ? "BEST-QCD" : "LO") + R"(</precision>
<extraBR>
<BR to="invisible">0.0</BR>
<BR to="undetected">0.0</BR>
</extraBR>
</reducedcouplings>
</lilithinput>)";

   PyObject* lilithcalc2 = initialize_lilith(const_cast<char*>(lilithdb.c_str()));
   lilith_readuserinput(lilithcalc2, const_cast<char*>(XMLinputstring.c_str()));
   const double my_likelihood = lilith_computelikelihood(lilithcalc2);

   return my_likelihood;
}
#endif

void set_sm_settings_matching_bsm(
   standard_model::Standard_model& sm,
   Spectrum_generator_settings const& spectrum_generator_settings)
{
  sm.set_pole_mass_loop_order(static_cast<int>(spectrum_generator_settings.get(Spectrum_generator_settings::pole_mass_loop_order)));
  sm.set_ewsb_loop_order(static_cast<int>(spectrum_generator_settings.get(Spectrum_generator_settings::ewsb_loop_order)));
  sm.set_precision(spectrum_generator_settings.get(Spectrum_generator_settings::precision));
  sm.set_threshold_corrections(spectrum_generator_settings.get_threshold_corrections());
  sm.set_loop_corrections(spectrum_generator_settings.get_loop_corrections());
  sm.set_loops(static_cast<int>(spectrum_generator_settings.get(Spectrum_generator_settings::beta_loop_order)));

  Loop_corrections loop_corrections_;
  loop_corrections_.higgs_at_as = spectrum_generator_settings.get(Spectrum_generator_settings::higgs_2loop_correction_at_as);
  loop_corrections_.higgs_ab_as = spectrum_generator_settings.get(Spectrum_generator_settings::higgs_2loop_correction_ab_as);
  loop_corrections_.higgs_at_at = spectrum_generator_settings.get(Spectrum_generator_settings::higgs_2loop_correction_at_at);
  loop_corrections_.higgs_atau_atau = spectrum_generator_settings.get(Spectrum_generator_settings::higgs_2loop_correction_atau_atau);
  loop_corrections_.top_qcd = spectrum_generator_settings.get(Spectrum_generator_settings::top_pole_qcd_corrections);
  loop_corrections_.higgs_at_as_as = spectrum_generator_settings.get(Spectrum_generator_settings::higgs_3loop_correction_at_as2);
  loop_corrections_.higgs_ab_as_as = spectrum_generator_settings.get(Spectrum_generator_settings::higgs_3loop_correction_ab_as2);
  loop_corrections_.higgs_at_at_as = spectrum_generator_settings.get(Spectrum_generator_settings::higgs_3loop_correction_at2_as);
  loop_corrections_.higgs_at_at_at = spectrum_generator_settings.get(Spectrum_generator_settings::higgs_3loop_correction_at3);
  loop_corrections_.higgs_at_as_as_as = spectrum_generator_settings.get(Spectrum_generator_settings::higgs_4loop_correction_at_as3);
  sm.set_loop_corrections(loop_corrections_);

  sm.set_threshold_corrections(spectrum_generator_settings.get_threshold_corrections());
}

void set_sm_lambda_to_match_bsm_mh(standard_model::Standard_model& sm, double mass, std::string const& name) {

      // set SM λ such that mhSM == mass
      auto match_Higgs_mass = [&sm, mass](double x) {
         sm.set_Lambdax(x);
         sm.calculate_DRbar_masses(); // internally calls solve_ewsb_tree_level()
         sm.solve_ewsb();
         sm.calculate_Mhh_pole();
         return std::abs(sm.get_physical().Mhh - mass);
      };

      int status, iter = 0;
      static constexpr int max_iter = 100;
      const gsl_min_fminimizer_type *T;
      gsl_min_fminimizer *sGSL;
      // find λ in range [0, 5]
      double a = 0.0001, b = 5;
      // initial guess for the location of minimum: λ=(mass/v)^2/2
      double m = 0.5*Sqr(mass/247);

      // hack to pass lambda-function to GSL
      std::function<double(double)> f = std::bind(match_Higgs_mass, std::placeholders::_1);
      gsl_function F = {
         [](double d, void* vf) -> double {
            auto& f = *static_cast<std::function<double(double)>*>(vf);
            return f(d);
         },
         &f
      };

      // checked on a single point in the MRSSM2:
      //    brent seems faster and more accurate than quad_golden
      T = gsl_min_fminimizer_brent;
      sGSL = gsl_min_fminimizer_alloc (T);

      // gsl_min_fminimizer_set expects f(m) < f(a) && f(m) < f(b),
      // otherwise it returns GSL_EINVAL status.
      // In this case we randomly try different m from [max(a, 0.01m), min(b, 100m)]
      // until status != GSL_EINVAL
      gsl_error_handler_t * _error_handler = gsl_set_error_handler_off();
      status = gsl_min_fminimizer_set (sGSL, &F, m, a, b);
      if (status == GSL_EINVAL) {
         std::random_device rd;
         std::mt19937 gen(rd());
         std::uniform_real_distribution<> dis(std::max(a,1e-2*m), std::min(b,1e+2*m));
         int iterCount = 0;
         do {
            m = dis(gen);
            status = gsl_min_fminimizer_set (sGSL, &F, m, a, b);
            iterCount++;
         } while (status == GSL_EINVAL && iterCount < 100);
      }
      gsl_set_error_handler (_error_handler);

      static constexpr double mass_precision = 1e-4;

      do
      {
           iter++;
           status = gsl_min_fminimizer_iterate (sGSL);

           m = gsl_min_fminimizer_x_minimum (sGSL);
           a = gsl_min_fminimizer_x_lower (sGSL);
           b = gsl_min_fminimizer_x_upper (sGSL);
      }
      while (std::abs(1. - sm.get_physical().Mhh/mass) > mass_precision && iter < max_iter);

      gsl_min_fminimizer_free (sGSL);

      if (const double diff = std::abs(1. - sm.get_physical().Mhh/mass); diff > mass_precision) {
         throw std::runtime_error("Normalized Higgs effective couplings: Cannot find a SM equivalent of " + name +
                     " after " + std::to_string(iter+1) + "/" + std::to_string(max_iter) + " iterations. "
                     "Mass difference: " + std::to_string(mass) + " GeV (BSM) vs " +
                     std::to_string(sm.get_physical().Mhh) + " GeV (SM) for λSM = " + std::to_string(m) +
                     ". Difference: " + std::to_string(100*diff) + "%. ");
      }


}
} // anonymous

double chi2_to_pval(double chi2BSM, double chi2SM, int d) {
   boost::math::chi_squared dist(d);
   const double pval = chi2BSM<=chi2SM ? 1 : boost::math::cdf(complement(dist, chi2BSM-chi2SM));
   return pval;
}

double width_t_to_Hb(double mt, double mb, double mH, std::complex<double> cL,
                     std::complex<double> cR)
{
   if (mt <= mb + mH) {
      return 0.;
   }
   const double p =
      std::sqrt(Sqr(Sqr(mt) - Sqr(mb) - Sqr(mH)) - 4. * Sqr(mb * mH)) /
      (2. * mt);
   // sum over the spins of b, average over those of t (the colour
   // factor is 1)
   const double M2 =
      0.5 * ((std::norm(cL) + std::norm(cR)) * (Sqr(mt) + Sqr(mb) - Sqr(mH)) +
             4. * mt * mb * std::real(cL * std::conj(cR)));
   return p / (8. * Pi * Sqr(mt)) * M2;
}

double width_t_to_Wb(double mt, double mW, double GF, double abs_Vtb)
{
   if (mt <= mW) {
      return 0.;
   }
   const double x = Sqr(mW / mt);
   return GF * Cube(mt) / (8. * Sqrt(2.) * Pi) * Sqr(abs_Vtb) * Sqr(1. - x) *
          (1. + 2. * x);
}

double lep_charged_pair_ratio(double pL, double pR, double sw2, double mZ)
{
   // centre-of-mass energy of the LEP searches
   constexpr double sqrt_s = 200.;
   const double s = Sqr(sqrt_s);
   const double propagator_ratio = s / (s - Sqr(mZ));
   const auto sigma = [propagator_ratio](double pl, double pr) {
      return Sqr(1. + pl * propagator_ratio) + Sqr(1. + pr * propagator_ratio);
   };
   // charged Higgs of a 2HDM (T_3 = 1/2, Q = 1) and electrons in the SM
   const double cw2 = 1. - sw2;
   const double pL_2HDM = Sqr(0.5 - sw2) / (sw2 * cw2);
   const double pR_2HDM = -(0.5 - sw2) / cw2;
   return sigma(pL, pR) / sigma(pL_2HDM, pR_2HDM);
}

void set_br_t_to_Hb(std::vector<ChargedHiggsInput>& charged_input,
                    std::vector<double> const& widths_t_to_Hb,
                    double width_t_to_Wb)
{
   if (widths_t_to_Hb.size() != charged_input.size()) {
      throw SetupError(
         "set_br_t_to_Hb: " + std::to_string(widths_t_to_Hb.size()) +
         " widths for " + std::to_string(charged_input.size()) +
         " charged states");
   }
   double width_t = width_t_to_Wb;
   for (const double w : widths_t_to_Hb) {
      width_t += w;
   }
   for (std::size_t i = 0; i < charged_input.size(); ++i) {
      charged_input[i].br_t_to_Hb =
         width_t > 0. ? widths_t_to_Hb[i] / width_t : 0.;
   }
}

EffectiveCoupling_list get_normalized_effective_couplings(
   EffectiveCoupling_list const& bsm_input,
   Physical_input const& physical_input,
   softsusy::QedQcd const& qedqcd,
   Spectrum_generator_settings const& spectrum_generator_settings,
   FlexibleDecay_settings const& flexibledecay_settings)
{
   // make sure we don't compute input for the EFFHIGGSCOUPLINGS block in the
   // built in SM
   auto flexibledecay_settings_ = flexibledecay_settings;

   EffectiveCoupling_list normalized_effc_list;
   for (auto const& el : bsm_input) {

      const double mass = el.mass;
      // in the SM, λ = (mh/v)^2/2
      // for mh > 650 GeV this gives λ > 4
      // it probably makes no sense to use coupling strength modifiers in this case so we skip those particles
      // On the other hand there's a problem with finding a SM equivalent of very light states
      if (mass > 650 || mass < 1) {
         VERBOSE_MSG("Cannot construct normalization for effective coupling of " + el.particle + " with mass of " + std::to_string(mass) + " GeV");
         continue;
      }

      // create a SM equivalent to the BSM model, with mhSM == mass
      standard_model::Standard_model sm {};
      set_sm_settings_matching_bsm(sm, spectrum_generator_settings);
      sm.set_physical_input(physical_input);
      sm.initialise_from_input(qedqcd);
      set_sm_lambda_to_match_bsm_mh(sm, mass, el.particle);
      sm.calculate_pole_masses();

      if (sm.get_physical().Mhh > 0) {
         // calculate decays in the SM equivalent
         flexiblesusy::Standard_model_decays sm_decays(sm, qedqcd, physical_input, flexibledecay_settings_);
         sm_decays.calculate_decays();
         const auto sm_input = sm_decays.get_neutral_higgs_effc();

         // fermion channels are given as complex numbers
         // we normalize to real part of SM coupling
         // quarks
         NeutralHiggsEffectiveCouplings coups {el};
         coups.width_sm = sm_input[0].width;
         coups.dd.second = std::abs(sm_input[0].dd.second) > 0 ? el.dd.second/sm_input[0].dd.second.real() : 0.;
         coups.uu.second = std::abs(sm_input[0].uu.second) > 0 ? el.uu.second/sm_input[0].uu.second.real() : 0.;
         coups.ss.second = std::abs(sm_input[0].ss.second) > 0 ? el.ss.second/sm_input[0].ss.second.real() : 0.;
         coups.cc.second = std::abs(sm_input[0].cc.second) > 0 ? el.cc.second/sm_input[0].cc.second.real() : 0.;
         coups.bb.second = std::abs(sm_input[0].bb.second) > 0 ? el.bb.second/sm_input[0].bb.second.real() : 0.;
         using namespace std::complex_literals;
         coups.tt.second = std::abs(sm_input[0].tt.second) > 0 ? (std::abs(el.tt.second.real()) + 1i*std::abs(el.tt.second.imag()))/std::abs(sm_input[0].tt.second.real()) : 0.;
         // leptons
         coups.ee.second = std::abs(sm_input[0].ee.second)         > 0 ? el.ee.second/sm_input[0].ee.second.real()         : 0.;
         coups.mumu.second = std::abs(sm_input[0].mumu.second)     > 0 ? el.mumu.second/sm_input[0].mumu.second.real()     : 0.;
         coups.tautau.second = std::abs(sm_input[0].tautau.second) > 0 ? el.tautau.second/sm_input[0].tautau.second.real() : 0.;

         // gauge bosons
         coups.WW.second = std::abs(sm_input[0].WW.second)         > 0 ? el.WW.second/sm_input[0].WW.second         : 0.;
         coups.ZZ.second = std::abs(sm_input[0].ZZ.second)         > 0 ? el.ZZ.second/sm_input[0].ZZ.second         : 0.;
         coups.gamgam.second = std::abs(sm_input[0].gamgam.second) > 0 ? el.gamgam.second/sm_input[0].gamgam.second : 0.;
         coups.Zgam.second = std::abs(sm_input[0].Zgam.second)     > 0 ? el.Zgam.second/sm_input[0].Zgam.second     : 0.;
         coups.gg.second = std::abs(sm_input[0].gg.second)         > 0 ? el.gg.second/sm_input[0].gg.second         : 0.;

         coups.lam = std::abs(sm_input[0].lam)       > 0 ? el.lam/sm_input[0].lam       : 0.;
         normalized_effc_list.push_back(std::move(coups));
      }
   }

   return normalized_effc_list;
}

#ifdef ENABLE_HIGGSTOOLS
namespace
{

constexpr std::array<HP::Collider, 4> lhc_colliders{
   HP::Collider::LHC8, HP::Collider::LHC13, HP::Collider::LHC13p6,
   HP::Collider::LHC14};

double get_cxn(ChargedHiggsInput::LHC_cxn const& cxn, HP::Collider coll)
{
   switch (coll) {
   case HP::Collider::LHC8:
      return cxn.lhc8;
   case HP::Collider::LHC13:
      return cxn.lhc13;
   case HP::Collider::LHC13p6:
      return cxn.lhc13p6;
   case HP::Collider::LHC14:
      return cxn.lhc14;
   default:
      break;
   }
   return 0.;
}

void add_neutral_higgs(HP::Predictions& pred,
                       NeutralHiggsEffectiveCouplings const& el)
{
   auto effc = HP::NeutralEffectiveCouplings{};
   auto& s = pred.addParticle(HP::BsmParticle(el.particle, HP::ECharge::neutral,
                                              to_higgstools_cp(el.CP)));
   s.setMass(el.mass);
   s.setMassUnc(relMassError * el.mass); // set mass uncertainty to 3%

   // quarks
   effc.dd = el.dd.second;
   effc.uu = el.uu.second;
   effc.ss = el.ss.second;
   effc.cc = el.cc.second;
   effc.bb = el.bb.second;
   effc.tt = el.tt.second;

   // leptons
   effc.ee = el.ee.second;
   effc.mumu = el.mumu.second;
   effc.tautau = el.tautau.second;

   // gauge bosons
   effc.WW = el.WW.second;
   effc.ZZ = el.ZZ.second;
   effc.gamgam = el.gamgam.second;
   effc.Zgam = el.Zgam.second;
   effc.gg = el.gg.second;

   effc.lam = el.lam;

   effectiveCouplingInput(s, effc, refModel, calcggH, calcHgamgam);

   // HiggsTools has no effective couplings for these channels, only widths
   s.setDecayWidth(HP::Decay::emu, el.emu_width);
   s.setDecayWidth(HP::Decay::etau, el.etau_width);
   s.setDecayWidth(HP::Decay::mutau, el.mutau_width);

   // Higgs to LSP decay (if model contains one)
   s.setDecayWidth(HP::Decay::directInv, el.invWidth);
}

/// HiggsTools' decay mode of a singly or doubly charged state into
/// two SM particles, given by the absolute values of their PDG codes,
/// sorted in ascending order
std::optional<HP::Decay> to_higgstools_decay(int charge,
                                             std::array<int, 2> const& pids)
{
   using D = HP::Decay;
   static const std::map<std::array<int, 2>, D> singly{
      {{1, 2}, D::ud},      {{2, 3}, D::us},    {{2, 5}, D::ub},
      {{1, 4}, D::cd},      {{3, 4}, D::cs},    {{4, 5}, D::cb},
      {{5, 6}, D::tb},      {{11, 12}, D::enu}, {{13, 14}, D::munu},
      {{15, 16}, D::taunu}, {{23, 24}, D::WZ},  {{22, 24}, D::Wgam},
   };
   static const std::map<std::array<int, 2>, D> doubly{
      {{24, 24}, D::WWsamesign},    {{11, 11}, D::eesamesign},
      {{13, 13}, D::mumusamesign},  {{15, 15}, D::tautausamesign},
      {{11, 13}, D::emusamesign},   {{11, 15}, D::etausamesign},
      {{13, 15}, D::mutausamesign},
   };
   const auto& channels = charge == 1 ? singly : doubly;
   const auto it = channels.find(pids);
   if (it == channels.end()) {
      return std::nullopt;
   }
   return it->second;
}

/// passes the decays of a charged state to HiggsTools
///
/// @param pdg_to_name names of the BSM states known to HiggsTools, by
/// the absolute value of their PDG code
void set_charged_higgs_decays(HP::BsmParticle& s, ChargedHiggsInput const& el,
                              std::map<int, std::string> const& pdg_to_name)
{
   constexpr int W_pdg = 24;

   std::map<HP::Decay, double> sm_widths;
   std::map<std::string, double> chain_W_widths;
   std::map<std::array<std::string, 2>, double> bsm_widths;
   double undetected_width = 0.;

   for (auto const& d : el.decays) {
      // FlexibleDecay can give small negative widths, see
      // Decays_list::set_decay
      const double width = std::max(d.second.get_width(), 0.);
      auto const& pids = d.second.get_final_state_particle_ids();
      if (pids.size() != 2) {
         undetected_width += width;
         continue;
      }
      std::array<int, 2> abs_pids{std::abs(pids[0]), std::abs(pids[1])};
      std::sort(abs_pids.begin(), abs_pids.end());

      const auto name0 = pdg_to_name.find(abs_pids[0]);
      const auto name1 = pdg_to_name.find(abs_pids[1]);
      const bool bsm0 = name0 != pdg_to_name.end();
      const bool bsm1 = name1 != pdg_to_name.end();

      if (bsm0 && bsm1) {
         bsm_widths[{name0->second, name1->second}] += width;
      } else if (bsm0 && abs_pids[1] == W_pdg) {
         chain_W_widths[name0->second] += width;
      } else if (bsm1 && abs_pids[0] == W_pdg) {
         chain_W_widths[name1->second] += width;
      } else if (const auto decay = to_higgstools_decay(el.charge, abs_pids)) {
         sm_widths[*decay] += width;
      } else {
         undetected_width += width;
      }
   }

   for (auto const& [decay, width] : sm_widths) {
      s.setDecayWidth(decay, width);
   }
   for (auto const& [name, width] : chain_W_widths) {
      s.setDecayWidth(HP::ChainDecay::W, name, width);
   }
   for (auto const& [names, width] : bsm_widths) {
      s.setDecayWidth(names[0], names[1], width);
   }
   s.setDecayWidth(undetected_id, undetected_id, undetected_width);
}

/// sets the production cross sections of a singly charged state that
/// don't involve another BSM state
void set_singly_charged_higgs_cxns(HP::BsmParticle& s,
                                   ChargedHiggsInput const& el)
{
   namespace C = HP::EffectiveCouplingCxns;
   using P = HP::Production;
   const double m = el.mass;

   for (const auto coll : lhc_colliders) {
      // BR(t -> H+ b), set as a pseudo cross section
      s.setCxn(coll, P::brtHpb, el.br_t_to_Hb);
      s.setCxn(coll, P::Hpmtb,
               C::ppHpmtb(coll, m, el.kappa_t, el.kappa_b, el.br_t_to_Hb));

      // q qbar' -> H^+ and H^-
      const double qqHpm = C::udHp(coll, m, el.g_ud.left, el.g_ud.right) +
                           C::udHm(coll, m, el.g_ud.left, el.g_ud.right) +
                           C::usHp(coll, m, el.g_us.left, el.g_us.right) +
                           C::usHm(coll, m, el.g_us.left, el.g_us.right) +
                           C::ubHp(coll, m, el.g_ub.left, el.g_ub.right) +
                           C::ubHm(coll, m, el.g_ub.left, el.g_ub.right) +
                           C::cdHp(coll, m, el.g_cd.left, el.g_cd.right) +
                           C::cdHm(coll, m, el.g_cd.left, el.g_cd.right) +
                           C::csHp(coll, m, el.g_cs.left, el.g_cs.right) +
                           C::csHm(coll, m, el.g_cs.left, el.g_cs.right) +
                           C::cbHp(coll, m, el.g_cb.left, el.g_cb.right) +
                           C::cbHm(coll, m, el.g_cb.left, el.g_cb.right);
      s.setCxn(coll, P::qqHpm, qqHpm);

      // q qbar' -> H^± γ
      s.setCxn(coll, P::udHpgam,
               C::udHpgam(coll, m, el.g_ud.left, el.g_ud.right));
      s.setCxn(coll, P::usHpgam,
               C::usHpgam(coll, m, el.g_us.left, el.g_us.right));
      s.setCxn(coll, P::ubHpgam,
               C::ubHpgam(coll, m, el.g_ub.left, el.g_ub.right));
      s.setCxn(coll, P::cdHpgam,
               C::cdHpgam(coll, m, el.g_cd.left, el.g_cd.right));
      s.setCxn(coll, P::csHpgam,
               C::csHpgam(coll, m, el.g_cs.left, el.g_cs.right));
      s.setCxn(coll, P::cbHpgam,
               C::cbHpgam(coll, m, el.g_cb.left, el.g_cb.right));
      s.setCxn(coll, P::udHmgam,
               C::udHmgam(coll, m, el.g_ud.left, el.g_ud.right));
      s.setCxn(coll, P::usHmgam,
               C::usHmgam(coll, m, el.g_us.left, el.g_us.right));
      s.setCxn(coll, P::ubHmgam,
               C::ubHmgam(coll, m, el.g_ub.left, el.g_ub.right));
      s.setCxn(coll, P::cdHmgam,
               C::cdHmgam(coll, m, el.g_cd.left, el.g_cd.right));
      s.setCxn(coll, P::csHmgam,
               C::csHmgam(coll, m, el.g_cs.left, el.g_cs.right));
      s.setCxn(coll, P::cbHmgam,
               C::cbHmgam(coll, m, el.g_cb.left, el.g_cb.right));

      // no HiggsTools functions for these
      s.setCxn(coll, P::vbfHpm, get_cxn(el.cxn_vbf, coll));
      s.setCxn(coll, P::HpmW, get_cxn(el.cxn_W, coll));
      s.setCxn(coll, P::HpmZ, get_cxn(el.cxn_Z, coll));
   }

   // LEP cross sections are normalized; the reference model is ignored there
   s.setNormalizedCxn(HP::Collider::LEP, P::pair, el.lep_pair_ratio, refModel);
}

void add_charged_higgs(HP::Predictions& pred, ChargedHiggsInput const& el,
                       std::map<int, std::string> const& pdg_to_name)
{
   if (el.charge != 1 && el.charge != 2) {
      throw SetupError("HiggsTools: charge of " + el.particle +
                       " must be 1 or 2, but is " + std::to_string(el.charge));
   }
   const auto charge =
      el.charge == 1 ? HP::ECharge::single : HP::ECharge::doubly;
   auto& s =
      pred.addParticle(HP::BsmParticle(el.particle, charge, HP::CP::undefined));
   s.setMass(el.mass);
   // no mass uncertainty: with one, HiggsTools' default (cautious)
   // treatment of mass uncertainties doesn't apply limits on pairs of
   // identical particles, such as the LEP limits on H^+ H^-
   s.setMassUnc(0.);

   set_charged_higgs_decays(s, el, pdg_to_name);

   if (el.charge == 1) {
      set_singly_charged_higgs_cxns(s, el);
   }
   for (const auto coll : lhc_colliders) {
      s.setCxn(coll, HP::Production::pair, get_cxn(el.cxn_pair, coll));
   }
}

/// sets the cross sections for the production of a charged state
/// together with another BSM state; all states must have been added
bool has_particle(HP::Predictions const& pred, std::string const& id)
{
   const auto ids = pred.particleIds();
   return std::find(ids.cbegin(), ids.cend(), id) != ids.cend();
}

void set_charged_higgs_associated_cxns(HP::Predictions& pred,
                                       ChargedHiggsInput const& el)
{
   for (auto const& partner : el.neutral_partners) {
      if (!has_particle(pred, partner.particle)) {
         VERBOSE_MSG("HiggsTools: " + partner.particle +
                     " isn't passed to HiggsTools, "
                     "skipping pp -> " +
                     el.particle + " " + partner.particle);
         continue;
      }
      const double m_phi = pred.particle(partner.particle).mass();
      for (const auto coll : lhc_colliders) {
         pred.setBsmPairCxn(coll, el.particle, partner.particle,
                            HP::EffectiveCouplingCxns::ppHpmPhi(
                               coll, el.mass, m_phi, partner.coupling));
      }
   }

   for (auto const& partner : el.charged_partners) {
      if (!has_particle(pred, partner.particle)) {
         VERBOSE_MSG("HiggsTools: " + partner.particle +
                     " isn't passed to HiggsTools, "
                     "skipping pp -> " +
                     el.particle + " " + partner.particle);
         continue;
      }
      for (const auto coll : lhc_colliders) {
         pred.setBsmPairCxn(coll, el.particle, partner.particle,
                            get_cxn(partner.cxn, coll));
      }
   }
}

} // anonymous namespace

std::map<std::string, int>
fill_higgstools_predictions(HP::Predictions& pred,
                            EffectiveCoupling_list const& neutral_input,
                            std::vector<ChargedHiggsInput> const& charged_input)
{
   std::map<std::string, int> name_to_pdg;
   std::map<int, std::string> pdg_to_name;

   const auto register_state = [&](std::string const& name, int pdgid) {
      if (!name_to_pdg.emplace(name, pdgid).second) {
         throw SetupError("HiggsTools: state " + name + " is passed twice");
      }
      pdg_to_name.emplace(std::abs(pdgid), name);
   };

   for (auto const& el : neutral_input) {
      add_neutral_higgs(pred, el);
      register_state(el.particle, el.pdgid);
   }
   for (auto const& el : charged_input) {
      register_state(el.particle, el.pdgid);
   }
   for (auto const& el : charged_input) {
      add_charged_higgs(pred, el, pdg_to_name);
   }
   for (auto const& el : charged_input) {
      set_charged_higgs_associated_cxns(pred, el);
   }

   // decays of the neutral states into other Higgs bosons, set after
   // all states are added; the remaining partial widths are undetected
   for (auto const& el : neutral_input) {
      auto& s = pred.particle(el.particle);
      double undetected_width = el.get_undetected_width();
      for (auto const& [decay, width] :
           decays_into_higgs_bosons(el, neutral_input)) {
         if (decay.chain_Z) {
            s.setDecayWidth(HP::ChainDecay::Z, decay.daughter1, width);
         } else {
            s.setDecayWidth(decay.daughter1, decay.daughter2, width);
         }
         undetected_width -= width;
      }
      s.setDecayWidth(undetected_id, undetected_id,
                      std::max(undetected_width, 0.));
   }

   return name_to_pdg;
}

std::tuple<std::optional<SignalResult>, std::vector<std::tuple<int, double, double, std::string>>> call_higgstools(
   EffectiveCoupling_list const& bsm_input,
   Physical_input const& physical_input,
   std::string const& higgsbounds_dataset, std::string const& higgssignals_dataset) {
   return call_higgstools(bsm_input, {}, physical_input, higgsbounds_dataset,
                          higgssignals_dataset);
}

std::tuple<std::optional<SignalResult>,
           std::vector<std::tuple<int, double, double, std::string>>>
call_higgstools(EffectiveCoupling_list const& bsm_input,
                std::vector<ChargedHiggsInput> const& charged_input,
                Physical_input const& physical_input,
                std::string const& higgsbounds_dataset,
                std::string const& higgssignals_dataset)
{

   // check location of databases
   // HiggsBounds
   if (higgsbounds_dataset.empty()) {
      throw SetupError("Need to specify location of HiggsBounds database");
   }

   auto pred = Higgs::Predictions();
   const auto name_to_pdg =
      fill_higgstools_predictions(pred, bsm_input, charged_input);

   std::vector<std::tuple<int, double, double, std::string>> hb_return {};
   if (path_exists(higgsbounds_dataset)) {
      const auto& bounds = get_higgsbounds(higgsbounds_dataset);
      auto hbResult = bounds(pred);
      for (auto const& _hb: hbResult.selectedLimits) {
         hb_return.push_back({name_to_pdg.at(_hb.first), _hb.second.obsRatio(),
                              _hb.second.expRatio(),
                              _hb.second.limit()->to_string()});
      }
   } else if (higgsbounds_dataset.empty()) {
      WARNING("Warning: no HiggsBounds database provided");
   } else {
      WARNING("Warning: no HiggsBounds database at " + higgsbounds_dataset);
   }

   std::optional<SignalResult> hs_return;
   if (path_exists(higgssignals_dataset)) {
      const auto& signals = get_higgssignals(higgssignals_dataset);
      const double hs_chisq = signals(pred);
      const double mhSMref = physical_input.get(Physical_input::mh_pole);
      const double smChi2 = minChi2SM_hs(mhSMref, higgssignals_dataset);
      const double pvalue1d = chi2_to_pval(hs_chisq, smChi2, 1);
      const double pvalue2d = chi2_to_pval(hs_chisq, smChi2, 2);
      hs_return = {signals.observableCount(), mhSMref, hs_chisq, smChi2, pvalue1d, pvalue2d};
   } else if (higgssignals_dataset.empty()) {
      WARNING("Warning: no HiggsSignals database provided");
   } else {
      WARNING("Warning: no HiggsSinglas database at " + higgssignals_dataset);
   }

   return {hs_return, hb_return};
}
#endif

#ifdef ENABLE_LILITH
std::optional<SignalResult> call_lilith(
   EffectiveCoupling_list const& bsm_input,
   Physical_input const& physical_input,
   std::string const& lilith_db) {

   // Lilith requires Higgs mass to be in range [123, 128].
   // A state with a zero width has only vanishing couplings, so it gives no signal.
   // It has to be left out, as Lilith's result would be NaN because of a division by
   // its width, even if there are other Higgs bosons.
   const auto use_in_lilith = [](NeutralHiggsEffectiveCouplings const& el) {
      return el.mass >= 123.0 && el.mass <= 128.0 && el.width != 0.;
   };

   bool higgs_in_range = false;
   bool cpEvenHiggs = false;
   for (auto const& el : bsm_input) {
      if (use_in_lilith(el)) {
         higgs_in_range = true;
         cpEvenHiggs = (el.CP == CP_property::even);
      }
   }
   if (!higgs_in_range) {
      return std::nullopt;
   }

   std::string XMLinputstring;
   XMLinputstring += "<?xml version=\"1.0\"?>\n";
   XMLinputstring += "<lilithinput>\n";

   for (auto const& el : bsm_input) {

      if (!use_in_lilith(el)) continue;

      const double mh = el.mass;

      XMLinputstring += "<reducedcouplings part=\"" + el.particle +  "\">\n";
      XMLinputstring += "<mass>" + std::to_string(mh) + "</mass>\n";

      // massless gauge bosons
      XMLinputstring += "<C to=\"gammagamma\">" + std::to_string(el.gamgam.second) + "</C>\n";
      XMLinputstring += "<C to=\"Zgamma\">" + std::to_string(el.Zgam.second) + "</C>\n";
      // the same reduce coupling for production and decay for gluons
      XMLinputstring += "<C to=\"gg\">" + std::to_string(el.gg.second) + "</C>\n";

      // massive gauge bosons
      XMLinputstring += "<C to=\"ZZ\">" + std::to_string(el.ZZ.second) + "</C>\n";
      XMLinputstring += "<C to=\"WW\">" + std::to_string(el.WW.second) + "</C>\n";

      // fermions
      // tt
      XMLinputstring += "<C to=\"tt\" part=\"re\">" + std::to_string(std::real(el.tt.second)) + "</C>\n";
      XMLinputstring += "<C to=\"tt\" part=\"im\">" + std::to_string(std::imag(el.tt.second)) + "</C>\n";
      // cc
      XMLinputstring += "<C to=\"cc\" part=\"re\">" + std::to_string(std::real(el.cc.second)) + "</C>\n";
      XMLinputstring += "<C to=\"cc\" part=\"im\">" + std::to_string(std::imag(el.cc.second)) + "</C>\n";
      // bb
      XMLinputstring += "<C to=\"bb\" part=\"re\">" + std::to_string(std::real(el.bb.second)) + "</C>\n";
      XMLinputstring += "<C to=\"bb\" part=\"im\">" + std::to_string(std::imag(el.bb.second)) + "</C>\n";
      // tautau
      XMLinputstring += "<C to=\"tautau\" part=\"re\">" + std::to_string(std::real(el.tautau.second)) + "</C>\n";
      XMLinputstring += "<C to=\"tautau\" part=\"im\">" + std::to_string(std::imag(el.tautau.second)) + "</C>\n";
      // mumu
      XMLinputstring += "<C to=\"mumu\" part=\"re\">" + std::to_string(std::real(el.mumu.second)) + "</C>\n";
      XMLinputstring += "<C to=\"mumu\" part=\"im\">" + std::to_string(std::imag(el.mumu.second)) + "</C>\n";

      // in the BEST-QCD mode, only the real part of the coupling is taken into account (see 1502.04138)
      const std::string orderAsStr =
         (el.CP == CP_property::even ? "BEST-QCD" : "LO");
      XMLinputstring += "<precision>" + orderAsStr + "</precision>\n";

      const double BRinv = el.invWidth/el.width;
      const double BRund = el.get_undetected_width()/el.width;
      XMLinputstring += "<extraBR>\n";
         XMLinputstring += "<BR to=\"invisible\">" + std::to_string(BRinv) + "</BR>\n";
         XMLinputstring += "<BR to=\"undetected\">" + std::to_string(BRund) + "</BR>\n";
      XMLinputstring += "</extraBR>\n";

      XMLinputstring += "</reducedcouplings>\n";
    }

    XMLinputstring += "</lilithinput>\n";
    VERBOSE_MSG("Lilith input: \n" << XMLinputstring);

    // Python stays initialized for the lifetime of the process, because numpy
    // can't be imported again after Py_Finalize. This function can be called
    // repeatedly through the Mathematica interface.
    Py_Initialize();

    // A Mathematica kernel exposes its ILP64 MKL under the standard BLAS and
    // LAPACK names. Without RTLD_DEEPBIND, numpy can resolve these to MKL and
    // crash, as it passes 32-bit integers.
    PyRun_SimpleString(
       "import os, sys\n"
       "if hasattr(os, 'RTLD_DEEPBIND'):\n"
       "    sys.setdlopenflags(os.RTLD_NOW | os.RTLD_DEEPBIND)\n");

    // Creating an object of the class Lilith: lilithcalc
    PyObject* lilithcalc = initialize_lilith(const_cast<char*>(lilith_db.c_str()));
    // reading user input XML string
    lilith_readuserinput(lilithcalc, const_cast<char*>(XMLinputstring.c_str()));
    // getting -2*log(L)
    const double my_likelihood = lilith_computelikelihood(lilithcalc);
    // getting ndf
    const std::size_t exp_ndf = static_cast<std::size_t>(lilith_exp_ndf(lilithcalc));
    const double mhSMref = physical_input.get(Physical_input::mh_pole);
    const double sm_likelihood = minChi2SM_lilith(mhSMref, cpEvenHiggs, lilith_db);

    const double pvalue1d = chi2_to_pval(my_likelihood, sm_likelihood, 1);
    const double pvalue2d = chi2_to_pval(my_likelihood, sm_likelihood, 2);
    const SignalResult res {exp_ndf, mhSMref, my_likelihood, sm_likelihood, pvalue1d, pvalue2d};

    return res;
}
#endif

} // flexiblesusy
