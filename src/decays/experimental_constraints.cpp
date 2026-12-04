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

#include <boost/math/distributions/chi_squared.hpp>
#include <boost/math/tools/toms748_solve.hpp>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <system_error>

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

double minChi2SM_hs(const double mhSM, std::string const& higgssignals_dataset) {
   const auto signals = Higgs::Signals {higgssignals_dataset};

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

} // namespace

/**
 * Sets the Higgs quartic coupling λ of the SM such that its Higgs pole
 * mass equals the given mass, within a relative precision of 1e-4.
 *
 * The SM Higgs pole mass increases monotonically with λ and is
 * negative (signed square root of a negative squared mass) for small
 * λ, where the loop corrections exceed the tree-level mass, so the
 * root of Mh(λ) - mass is bracketed by λ = 1e-4 and λ = 5 for all
 * masses between 1 GeV and 650 GeV.  The root is found with the
 * TOMS 748 algorithm.  On return, sm holds the DR-bar masses, the
 * EWSB solution and the Higgs pole mass at the λ found.
 *
 * @param sm SM, initialized from the input
 * @param mass Higgs pole mass to match
 * @param name name of the BSM particle (for error messages)
 */
void set_sm_lambda_to_match_bsm_mh(standard_model::Standard_model& sm,
                                   double mass, std::string const& name)
{
   static constexpr double mass_precision = 1e-4;
   static constexpr std::uintmax_t max_evaluations = 100;
   static constexpr double lambda_min = 1e-4;
   static constexpr double lambda_max = 5;

   double lambda_last = 0.; // λ of the last evaluation (state of sm)
   double lambda_best = 0.; // λ with the smallest |Mh - mass| so far
   double diff_best = std::numeric_limits<double>::infinity();

   const auto mh_minus_mass = [&](double lambda) {
      sm.set_Lambdax(lambda);
      sm.calculate_DRbar_masses(); // internally calls solve_ewsb_tree_level()
      sm.solve_ewsb();
      sm.calculate_Mhh_pole();
      lambda_last = lambda;
      const double diff = sm.get_physical().Mhh - mass;
      if (!std::isfinite(diff)) {
         throw std::runtime_error("Normalized Higgs effective couplings: SM "
                                  "Higgs pole mass is not finite for λSM = " +
                                  std::to_string(lambda) +
                                  " (SM equivalent of " + name + ").");
      }
      if (std::abs(diff) < diff_best) {
         diff_best = std::abs(diff);
         lambda_best = lambda;
      }
      return diff;
   };

   const auto converged = [&] { return diff_best <= mass_precision * mass; };

   const double diff_min = mh_minus_mass(lambda_min);
   const double diff_max = mh_minus_mass(lambda_max);

   if (!(diff_min < 0 && diff_max > 0) && !converged()) {
      throw std::runtime_error(
         "Normalized Higgs effective couplings: Cannot find a SM equivalent "
         "of " +
         name + " with mass " + std::to_string(mass) +
         " GeV: the SM Higgs pole mass is " + std::to_string(diff_min + mass) +
         " GeV for λSM = " + std::to_string(lambda_min) + " and " +
         std::to_string(diff_max + mass) +
         " GeV for λSM = " + std::to_string(lambda_max) + ".");
   }

   if (!converged()) {
      std::uintmax_t evaluations = max_evaluations;
      boost::math::tools::toms748_solve(
         mh_minus_mass, lambda_min, lambda_max, diff_min, diff_max,
         [&converged](double, double) { return converged(); }, evaluations);
   }

   // leave sm at the best λ found
   if (lambda_last != lambda_best) {
      mh_minus_mass(lambda_best);
   }

   if (!converged()) {
      throw std::runtime_error(
         "Normalized Higgs effective couplings: Cannot find a SM equivalent "
         "of " +
         name + " after " + std::to_string(max_evaluations) +
         " evaluations. "
         "Mass difference: " +
         std::to_string(mass) + " GeV (BSM) vs " +
         std::to_string(sm.get_physical().Mhh) +
         " GeV (SM) for λSM = " + std::to_string(lambda_best) + ".");
   }
}

double chi2_to_pval(double chi2BSM, double chi2SM, int d) {
   boost::math::chi_squared dist(d);
   const double pval = chi2BSM<=chi2SM ? 1 : boost::math::cdf(complement(dist, chi2BSM-chi2SM));
   return pval;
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
std::tuple<std::optional<SignalResult>, std::vector<std::tuple<int, double, double, std::string>>> call_higgstools(
   EffectiveCoupling_list const& bsm_input,
   Physical_input const& physical_input,
   std::string const& higgsbounds_dataset, std::string const& higgssignals_dataset) {

   // check location of databases
   // HiggsBounds
   if (higgsbounds_dataset.empty()) {
      throw SetupError("Need to specify location of HiggsBounds database");
   }

   auto pred = Higgs::Predictions();
   namespace HP = Higgs::predictions;

   for (auto const& el : bsm_input) {
      auto effc = HP::NeutralEffectiveCouplings {};
      auto& s = pred.addParticle(HP::BsmParticle(
         el.particle, HP::ECharge::neutral, to_higgstools_cp(el.CP)));
      s.setMass(el.mass);
      s.setMassUnc(relMassError*el.mass); // set mass uncertainty to 3%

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
      s.setDecayWidth(HP::Decay::emu,   el.emu_width);
      s.setDecayWidth(HP::Decay::etau,  el.etau_width);
      s.setDecayWidth(HP::Decay::mutau, el.mutau_width);

      // Higgs to LSP decay (if model contains one)
      s.setDecayWidth(HP::Decay::directInv, el.invWidth);

      // all remaining partial widths
      s.setDecayWidth("Undetected", "Undetected", el.get_undetected_width());
   }

   std::vector<std::tuple<int, double, double, std::string>> hb_return {};
   if (path_exists(higgsbounds_dataset)) {
      auto bounds = Higgs::Bounds {higgsbounds_dataset};
      auto hbResult = bounds(pred);
      for (auto const& _hb: hbResult.selectedLimits) {
         auto found = std::find_if(
            std::begin(bsm_input), std::end(bsm_input),
            [&_hb](auto const& el) { return el.particle==_hb.first; }
         );
         hb_return.push_back({found->pdgid, _hb.second.obsRatio(), _hb.second.expRatio(), _hb.second.limit()->to_string()});
      }
   } else if (higgsbounds_dataset.empty()) {
      WARNING("Warning: no HiggsBounds database provided");
   } else {
      WARNING("Warning: no HiggsBounds database at " + higgsbounds_dataset);
   }

   std::optional<SignalResult> hs_return;
   if (path_exists(higgssignals_dataset)) {
      const auto signals = Higgs::Signals {higgssignals_dataset};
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
