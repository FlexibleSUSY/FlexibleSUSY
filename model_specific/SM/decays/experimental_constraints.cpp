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

#include "decays/decay.hpp"
#include "decays/higgs_constraint_results.hpp"
#include "decays/standard_model_decays.hpp"
#include "error.hpp"
#include "experimental_constraints.hpp"
#include "logger.hpp"
#include "physical_input.hpp"

#include <gsl/gsl_min.h>
#include <gsl/gsl_errno.h>
#include <boost/math/distributions/chi_squared.hpp>

#include <algorithm>
#include <cmath>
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

/// HiggsBounds: the most sensitive limit for each particle of the predictions
std::vector<HiggsBoundsLimit>
higgsbounds_limits(HP::Predictions const& pred,
                   EffectiveCoupling_list const& bsm_input,
                   std::string const& higgsbounds_dataset)
{
   const auto& bounds = get_higgsbounds(higgsbounds_dataset);
   const auto hb_result = bounds(pred);
   std::vector<HiggsBoundsLimit> limits;
   for (auto const& [particle, limit] : hb_result.selectedLimits) {
      const auto found = std::find_if(
         std::cbegin(bsm_input), std::cend(bsm_input),
         // init-capture: clang < 16 can't capture a structured binding
         [&name = particle](auto const& el) { return el.particle == name; });
      if (found == std::cend(bsm_input)) {
         throw Error("HiggsBounds returned a limit for " + particle +
                     ", which is not among the effective couplings");
      }
      limits.push_back({.pdgid = found->pdgid,
                        .obsRatio = limit.obsRatio(),
                        .expRatio = limit.expRatio(),
                        .analysis = limit.limit()->to_string()});
   }
   return limits;
}

/// HiggsSignals: chi^2 of the predictions and p-values relative to the SM
/// with the Higgs mass of the physical input
SignalResult higgssignals_result(HP::Predictions const& pred,
                                 Physical_input const& physical_input,
                                 std::string const& higgssignals_dataset)
{
   const auto& signals = get_higgssignals(higgssignals_dataset);
   const double hs_chisq = signals(pred);
   const double mhSMref = physical_input.get(Physical_input::mh_pole);
   const double smChi2 = minChi2SM_hs(mhSMref, higgssignals_dataset);
   return {.ndof = signals.observableCount(),
           .mhRef = mhSMref,
           .chi2BSM = hs_chisq,
           .chi2SM = smChi2,
           .pval1d = chi2_to_pval(hs_chisq, smChi2, 1),
           .pval2d = chi2_to_pval(hs_chisq, smChi2, 2)};
}
#endif

#ifdef ENABLE_LILITH
/**
 * Sets the dlopen flags RTLD_NOW | RTLD_DEEPBIND of the Python interpreter
 * for the lifetime of the object and restores the previous flags afterwards.
 * The Python code runs in a namespace of its own, not in __main__, which
 * belongs to the user when FlexibleSUSY runs inside a Python interpreter.
 */
class Dlopen_flags_for_lilith
{
public:
   Dlopen_flags_for_lilith() : globals(PyDict_New())
   {
      PyObject* builtins = PyImport_ImportModule("builtins");
      if (globals != nullptr && builtins != nullptr) {
         PyDict_SetItemString(globals, "__builtins__", builtins);
      }
      Py_XDECREF(builtins);
      run("import os, sys\n"
          "old_flags = sys.getdlopenflags()\n"
          "if hasattr(os, 'RTLD_DEEPBIND'):\n"
          "    sys.setdlopenflags(os.RTLD_NOW | os.RTLD_DEEPBIND)\n");
   }
   ~Dlopen_flags_for_lilith()
   {
      run("sys.setdlopenflags(old_flags)\n");
      Py_XDECREF(globals);
   }
   Dlopen_flags_for_lilith(const Dlopen_flags_for_lilith&) = delete;
   Dlopen_flags_for_lilith(Dlopen_flags_for_lilith&&) = delete;
   Dlopen_flags_for_lilith& operator=(const Dlopen_flags_for_lilith&) = delete;
   Dlopen_flags_for_lilith& operator=(Dlopen_flags_for_lilith&&) = delete;

private:
   PyObject* globals; ///< namespace in which the Python code runs

   void run(const char* code) const
   {
      if (globals == nullptr) {
         return;
      }
      PyObject* result = PyRun_String(code, Py_file_input, globals, globals);
      if (result == nullptr) {
         PyErr_Clear();
      }
      Py_XDECREF(result);
   }
};

/// -2 log(L) of the SM Higgs boson with mass mhSM. It is calculated in the
/// BEST-QCD precision, whatever the precision of the BSM states: with all
/// reduced couplings equal to 1, LO changes it only by about 2e-7.
double minChi2SM_lilith(const double mhSM, const std::string& lilithdb)
{
   const std::string XMLinputstring =
      R"(<?xml version="1.0"?>
<lilithinput>
<reducedcouplings part="h">
<mass>)" +
      std::to_string(mhSM) + R"(</mass>
<C to="gammagamma">1.0</C>
<C to="Zgamma">1.0</C>
<C to="gg">1.0</C>
<C to="WW">1.0</C>
<C to="ZZ">1.0</C>
<C to="ff" part="re">1.0</C>
<C to="ff" part="im">0.0</C>
<precision>BEST-QCD</precision>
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
#ifdef ENABLE_LILITH
/**
 * Returns the couplings to Z and W, as written to Lilith's input.
 *
 * In the LO precision, Lilith 2 fails with "KeyError: 'VBF13'" if the
 * couplings differ by less than 1e-6: then it sets the VBF coupling to
 * C_W, but loads the form factors of the 13 TeV VBF coupling only if the
 * VBF coupling is missing. The couplings are therefore moved apart by
 * 1e-6 each, which changes the result by O(1e-6) relative.
 *
 * @param CZ coupling to Z
 * @param CW coupling to W
 * @param is_LO whether Lilith is called in the LO precision
 * @return couplings to Z and W as strings
 */
std::pair<std::string, std::string>
lilith_vector_boson_couplings(double CZ, double CW, bool is_LO)
{
   std::string sZ = std::to_string(CZ);
   std::string sW = std::to_string(CW);

   // compare the values Lilith reads, rounded to 6 digits
   if (is_LO && std::abs(std::stod(sW) - std::stod(sZ)) < 1.5e-6) {
      const double C = std::stod(sW);
      sZ = std::to_string(C - 1e-6);
      sW = std::to_string(C + 1e-6);
   }

   return {sZ, sW};
}
#endif

} // anonymous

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
      try {
         sm.initialise_from_input(qedqcd);
      } catch (const Error& error) {
         WARNING("Cannot construct normalization for effective coupling of " +
                 el.particle + ": " + error.what());
         continue;
      }
      set_sm_lambda_to_match_bsm_mh(sm, mass, el.particle);
      sm.calculate_pole_masses();

      if (sm.get_physical().Mhh > 0) {
         // calculate decays in the SM equivalent
         flexiblesusy::Standard_model_decays sm_decays(
            sm, qedqcd, physical_input, flexibledecay_settings);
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
void fill_higgstools_predictions(HP::Predictions& pred,
                                 EffectiveCoupling_list const& bsm_input)
{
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
   }

   // decays into other Higgs bosons, set after all states are added;
   // the remaining partial widths are undetected
   for (auto const& el : bsm_input) {
      auto& s = pred.particle(el.particle);
      double undetected_width = el.get_undetected_width();
      for (auto const& [decay, width] :
           decays_into_higgs_bosons(el, bsm_input)) {
         if (decay.chain_Z) {
            s.setDecayWidth(HP::ChainDecay::Z, decay.daughter1, width);
         } else {
            s.setDecayWidth(decay.daughter1, decay.daughter2, width);
         }
         undetected_width -= width;
      }
      s.setDecayWidth("Undetected", "Undetected",
                      std::max(undetected_width, 0.));
   }
}

std::tuple<std::optional<SignalResult>, std::vector<HiggsBoundsLimit>>
call_higgstools(EffectiveCoupling_list const& bsm_input,
                Physical_input const& physical_input,
                std::string const& higgsbounds_dataset,
                std::string const& higgssignals_dataset)
{
   if (higgsbounds_dataset.empty()) {
      throw SetupError("Need to specify location of HiggsBounds database");
   }

   auto pred = HP::Predictions();
   fill_higgstools_predictions(pred, bsm_input);

   std::vector<HiggsBoundsLimit> hb_return{};
   if (path_exists(higgsbounds_dataset)) {
      hb_return = higgsbounds_limits(pred, bsm_input, higgsbounds_dataset);
   } else {
      WARNING("Warning: no HiggsBounds database at " + higgsbounds_dataset);
   }

   std::optional<SignalResult> hs_return;
   if (path_exists(higgssignals_dataset)) {
      hs_return =
         higgssignals_result(pred, physical_input, higgssignals_dataset);
   } else if (higgssignals_dataset.empty()) {
      WARNING("Warning: no HiggsSignals database provided");
   } else {
      WARNING("Warning: no HiggsSignals database at " + higgssignals_dataset);
   }

   return {hs_return, hb_return};
}

std::vector<HiggsBoundsLimit>
call_higgsbounds(EffectiveCoupling_list const& bsm_input,
                 std::string const& higgsbounds_dataset)
{
   if (!path_exists(higgsbounds_dataset)) {
      throw SetupError("No HiggsBounds dataset at \"" + higgsbounds_dataset +
                       "\"");
   }
   auto pred = HP::Predictions();
   fill_higgstools_predictions(pred, bsm_input);
   return higgsbounds_limits(pred, bsm_input, higgsbounds_dataset);
}

SignalResult call_higgssignals(EffectiveCoupling_list const& bsm_input,
                               Physical_input const& physical_input,
                               std::string const& higgssignals_dataset)
{
   if (!path_exists(higgssignals_dataset)) {
      throw SetupError("No HiggsSignals dataset at \"" + higgssignals_dataset +
                       "\"");
   }
   auto pred = HP::Predictions();
   fill_higgstools_predictions(pred, bsm_input);
   return higgssignals_result(pred, physical_input, higgssignals_dataset);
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

   if (std::none_of(bsm_input.begin(), bsm_input.end(), use_in_lilith)) {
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
      const bool is_LO = el.CP != CP_property::even;
      const auto [CZ, CW] =
         lilith_vector_boson_couplings(el.ZZ.second, el.WW.second, is_LO);
      XMLinputstring += "<C to=\"ZZ\">" + CZ + "</C>\n";
      XMLinputstring += "<C to=\"WW\">" + CW + "</C>\n";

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
      const std::string orderAsStr = is_LO ? "LO" : "BEST-QCD";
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
    // crash, as it passes 32-bit integers.  The previous flags are restored
    // at the end, as they belong to the user when FlexibleSUSY runs inside a
    // Python interpreter (Python interface).
    const Dlopen_flags_for_lilith dlopen_flags;

    // Creating an object of the class Lilith: lilithcalc
    PyObject* lilithcalc = initialize_lilith(const_cast<char*>(lilith_db.c_str()));
    // reading user input XML string
    lilith_readuserinput(lilithcalc, const_cast<char*>(XMLinputstring.c_str()));
    // getting -2*log(L)
    const double my_likelihood = lilith_computelikelihood(lilithcalc);
    // getting ndf
    const std::size_t exp_ndf = static_cast<std::size_t>(lilith_exp_ndf(lilithcalc));
    const double mhSMref = physical_input.get(Physical_input::mh_pole);
    const double sm_likelihood = minChi2SM_lilith(mhSMref, lilith_db);

    const double pvalue1d = chi2_to_pval(my_likelihood, sm_likelihood, 1);
    const double pvalue2d = chi2_to_pval(my_likelihood, sm_likelihood, 2);
    const SignalResult res {exp_ndf, mhSMref, my_likelihood, sm_likelihood, pvalue1d, pvalue2d};

    return res;
}
#endif

} // flexiblesusy
