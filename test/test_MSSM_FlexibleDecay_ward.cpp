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
 * Ward identity of the generated 1-loop amplitudes h -> gamma gamma and
 * h -> gamma Z.  For an external photon gauge invariance requires
 *
 *    form_factor_g = -(p1.p2) form_factor_21 ,
 *
 * exactly if all masses (internal, and of the external Higgs and Z) are
 * the tree-level masses after tree-level EWSB.  In Feynman gauge the W
 * loops use triple- and four-vector, momentum-difference, ghost and
 * scalar-vector-vector vertices, and the sfermion and charged Higgs
 * loops scalar-scalar-vector-vector vertices, so the test checks their
 * translation to the CXXDiagrams vertex methods (meta/Decays.m,
 * ConvertCouplingToCPP).
 *
 * Ward identity of the generated 1-loop amplitudes Chi(j) -> Chi(i) gamma,
 * Cha(1) -> Cha(0) gamma and Glu -> Chi(i) g.  For
 *
 *    M = ubar(k) [eps*.gamma (gam_left PL + gam_right PR)
 *                 + eps*.p (p_1 PL + p_2 PR)] u(p)
 *
 * with p^2 = M^2, k^2 = m^2 and a massless vector, q.M = 0 requires
 *
 *    gam_left  = -(m p_1 + M p_2)/2,   gam_right = -(M p_1 + m p_2)/2 ,
 *
 * which checks the generic F -> F V diagrams, including those with the
 * self-energy on an external fermion leg, and their Majorana fermion
 * flow.
 */

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_MSSM_FlexibleDecay_ward

#include <boost/test/unit_test.hpp>

#include "MSSM_input_parameters.hpp"
#include "MSSM_mass_eigenstates.hpp"
#include "MSSM_slha_io.hpp"
#include "MSSM_two_scale_spectrum_generator.hpp"
#include "cxx_qft/MSSM_context_base.hpp"
#include "cxx_qft/MSSM_fields.hpp"
#include "decays/MSSM_decays.hpp"

#include "decays/decay_amplitudes.hpp"
#include "decays/flexibledecay_problems.hpp"
#include "decays/flexibledecay_settings.hpp"
#include "lowe.h"
#include "physical_input.hpp"
#include "spectrum_generator_settings.hpp"

#include <Eigen/Core>

#include <complex>
#include <string>

using namespace flexiblesusy;
using namespace flexiblesusy::MSSM_cxx_diagrams;

namespace
{

/// |form_factor_g/(-(p1.p2) form_factor_21) - 1|
template <typename Amplitude>
double ward_violation(const Amplitude& amp, double p1p2)
{
   return std::abs(amp.form_factor_g / (-p1p2 * amp.form_factor_21) - 1.);
}

/// MSSM point with tree-level EWSB and tree-level masses everywhere
struct Tree_level_point {
   MSSM_mass_eigenstates model;
   softsusy::QedQcd qedqcd;
   Physical_input physical_input;
};

Tree_level_point make_tree_level_point()
{
   MSSM_slha_io slha_io;
   slha_io.read_from_file("model_files/MSSM/LesHouches.in.MSSM");

   softsusy::QedQcd qedqcd;
   Physical_input physical_input;
   Spectrum_generator_settings settings;
   MSSM_input_parameters input;
   slha_io.fill(settings);
   // the loop library of FLEXIBLESUSY_LOOP_LIBRARY, not the input's
   // softsusy, which can't calculate the loop-induced decays
   settings.set(Spectrum_generator_settings::loop_library, -1.);
   slha_io.fill(qedqcd);
   slha_io.fill(physical_input);
   slha_io.fill(input);

   // heavy SUSY spectrum, light Higgs boson not too close to MZ
   const double m0sq = 1e6;
   input.mHd2IN = m0sq;
   input.mHu2IN = m0sq;
   for (auto* m2 : {&input.mq2Input, &input.ml2Input, &input.md2Input,
                    &input.mu2Input, &input.me2Input}) {
      *m2 = m0sq * Eigen::Matrix<double, 3, 3>::Identity();
   }
   input.MassBInput = 2000.;
   input.MassWBInput = 2000.;
   input.MassGInput = 2000.;
   input.Auij(2, 2) = -4000.;

   MSSM_spectrum_generator<Two_scale> spectrum_generator;
   spectrum_generator.set_settings(settings);
   spectrum_generator.run(qedqcd, input);
   BOOST_REQUIRE(!spectrum_generator.get_problems().have_problem());

   // tree-level EWSB and tree-level masses everywhere
   MSSM_mass_eigenstates model = spectrum_generator.get_model();
   model.solve_ewsb_tree_level();
   model.calculate_DRbar_masses();
   auto physical = model.get_physical();
   physical.Mhh = model.get_Mhh();
   physical.MChi = model.get_MChi();
   physical.MCha = model.get_MCha();
   physical.MGlu = model.get_MGlu();
   model.set_physical(physical);

   // the external Z of S -> gamma Z has the pole mass of qedqcd
   auto qedqcd_tree = qedqcd;
   qedqcd_tree.setPoleMZ(model.get_MVZ());

   return {
      .model = model, .qedqcd = qedqcd_tree, .physical_input = physical_input};
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_ward_identity_S_to_gamma_gamma_and_gamma_Z)
{
   const auto point = make_tree_level_point();
   const MSSM_mass_eigenstates& model = point.model;

   const MSSM_decays decays(model, point.qedqcd, point.physical_input,
                            FlexibleDecay_settings());
   const context_base context{&model};

   const double mz = model.get_MVZ();

   for (int i = 0; i < 2; i++) {
      const double mh = model.get_Mhh(i);
      BOOST_TEST_MESSAGE("hh(" << i << "): m = " << mh << ", MZ = " << mz);
      BOOST_REQUIRE_GT(std::abs(mh - mz), 1.);

      const auto aa =
         decays.calculate_amplitude<fields::hh, fields::VP, fields::VP>(
            context, {i}, {}, {});
      const auto az =
         decays.calculate_amplitude<fields::hh, fields::VP, fields::VZ>(
            context, {i}, {}, {});

      BOOST_REQUIRE_GT(std::abs(aa.form_factor_21), 0.);
      BOOST_REQUIRE_GT(std::abs(az.form_factor_21), 0.);

      BOOST_CHECK_SMALL(ward_violation(aa, 0.5 * mh * mh), 1e-8);
      BOOST_CHECK_SMALL(ward_violation(az, 0.5 * (mh * mh - mz * mz)), 1e-6);
   }
}

namespace
{

/// relative violation of the Ward identity of F -> F gamma/g
double ward_violation_FFV(const Decay_amplitude_FFV& amp)
{
   const double M = amp.m_decay;
   const double m = amp.m_fermion;
   const auto gl = -0.5 * (m * amp.form_factor_p_1 + M * amp.form_factor_p_2);
   const auto gr = -0.5 * (M * amp.form_factor_p_1 + m * amp.form_factor_p_2);
   return (std::abs(amp.form_factor_gam_left - gl) +
           std::abs(amp.form_factor_gam_right - gr)) /
          (std::abs(gl) + std::abs(gr));
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_ward_identity_F_to_F_gamma_and_F_g)
{
   const auto point = make_tree_level_point();
   const MSSM_mass_eigenstates& model = point.model;

   const MSSM_decays decays(model, point.qedqcd, point.physical_input,
                            FlexibleDecay_settings());
   const context_base context{&model};

   for (int j = 1; j < 4; j++) {
      for (int i = 0; i < j; i++) {
         const auto amp =
            decays.calculate_amplitude<fields::Chi, fields::Chi, fields::VP>(
               context, {j}, {i}, {});
         BOOST_TEST_MESSAGE(
            "Chi(" << j << ") -> Chi(" << i << ") gamma: M = " << amp.m_decay
                   << ", m = " << amp.m_fermion << ", p_1 = "
                   << amp.form_factor_p_1 << ", p_2 = " << amp.form_factor_p_2
                   << ", gam_left = " << amp.form_factor_gam_left
                   << ", gam_right = " << amp.form_factor_gam_right);
         BOOST_REQUIRE_GT(
            std::abs(amp.form_factor_p_1) + std::abs(amp.form_factor_p_2), 0.);
         // 1e-12 typically; Chi(3) -> Chi(2) gamma (M - m = 2.4 GeV) gives
         // 1e-7, as the Passarino-Veltman reduction of the 3-point
         // functions loses digits for small Gram determinants ~ (M^2 - m^2)^2
         BOOST_CHECK_SMALL(ward_violation_FFV(amp), 1e-6);
      }
   }

   {
      const auto amp =
         decays.calculate_amplitude<fields::Cha, fields::Cha, fields::VP>(
            context, {1}, {0}, {});
      BOOST_TEST_MESSAGE("Cha(1) -> Cha(0) gamma: M = "
                         << amp.m_decay << ", m = " << amp.m_fermion
                         << ", p_1 = " << amp.form_factor_p_1
                         << ", p_2 = " << amp.form_factor_p_2
                         << ", gam_left = " << amp.form_factor_gam_left
                         << ", gam_right = " << amp.form_factor_gam_right);
      // the photon also couples to the external charginos, so this
      // checks the diagrams with self-energies on the external legs
      BOOST_REQUIRE_GT(
         std::abs(amp.form_factor_p_1) + std::abs(amp.form_factor_p_2), 0.);
      BOOST_CHECK_SMALL(ward_violation_FFV(amp), 1e-10);
   }

   for (int i = 0; i < 4; i++) {
      const auto amp =
         decays.calculate_amplitude<fields::Glu, fields::Chi, fields::VG>(
            context, {}, {i}, {});
      BOOST_TEST_MESSAGE("Glu -> Chi(" << i << ") g: M = " << amp.m_decay
                                       << ", m = " << amp.m_fermion
                                       << ", p_1 = " << amp.form_factor_p_1
                                       << ", p_2 = " << amp.form_factor_p_2);
      BOOST_REQUIRE_GT(
         std::abs(amp.form_factor_p_1) + std::abs(amp.form_factor_p_2), 0.);
      BOOST_TEST_MESSAGE("Ward violation: " << ward_violation_FFV(amp));
      BOOST_CHECK_SMALL(ward_violation_FFV(amp), 1e-8);
   }
}

namespace
{

/// number of warnings about the Ward identity
int count_ward_warnings(const FlexibleDecay_problems& problems,
                        const std::string& process)
{
   int n = 0;
   for (const auto& w : problems.get_warning_strings()) {
      if (w.find("Ward identity violated") != std::string::npos &&
          w.find(process) != std::string::npos) {
         ++n;
      }
   }
   return n;
}

} // anonymous namespace

// a violated Ward identity is reported in the problems of the decays
// (DCINFO), with the decay channel, not on the terminal
BOOST_AUTO_TEST_CASE(test_ward_identity_warning_in_problems)
{
   MSSM_slha_io slha_io;
   slha_io.read_from_file("model_files/MSSM/LesHouches.in.MSSM");

   softsusy::QedQcd qedqcd;
   Physical_input physical_input;
   Spectrum_generator_settings settings;
   MSSM_input_parameters input;
   slha_io.fill(settings);
   // the loop library of FLEXIBLESUSY_LOOP_LIBRARY, not the input's
   // softsusy, which can't calculate the loop-induced decays
   settings.set(Spectrum_generator_settings::loop_library, -1.);
   slha_io.fill(qedqcd);
   slha_io.fill(physical_input);
   slha_io.fill(input);

   MSSM_spectrum_generator<Two_scale> spectrum_generator;
   spectrum_generator.set_settings(settings);
   spectrum_generator.run(qedqcd, input);
   BOOST_REQUIRE(!spectrum_generator.get_problems().have_problem());

   // tree-level EWSB and tree-level masses everywhere: the identity holds
   MSSM_mass_eigenstates model = spectrum_generator.get_model();
   model.solve_ewsb_tree_level();
   model.calculate_DRbar_masses();
   auto physical = model.get_physical();
   physical.Mhh = model.get_Mhh();
   model.set_physical(physical);

   {
      MSSM_decays decays(model, qedqcd, physical_input,
                         FlexibleDecay_settings());
      const context_base context{&model};
      decays.get_partial_width<fields::hh, fields::VP, fields::VP>(context, {0},
                                                                   {}, {});
      BOOST_CHECK_EQUAL(
         count_ward_warnings(decays.get_problems(), "hh(1) -> VP VP"), 0);
   }

   // an external Higgs mass different from the one in the couplings
   // violates the identity
   physical.Mhh(0) *= 1.5;
   model.set_physical(physical);

   {
      MSSM_decays decays(model, qedqcd, physical_input,
                         FlexibleDecay_settings());
      const context_base context{&model};
      const auto amp =
         decays.calculate_amplitude<fields::hh, fields::VP, fields::VP>(
            context, {0}, {}, {});
      BOOST_TEST_MESSAGE(
         "violation of the Ward identity: " << amp.ward_identity_violation());
      BOOST_REQUIRE_GT(amp.ward_identity_violation(), 0.1);
      decays.get_partial_width<fields::hh, fields::VP, fields::VP>(context, {0},
                                                                   {}, {});
      BOOST_CHECK_EQUAL(
         count_ward_warnings(decays.get_problems(), "hh(1) -> VP VP"), 1);
   }
}
