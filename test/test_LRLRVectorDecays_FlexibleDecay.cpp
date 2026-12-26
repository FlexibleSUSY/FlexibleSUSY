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
 * Tests of the 1-loop decays of vectors in the left-right model LRLR
 * (SU(2)_L x SU(2)_R x U(1)_L x U(1)_R, arXiv:1512.07541), which adds to
 * the tests in the B-L SM (test_BLSMVectorDecays_FlexibleDecay.cpp) a
 * charged decaying vector (W'), two W and three Z bosons with their
 * self-couplings, ghosts and Goldstone bosons in the loops, and doubly
 * charged scalars:
 *
 * - Ward identity of the external photon in Z'_i -> Z gamma,
 *   Z'_2 -> Z'_1 gamma and W' -> W gamma, with tree-level masses;
 * - crossing of Z'_1 -> h gamma with h -> gamma Z'_1 (form_factor_p);
 * - UV finiteness and COLLIER vs LoopTools of the widths.
 *
 * - Ward identity of the external photon in Z'_i -> h gamma, which needs
 *   the tadpole diagrams (the decays use tree-level EWSB, so the 1-loop
 *   tadpoles aren't zero), for the scalars without a large triplet
 *   component.
 *
 * Not tested: the Ward identity of W' -> H+ gamma and of Z'_i -> h gamma
 * for the scalars hh(2), hh(3) with a large triplet component. They
 * couple at tree level to W' Z'_i or Z'_i Z with couplings that break
 * custodial symmetry, so the coefficient of g^{mu nu} (form_factor) needs
 * the gamma-Z mixing counterterm, as H5+ -> W+ gamma in the
 * Georgi-Machacek model (arXiv:1708.08753). The widths don't use it (with
 * a massless vector they are calculated from form_factor_p alone, which
 * gets no counterterm and is UV finite).
 */

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_LRLRVectorDecays_FlexibleDecay

#include <boost/test/unit_test.hpp>

#include "LRLRVectorDecays_input_parameters.hpp"
#include "LRLRVectorDecays_mass_eigenstates.hpp"
#include "LRLRVectorDecays_slha_io.hpp"
#include "LRLRVectorDecays_two_scale_spectrum_generator.hpp"
#include "cxx_qft/LRLRVectorDecays_context_base.hpp"
#include "cxx_qft/LRLRVectorDecays_fields.hpp"
#include "decays/LRLRVectorDecays_decays.hpp"

#include "decays/decay_amplitudes.hpp"
#include "decays/flexibledecay_settings.hpp"
#include "loop_libraries/loop_library.hpp"
#include "lowe.h"
#include "physical_input.hpp"
#include "spectrum_generator_settings.hpp"
#include "test_vector_decays.hpp"

#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <vector>

using namespace flexiblesusy;
using namespace flexiblesusy::LRLRVectorDecays_cxx_diagrams;
using namespace flexiblesusy::test_vector_decays;

namespace
{

struct Point {
   LRLRVectorDecays_mass_eigenstates model;
   softsusy::QedQcd qedqcd;
   Physical_input physical_input;
};

/**
 * An unphysical point with light new particles (M_W' ~ 570 GeV,
 * M_Z' ~ 820, 1540 GeV), with tree-level masses everywhere, so that the
 * Ward identities hold exactly.
 */
Point make_point()
{
   Loop_library::set(1);

   LRLRVectorDecays_slha_io slha_io;
   slha_io.read_from_file("test/data/LRLRVectorDecays/sub_tev.in");

   softsusy::QedQcd qedqcd;
   Physical_input physical_input;
   Spectrum_generator_settings settings;
   LRLRVectorDecays_input_parameters input;
   slha_io.fill(settings);
   slha_io.fill(qedqcd);
   slha_io.fill(physical_input);
   slha_io.fill(input);

   settings.set(Spectrum_generator_settings::loop_library, 1.);
   settings.set(Spectrum_generator_settings::calculate_sm_masses, 1.);

   LRLRVectorDecays_spectrum_generator<Two_scale> spectrum_generator;
   spectrum_generator.set_settings(settings);
   spectrum_generator.run(qedqcd, input);
   BOOST_REQUIRE(!spectrum_generator.get_problems().have_problem());

   LRLRVectorDecays_mass_eigenstates model = spectrum_generator.get_model();

   model.solve_ewsb_tree_level();
   model.calculate_DRbar_masses();
   auto physical = model.get_physical();
   physical.Mhh = model.get_Mhh();
   physical.MAh = model.get_MAh();
   physical.MHpm = model.get_MHpm();
   physical.MHppmm = model.get_MHppmm();
   physical.MFd = model.get_MFd();
   physical.MFu = model.get_MFu();
   physical.MFe = model.get_MFe();
   physical.MFv = model.get_MFv();
   physical.MVWLm = model.get_MVWLm();
   physical.MVWRm = model.get_MVWRm();
   physical.MVZ = model.get_MVZ();
   physical.MVZ1p = model.get_MVZ1p();
   physical.MVZ2p = model.get_MVZ2p();
   model.set_physical(physical);
   qedqcd.setPoleMZ(model.get_MVZ());
   qedqcd.setPoleMW(model.get_MVWLm());

   return {.model = model, .qedqcd = qedqcd, .physical_input = physical_input};
}

/// physical (not Goldstone) neutral CP-even scalars below the mass
std::vector<int> open_higgs_indices(const Point& point, double mass)
{
   std::vector<int> result;
   const auto& Mhh = point.model.get_physical().Mhh;
   for (int i = 0; i < Mhh.size(); ++i) {
      if (Mhh(i) < mass) {
         result.push_back(i);
      }
   }
   return result;
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_crossing_Zp_to_h_gamma)
{
   const auto point = make_point();
   const LRLRVectorDecays_decays decays(point.model, point.qedqcd,
                                        point.physical_input,
                                        FlexibleDecay_settings());
   const context_base context{&point.model};

   for (int i : open_higgs_indices(point, point.model.get_MVZ1p())) {
      const auto vvs =
         decays.calculate_amplitude<fields::VZ1p, fields::VP, fields::hh>(
            context, {}, {}, {i});
      const auto svv =
         decays.calculate_amplitude<fields::hh, fields::VP, fields::VZ1p>(
            context, {i}, {}, {});
      BOOST_TEST_MESSAGE("Z'_1 -> hh(" << i << ") gamma: " << vvs.form_factor
                                       << ", " << vvs.form_factor_p);
      BOOST_REQUIRE_GT(std::abs(vvs.form_factor_p), 0.);
      // COLLIER loses digits when M_hh is close to M_Z'1, as for hh(4)
      // (7e-10; 1e-13 with LoopTools)
      BOOST_CHECK_SMALL(rel_diff(vvs.form_factor_p, -svv.form_factor_21), 1e-8);
   }
}

BOOST_AUTO_TEST_CASE(test_ward_identity)
{
   const auto point = make_point();
   const LRLRVectorDecays_decays decays(point.model, point.qedqcd,
                                        point.physical_input,
                                        FlexibleDecay_settings());
   const context_base context{&point.model};
   const auto& phys = point.model.get_physical();
   BOOST_TEST_MESSAGE("M_W = " << phys.MVWLm << ", M_W' = " << phys.MVWRm
                               << ", M_Z = " << phys.MVZ << ", M_Z'1 = "
                               << phys.MVZ1p << ", M_Z'2 = " << phys.MVZ2p
                               << ", M_hh = " << phys.Mhh.transpose()
                               << ", M_Hpm = " << phys.MHpm.transpose());

   const auto z1 =
      decays.calculate_amplitude<fields::VZ1p, fields::VP, fields::VZ>(
         context, {}, {}, {});
   const auto z2 =
      decays.calculate_amplitude<fields::VZ2p, fields::VP, fields::VZ>(
         context, {}, {}, {});
   const auto z21 =
      decays.calculate_amplitude<fields::VZ2p, fields::VP, fields::VZ1p>(
         context, {}, {}, {});
   const auto w =
      decays.calculate_amplitude<fields::VWRm, fields::VP, fields::VWLm>(
         context, {}, {}, {});
   BOOST_TEST_MESSAGE("Ward identity of Z'_1 -> gamma Z: "
                      << vvv_ward_violation(z1)
                      << ", Z'_2 -> gamma Z: " << vvv_ward_violation(z2)
                      << ", Z'_2 -> gamma Z'_1: " << vvv_ward_violation(z21)
                      << ", W' -> gamma W: " << vvv_ward_violation(w));
   for (const auto& a : {z1, z2, z21, w}) {
      BOOST_REQUIRE_GT(a.square(), 0.);
      BOOST_CHECK_SMALL(vvv_ward_violation(a), 1e-8);
   }
}

BOOST_AUTO_TEST_CASE(test_ward_identity_photon_scalar)
{
   const auto point = make_point();
   const LRLRVectorDecays_decays decays(point.model, point.qedqcd,
                                        point.physical_input,
                                        FlexibleDecay_settings());
   const context_base context{&point.model};

   // scalars without a large triplet component (DR-bar ordering:
   // 193, 293, 775, 955, 1414 GeV)
   for (const int i : {0, 1, 4, 5, 6}) {
      const auto z1 =
         decays.calculate_amplitude<fields::VZ1p, fields::VP, fields::hh>(
            context, {}, {}, {i});
      const auto z2 =
         decays.calculate_amplitude<fields::VZ2p, fields::VP, fields::hh>(
            context, {}, {}, {i});
      BOOST_TEST_MESSAGE("Ward identity of Z'_1 -> gamma hh("
                         << i << "): " << z1.ward_identity_violation()
                         << ", Z'_2 -> gamma hh(" << i
                         << "): " << z2.ward_identity_violation());
      BOOST_REQUIRE_GT(std::abs(z1.form_factor_p), 0.);
      BOOST_REQUIRE_GT(std::abs(z2.form_factor_p), 0.);
      BOOST_CHECK_SMALL(z1.ward_identity_violation(), 1e-7);
      BOOST_CHECK_SMALL(z2.ward_identity_violation(), 1e-7);
   }
}

namespace
{

/// widths of loop-induced channels: Z'_1 -> gamma Z, Z'_2 -> gamma Z,
/// Z'_2 -> gamma Z'_1, W' -> gamma W, Z'_1 -> gamma hh(1),
/// W' -> gamma Hpm(1) (tree-level masses, DR-bar ordering)
std::array<double, 6> loop_induced_widths(const Point& point)
{
   LRLRVectorDecays_decays decays(point.model, point.qedqcd,
                                  point.physical_input,
                                  FlexibleDecay_settings());
   const context_base context{&point.model};
   return {
      decays.get_partial_width<fields::VZ1p, fields::VP, fields::VZ>(
         context, {}, {}, {}),
      decays.get_partial_width<fields::VZ2p, fields::VP, fields::VZ>(
         context, {}, {}, {}),
      decays.get_partial_width<fields::VZ2p, fields::VP, fields::VZ1p>(
         context, {}, {}, {}),
      decays.get_partial_width<fields::VWRm, fields::VP, fields::VWLm>(
         context, {}, {}, {}),
      decays.get_partial_width<fields::VZ1p, fields::VP, fields::hh>(
         context, {}, {}, {1}),
      decays.get_partial_width<fields::VWRm, fields::VP, fields::Hpm>(
         context, {}, {}, {1}),
   };
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_uv_finiteness_and_loop_libraries)
{
   const auto point = make_point();

   const auto collier = loop_induced_widths(point);

   Loop_library::set(2);
   const auto looptools = loop_induced_widths(point);
   BOOST_REQUIRE(Loop_library::get().set_delta_uv(1000.));
   const auto looptools_delta = loop_induced_widths(point);
   Loop_library::get().set_delta_uv(0.);
   Loop_library::set(1);

   for (std::size_t i = 0; i < collier.size(); ++i) {
      BOOST_TEST_MESSAGE("width " << i << ": COLLIER " << collier[i]
                                  << ", LoopTools " << looptools[i]
                                  << ", LoopTools with Delta = 1000: "
                                  << looptools_delta[i]);
      BOOST_CHECK_GT(collier[i], 0.);
      BOOST_CHECK_CLOSE_FRACTION(collier[i], looptools[i], 1e-7);
      BOOST_CHECK_CLOSE_FRACTION(looptools[i], looptools_delta[i], 1e-6);
   }
}
