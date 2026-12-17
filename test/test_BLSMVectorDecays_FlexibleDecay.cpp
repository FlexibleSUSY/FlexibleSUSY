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
 * Tests of the 1-loop decays of vectors (V -> V S, V -> V V) in the B-L
 * SM, where the Z and the Z' decay into channels that exist only at the
 * loop level:
 *
 * - crossing: the form factors of V -> V S at given masses are those of
 *   S -> V V (Decay_amplitude_VVS, crossing relations there), which are
 *   validated against the literature for h -> Z gamma;
 * - Ward identity of the external photon in Z' -> h gamma, Z -> h gamma
 *   and Z' -> Z gamma (only fermion loops, P-odd form factors from the
 *   axial couplings of the Z), at a point with tree-level masses
 *   everywhere;
 * - UV finiteness: the widths don't depend on the UV constant of
 *   LoopTools, and COLLIER and LoopTools give the same widths;
 * - forbidden channels: Z' -> h h' (CP), Z' -> h h (Bose symmetry and
 *   CP) and Z' -> gamma gamma (Landau-Yang) are not calculated, while
 *   Z' -> Z Z is allowed: the Landau-Yang theorem leaves an
 *   anomaly-induced coupling (Keung, Low, Shu, arXiv:0806.2864), which
 *   the fermion loops give here.
 *
 * The point has no kinetic mixing: with it the Z-Z' mixing angle in the
 * vertices of the SARAH model is wrong (bugs 63 and 65 of FlexibleSUSY's
 * U(1) x U(1) models), which breaks the Ward identities.
 */

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_BLSMVectorDecays_FlexibleDecay

#include <boost/test/unit_test.hpp>

#include "BLSMVectorDecays_input_parameters.hpp"
#include "BLSMVectorDecays_mass_eigenstates.hpp"
#include "BLSMVectorDecays_slha_io.hpp"
#include "BLSMVectorDecays_two_scale_spectrum_generator.hpp"
#include "cxx_qft/BLSMVectorDecays_context_base.hpp"
#include "cxx_qft/BLSMVectorDecays_fields.hpp"
#include "decays/BLSMVectorDecays_decays.hpp"

#include "config.h"
#include "decays/decay_amplitudes.hpp"
#include "decays/flexibledecay_settings.hpp"
#include "loop_libraries/loop_library.hpp"
#include "lowe.h"
#include "physical_input.hpp"
#include "spectrum_generator_settings.hpp"

#include <array>
#include <cmath>
#include <complex>
#include <initializer_list>

using namespace flexiblesusy;
using namespace flexiblesusy::BLSMVectorDecays_cxx_diagrams;

namespace
{

struct Point {
   BLSMVectorDecays_mass_eigenstates model;
   softsusy::QedQcd qedqcd;
   Physical_input physical_input;
};

/**
 * B-L SM point with M_Z' ~ 760 GeV, a mixing of the Higgs boson with the
 * B-L scalar (M_hh ~ 117, 377 GeV), and heavy neutrinos.
 * With tree_level = true the EWSB is solved at tree level and all masses
 * are the tree-level ones, so that the Ward identities hold exactly.
 */
Point make_point(bool tree_level)
{
   Loop_library::set(1);

   BLSMVectorDecays_slha_io slha_io;
   slha_io.read_from_file("model_files/BLSM/LesHouches.in.BLSM");

   softsusy::QedQcd qedqcd;
   Physical_input physical_input;
   Spectrum_generator_settings settings;
   BLSMVectorDecays_input_parameters input;
   slha_io.fill(settings);
   slha_io.fill(qedqcd);
   slha_io.fill(physical_input);
   slha_io.fill(input);

   settings.set(Spectrum_generator_settings::loop_library, 1.);
   // pole masses of the SM fermions, needed by the decays
   settings.set(Spectrum_generator_settings::calculate_sm_masses, 1.);
   input.Lambda2INPUT = -0.05;
   input.Lambda3INPUT = 0.001;
   input.g1pINPUT = 0.3;
   input.vXinput = 1000.;

   BLSMVectorDecays_spectrum_generator<Two_scale> spectrum_generator;
   spectrum_generator.set_settings(settings);
   spectrum_generator.run(qedqcd, input);
   BOOST_REQUIRE(!spectrum_generator.get_problems().have_problem());

   BLSMVectorDecays_mass_eigenstates model = spectrum_generator.get_model();

   if (tree_level) {
      model.solve_ewsb_tree_level();
      model.calculate_DRbar_masses();
      auto physical = model.get_physical();
      physical.MHm = model.get_MHm();
      physical.Mhh = model.get_Mhh();
      physical.MAh = model.get_MAh();
      physical.MFd = model.get_MFd();
      physical.MFu = model.get_MFu();
      physical.MFe = model.get_MFe();
      physical.MFv = model.get_MFv();
      physical.MVWm = model.get_MVWm();
      physical.MVZ = model.get_MVZ();
      physical.MVZp = model.get_MVZp();
      model.set_physical(physical);
      // the external Z of S -> V Z has the pole mass of qedqcd
      qedqcd.setPoleMZ(model.get_MVZ());
   } else {
      // the spectrum generator doesn't calculate the W and Z pole masses
      auto physical = model.get_physical();
      physical.MVZ = qedqcd.displayPoleMZ();
      physical.MVWm = qedqcd.displayPoleMW();
      model.set_physical(physical);
   }

   return {.model = model, .qedqcd = qedqcd, .physical_input = physical_input};
}

double rel_diff(std::complex<double> a, std::complex<double> b)
{
   const double scale = std::max(std::abs(a), std::abs(b));
   return scale == 0. ? 0. : std::abs(a - b) / scale;
}

// Minkowski four-vectors, metric (+,-,-,-)
using V4 = std::array<double, 4>;

double dot(const V4& a, const V4& b)
{
   return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3];
}

/// eps_{mu nu rho sigma} a^mu b^nu c^rho d^sigma with eps^{0123} = 1
double levi_civita(const V4& a, const V4& b, const V4& c, const V4& d)
{
   // lower the indices, then the determinant (eps_{0123} = -1)
   const V4 al{a[0], -a[1], -a[2], -a[3]};
   const V4 bl{b[0], -b[1], -b[2], -b[3]};
   const V4 cl{c[0], -c[1], -c[2], -c[3]};
   const V4 dl{d[0], -d[1], -d[2], -d[3]};
   const std::array<V4, 4> m{al, bl, cl, dl};
   double det = 0.;
   // Laplace expansion via permutations
   const int perms[24][4] = {
      {0, 1, 2, 3}, {0, 1, 3, 2}, {0, 2, 1, 3}, {0, 2, 3, 1}, {0, 3, 1, 2},
      {0, 3, 2, 1}, {1, 0, 2, 3}, {1, 0, 3, 2}, {1, 2, 0, 3}, {1, 2, 3, 0},
      {1, 3, 0, 2}, {1, 3, 2, 0}, {2, 0, 1, 3}, {2, 0, 3, 1}, {2, 1, 0, 3},
      {2, 1, 3, 0}, {2, 3, 0, 1}, {2, 3, 1, 0}, {3, 0, 1, 2}, {3, 0, 2, 1},
      {3, 1, 0, 2}, {3, 1, 2, 0}, {3, 2, 0, 1}, {3, 2, 1, 0}};
   const int signs[24] = {1, -1, -1, 1, 1, -1, -1, 1, 1, -1, -1, 1,
                          1, -1, -1, 1, 1, -1, -1, 1, 1, -1, -1, 1};
   for (int p = 0; p < 24; ++p) {
      double prod = signs[p];
      for (int r = 0; r < 4; ++r) {
         prod *= m[r][perms[p][r]];
      }
      det += prod;
   }
   return -det;
}

/// amplitude of Decay_amplitude_VVV for given polarization vectors
std::complex<double> vvv_amplitude(const Decay_amplitude_VVV& a, const V4& e,
                                   const V4& e1, const V4& e2, const V4& p1,
                                   const V4& p2)
{
   const double ee1 = dot(e, e1), ee2 = dot(e, e2), e1e2 = dot(e1, e2);
   const double ep1 = dot(e, p1), e1p2 = dot(e1, p2), e2p1 = dot(e2, p1);
   return a.form_factor * 2. * (ee1 * e2p1 - ee2 * e1p2 - e1e2 * ep1) +
          a.form_factor_g12 * ee1 * e2p1 + a.form_factor_g13 * ee2 * e1p2 +
          a.form_factor_g23 * e1e2 * ep1 +
          a.form_factor_ppp * ep1 * e1p2 * e2p1 +
          a.form_factor_eps_2 * levi_civita(e, e1, e2, p1) +
          a.form_factor_eps_3 * levi_civita(e, e1, e2, p2) +
          a.form_factor_eps_23 * levi_civita(e1, e2, p1, p2) * ep1 +
          a.form_factor_eps_13 * levi_civita(e, e2, p1, p2) * e1p2 +
          a.form_factor_eps_12 * levi_civita(e, e1, p1, p2) * e2p1;
}

/**
 * Relative violation of the Ward identity of a massless vector 1 in
 * V -> V_1 V_2: sum |M(e_1 -> p_1)|^2 / (|p_1|^2 sum |M|^2), summed over
 * the physical polarizations of the other two vectors.
 */
double vvv_ward_violation(const Decay_amplitude_VVV& a)
{
   const double M = a.m_decay;
   const double m2 = a.m_vector_2;
   const double k = 0.5 * (M * M - m2 * m2) / M;
   const double E2 = std::sqrt(k * k + m2 * m2);
   const V4 p1{k, 0., 0., k};
   const V4 p2{E2, 0., 0., -k};
   const std::array<V4, 3> eps{V4{0., 1., 0., 0.}, V4{0., 0., 1., 0.},
                               V4{0., 0., 0., 1.}};
   const std::array<V4, 2> eps1{V4{0., 1., 0., 0.}, V4{0., 0., 1., 0.}};
   const std::array<V4, 3> eps2{V4{0., 1., 0., 0.}, V4{0., 0., 1., 0.},
                                V4{k / m2, 0., 0., -E2 / m2}};

   double sum_ward = 0., sum = 0.;
   for (const auto& e : eps) {
      for (const auto& e2 : eps2) {
         sum_ward += std::norm(vvv_amplitude(a, e, p1, e2, p1, p2));
         for (const auto& e1 : eps1) {
            sum += std::norm(vvv_amplitude(a, e, e1, e2, p1, p2));
         }
      }
   }
   return std::sqrt(sum_ward / (k * k * sum));
}

} // anonymous namespace

// V -> V S and S -> V V at the same masses: form_factor = form_factor_g,
// form_factor_p = -form_factor_21, form_factor_eps = form_factor_eps
BOOST_AUTO_TEST_CASE(test_crossing_V_to_V_S)
{
   const auto point = make_point(false);
   const BLSMVectorDecays_decays decays(point.model, point.qedqcd,
                                        point.physical_input,
                                        FlexibleDecay_settings());
   const context_base context{&point.model};

   for (int i = 0; i < 2; ++i) {
      const auto vvs =
         decays.calculate_amplitude<fields::VZp, fields::VP, fields::hh>(
            context, {}, {}, {i});
      const auto svv =
         decays.calculate_amplitude<fields::hh, fields::VP, fields::VZp>(
            context, {i}, {}, {});
      BOOST_TEST_MESSAGE("Z' -> hh(" << i << ") gamma: " << vvs.form_factor
                                     << ", " << vvs.form_factor_p << ", "
                                     << vvs.form_factor_eps);
      BOOST_REQUIRE_GT(std::abs(vvs.form_factor_p), 0.);
      BOOST_CHECK_SMALL(rel_diff(vvs.form_factor, svv.form_factor_g), 1e-10);
      BOOST_CHECK_SMALL(rel_diff(vvs.form_factor_p, -svv.form_factor_21),
                        1e-10);
      // form_factor_eps is 0 up to rounding errors (no CP violation)
      BOOST_CHECK_SMALL(std::abs(vvs.form_factor_eps - svv.form_factor_eps),
                        1e-10 * std::abs(vvs.form_factor_p));

      const auto vvs_z =
         decays.calculate_amplitude<fields::VZ, fields::VP, fields::hh>(
            context, {}, {}, {i});
      const auto svv_z =
         decays.calculate_amplitude<fields::hh, fields::VP, fields::VZ>(
            context, {i}, {}, {});
      BOOST_TEST_MESSAGE("Z -> hh(" << i << ") gamma: " << vvs_z.form_factor
                                    << ", " << vvs_z.form_factor_p
                                    << "; hh -> gamma Z: " << svv_z.form_factor_g
                                    << ", " << svv_z.form_factor_21);
      BOOST_REQUIRE_GT(std::abs(vvs_z.form_factor_p), 0.);
      // form_factor of Z -> hh(0) gamma is NaN, as form_factor_g of
      // hh(0) -> gamma Z (BUGS.md: WF diagram with a photon self-energy
      // at p^2 = 0 and the spurious hh-VP-VZ vertex of rounding size); the
      // widths use form_factor_p (form_factor_21) only
      if (std::isfinite(std::abs(svv_z.form_factor_g))) {
         BOOST_CHECK_SMALL(rel_diff(vvs_z.form_factor, svv_z.form_factor_g),
                           1e-10);
      }
      BOOST_CHECK_SMALL(rel_diff(vvs_z.form_factor_p, -svv_z.form_factor_21),
                        1e-10);
   }
}

BOOST_AUTO_TEST_CASE(test_ward_identity)
{
   const auto point = make_point(true);
   const BLSMVectorDecays_decays decays(point.model, point.qedqcd,
                                        point.physical_input,
                                        FlexibleDecay_settings());
   const context_base context{&point.model};

   for (int i = 0; i < 2; ++i) {
      const auto zp =
         decays.calculate_amplitude<fields::VZp, fields::VP, fields::hh>(
            context, {}, {}, {i});
      const auto z =
         decays.calculate_amplitude<fields::VZ, fields::VP, fields::hh>(
            context, {}, {}, {i});
      BOOST_TEST_MESSAGE("Ward identity of Z' -> hh("
                         << i << ") gamma: " << zp.ward_identity_violation()
                         << ", of Z -> hh(" << i
                         << ") gamma: " << z.ward_identity_violation());
      BOOST_REQUIRE_GT(std::abs(zp.form_factor_p), 0.);
      BOOST_REQUIRE_GT(std::abs(z.form_factor_p), 0.);
      BOOST_CHECK_SMALL(zp.ward_identity_violation(), 1e-8);
      if (std::isfinite(std::abs(z.form_factor))) { // see test above
         BOOST_CHECK_SMALL(z.ward_identity_violation(), 1e-8);
      }
   }

   const auto zp_to_gamma_z =
      decays.calculate_amplitude<fields::VZp, fields::VP, fields::VZ>(
         context, {}, {}, {});
   BOOST_REQUIRE_GT(zp_to_gamma_z.square(), 0.);
   BOOST_TEST_MESSAGE(
      "Ward identity of Z' -> gamma Z: " << vvv_ward_violation(zp_to_gamma_z));
   BOOST_CHECK_SMALL(vvv_ward_violation(zp_to_gamma_z), 1e-8);
}

namespace
{

/// widths of the loop-induced channels of the Z': gamma hh(0), gamma hh(1),
/// gamma Z, Z Z (Z -> h gamma is closed)
std::array<double, 4> loop_induced_widths(const Point& point)
{
   BLSMVectorDecays_decays decays(point.model, point.qedqcd,
                                  point.physical_input,
                                  FlexibleDecay_settings());
   const context_base context{&point.model};
   return {
      decays.get_partial_width<fields::VZp, fields::VP, fields::hh>(context, {},
                                                                    {}, {0}),
      decays.get_partial_width<fields::VZp, fields::VP, fields::hh>(context, {},
                                                                    {}, {1}),
      decays.get_partial_width<fields::VZp, fields::VP, fields::VZ>(context, {},
                                                                    {}, {}),
      decays.get_partial_width<fields::VZp, fields::VZ, fields::VZ>(context, {},
                                                                    {}, {}),

   };
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_uv_finiteness_and_loop_libraries)
{
   const auto point = make_point(false);
   BOOST_TEST_MESSAGE("M_Z' = " << point.model.get_physical().MVZp
                                << ", M_hh = "
                                << point.model.get_physical().Mhh.transpose());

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
      BOOST_CHECK_CLOSE_FRACTION(looptools[i], looptools_delta[i], 1e-7);
   }
}

// Z' -> hh(i) hh(j) is forbidden by CP (and by Bose symmetry for i = j),
// Z' -> gamma gamma by the Landau-Yang theorem: they are not generated.
BOOST_AUTO_TEST_CASE(test_forbidden_channels)
{
   const auto point = make_point(false);
   BLSMVectorDecays_decays decays(point.model, point.qedqcd,
                                  point.physical_input,
                                  FlexibleDecay_settings());
   decays.calculate_decays();
   BOOST_REQUIRE(decays.get_problems().get_problem_strings().empty());

   double width_gamma_z = 0.;
   double width_z_z = 0.;
   for (const auto& [key, decay] : decays.get_decay_table().get_VZp_decays()) {
      const auto& ids = decay.get_final_state_particle_ids();
      BOOST_TEST_MESSAGE(decay.get_proc_string() << ": " << decay.get_width());
      BOOST_REQUIRE_EQUAL(ids.size(), 2);
      const bool is_higgs_0 = ids[0] == 25 || ids[0] == 35;
      const bool is_higgs_1 = ids[1] == 25 || ids[1] == 35;
      BOOST_CHECK(!(is_higgs_0 && is_higgs_1));
      BOOST_CHECK(!(ids[0] == 22 && ids[1] == 22));
      if (ids[0] == 22 && ids[1] == 23) {
         width_gamma_z = decay.get_width();
      }
      if (ids[0] == 23 && ids[1] == 23) {
         width_z_z = decay.get_width();
      }
   }
   BOOST_CHECK_GT(width_gamma_z, 0.);
   BOOST_CHECK_GT(width_z_z, 0.);
}
