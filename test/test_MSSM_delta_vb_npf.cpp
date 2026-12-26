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

// BSM part of delta_VB (muon decay, Delta r) in the MSSM: the amplitudes
// generated with NPointFunctions (model MSSMNPF, a copy of the MSSM with
// FSDeltaVBNPointFunctions = True) vs the analytic expressions of
// hep-ph/9606211, App. C (model MSSM), at the same DR-bar parameters.  The
// boxes, vertices and wave-function corrections are compared one by one,
// so that errors can't cancel in the sum, then the total, and finally
// sin(theta_W) and the W pole mass from the full calculation of Delta r.

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_MSSM_delta_vb_npf

#include <boost/test/unit_test.hpp>

#include "MSSMNPF_mass_eigenstates.hpp"
#include "MSSM_mass_eigenstates.hpp"
#include "ew_input.hpp"
#include "loop_libraries/loop_library.hpp"
#include "wrappers.hpp"

#include <Eigen/Core>

#include <array>
#include <cmath>
#include <complex>
#include <numbers>
#include <string>
#include <string_view>
#include <vector>

#define private public

#include "MSSMNPF_weinberg_angle.hpp"
#include "MSSM_weinberg_angle.hpp"

// defined in MSSMNPF_weinberg_angle.cpp, without a header
namespace flexiblesusy::MSSMNPF_cxx_diagrams::npointfunctions
{

using Coefficient = std::array<std::complex<double>, 1>;
using No_momenta = std::array<Eigen::Vector4d, 0>;

Coefficient muon_decay_tree(const MSSMNPF_mass_eigenstates&,
                            const std::array<int, 4>&, const No_momenta&);
Coefficient muon_decay_boxes(const MSSMNPF_mass_eigenstates&,
                             const std::array<int, 4>&, const No_momenta&);
Coefficient muon_decay_vertex(const MSSMNPF_mass_eigenstates&,
                              const std::array<int, 4>&, const No_momenta&);
Coefficient muon_decay_self_energy_lepton(const MSSMNPF_mass_eigenstates&,
                                          const std::array<int, 2>&,
                                          const No_momenta&);
Coefficient muon_decay_self_energy_neutrino(const MSSMNPF_mass_eigenstates&,
                                            const std::array<int, 2>&,
                                            const No_momenta&);

} // namespace flexiblesusy::MSSMNPF_cxx_diagrams::npointfunctions

using namespace flexiblesusy;

namespace
{

/// maximum absolute difference: rounding errors of the vertices and wave
/// functions, which are O(1e-2) each and cancel in the sum up to terms
/// ~ M_Z^2/M_SUSY^2 (total ~ 1e-7 at the heaviest point)
constexpr double max_difference = 1e-13;

/// parameter point: SUSY mass scale and lepton flavour violation
struct Point {
   std::string_view name{};
   double scale{};     ///< factor of all SUSY masses
   double delta_lfv{}; ///< (ml2)_12 / (ml2)_11 and (me2)_12 / (me2)_11
};

constexpr std::array<Point, 4> points{{
   {.name = "flavour diagonal", .scale = 1., .delta_lfv = 0.},
   {.name = "slepton flavour violation", .scale = 1., .delta_lfv = 0.3},
   {.name = "heavy", .scale = 8., .delta_lfv = 0.},
   {.name = "very heavy", .scale = 32., .delta_lfv = 0.3},
}};

/// MSSM at Q = M_Z with non-degenerate soft masses
MSSM_mass_eigenstates make_mssm(const Point& p)
{
   const double v = 246.2;
   const double tan_beta = 10.;
   const double vd = v / std::sqrt(1. + Sqr(tan_beta));
   const double vu = vd * tan_beta;
   const double k = p.scale;
   const double k2 = Sqr(k);

   MSSM_mass_eigenstates m;
   m.set_scale(Electroweak_constants::MZ);
   m.set_loops(1);
   m.set_g1(0.4626);
   m.set_g2(0.6511);
   m.set_g3(1.2149);
   m.set_vd(vd);
   m.set_vu(vu);
   m.set_Mu(400. * k);
   m.set_BMu(3e4 * k2);
   m.set_MassB(150. * k);
   m.set_MassWB(280. * k);
   m.set_MassG(900. * k);

   using Matrix = Eigen::Matrix<double, 3, 3>;
   using Vector = Eigen::Matrix<double, 3, 1>;
   const auto diagonal = [](double a, double b, double c) {
      return Matrix(Vector(a, b, c).asDiagonal());
   };

   const Matrix Yu = std::numbers::sqrt2 / vu * diagonal(0.0013, 0.62, 165.);
   const Matrix Yd = std::numbers::sqrt2 / vd * diagonal(0.0028, 0.055, 2.8);
   const Matrix Ye =
      std::numbers::sqrt2 / vd * diagonal(0.000487, 0.1027, 1.746);
   m.set_Yu(Yu);
   m.set_Yd(Yd);
   m.set_Ye(Ye);
   m.set_TYu(-500. * k * Yu);
   m.set_TYd(-600. * k * Yd);
   m.set_TYe(-300. * k * Ye);

   m.set_mq2(k2 * diagonal(6.4e5, 6.3e5, 5e5));
   m.set_mu2(k2 * diagonal(6e5, 5.9e5, 4e5));
   m.set_md2(k2 * diagonal(6.1e5, 6e5, 5.5e5));

   Matrix ml2 = k2 * diagonal(6.2e4, 7e4, 9e4);
   Matrix me2 = k2 * diagonal(4e4, 5e4, 6e4);
   ml2(0, 1) = ml2(1, 0) = p.delta_lfv * ml2(0, 0);
   me2(0, 1) = me2(1, 0) = p.delta_lfv * me2(0, 0);
   m.set_ml2(ml2);
   m.set_me2(me2);

   m.calculate_DRbar_masses();

   return m;
}

/// the same parameters in the model with NPointFunctions
MSSMNPF_mass_eigenstates make_mssmnpf(const MSSM_mass_eigenstates& mssm)
{
   MSSMNPF_mass_eigenstates m;
   m.set_scale(mssm.get_scale());
   m.set_loops(mssm.get_loops());
   m.set(mssm.get());
   m.calculate_DRbar_masses();
   return m;
}

template <class Weinberg_angle, class Model>
Weinberg_angle make_weinberg_angle(const Model& model)
{
   typename Weinberg_angle::Parameters pars;
   pars.fermi_constant = Electroweak_constants::gfermi;
   pars.mw_pole = Electroweak_constants::MW;
   pars.mz_pole = Electroweak_constants::MZ;
   pars.mt_pole = Electroweak_constants::PMTOP;
   pars.alpha_s = 0.1080;
   pars.alpha_s_mz = 0.1184;
   return Weinberg_angle(&model, pars);
}

/// one correction, relative to the tree level
struct Part {
   std::string name;
   double analytic{};
   double npf{};
};

std::vector<Part> calculate_parts(const MSSM_mass_eigenstates& mssm,
                                  const MSSMNPF_mass_eigenstates& mssmnpf)
{
   namespace npf = MSSMNPF_cxx_diagrams::npointfunctions;

   const auto wa = make_weinberg_angle<MSSM_weinberg_angle>(mssm);

   // mu nu_e -> nu_mu e and the process with e and mu exchanged
   const std::array<int, 4> mu_e{1, 0, 1, 0};
   const std::array<int, 4> e_mu{0, 1, 0, 1};
   const auto tree = npf::muon_decay_tree(mssmnpf, mu_e, {}).at(0);
   // the analytic box is normalized to 2 M_W^2/g2^2, up to the sign
   const double box_norm = -2. * Sqr(mssm.get_MVWm() / mssm.get_g2());

   std::vector<Part> parts{
      {.name = "box",
       .analytic =
          oneOver16PiSqr * box_norm * wa.delta_vb_box(1, 1, 0, 0).real(),
       .npf = (npf::muon_decay_boxes(mssmnpf, mu_e, {}).at(0) / tree).real()},
      {.name = "muon vertex",
       .analytic = oneOver16PiSqr * wa.delta_vb_vertex(1, 1).real(),
       .npf = (npf::muon_decay_vertex(mssmnpf, mu_e, {}).at(0) / tree).real()},
      {.name = "electron vertex",
       .analytic = oneOver16PiSqr * wa.delta_vb_vertex(0, 0).real(),
       .npf =
          (std::conj(npf::muon_decay_vertex(mssmnpf, e_mu, {}).at(0)) / tree)
             .real()}};

   for (int i = 0; i < 2; i++) {
      const std::string generation = std::to_string(i + 1);
      parts.push_back(
         {.name = "wave function of charged lepton " + generation,
          .analytic = oneOver16PiSqr * wa.delta_vb_wave_Fe(i).real(),
          .npf = -npf::muon_decay_self_energy_lepton(mssmnpf, {i, i}, {})
                     .at(0)
                     .real()});
      parts.push_back(
         {.name = "wave function of neutrino " + generation,
          .analytic = oneOver16PiSqr * wa.delta_vb_wave_Fv(i).real(),
          .npf = -npf::muon_decay_self_energy_neutrino(mssmnpf, {i, i}, {})
                     .at(0)
                     .real()});
   }

   return parts;
}

template <class Weinberg_angle, class Model>
double calculate_delta_vb_bsm(const Model& model)
{
   const auto wa = make_weinberg_angle<Weinberg_angle>(model);
   const double sin_theta_w = 0.48;
   return wa.calculate_delta_vb_bsm(sin_theta_w,
                                    wa.calculate_delta_vb_bsm_terms());
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_parts)
{
   Loop_library::set(1);

   for (const auto& p : points) {
      const auto mssm = make_mssm(p);
      const auto mssmnpf = make_mssmnpf(mssm);

      for (const auto& part : calculate_parts(mssm, mssmnpf)) {
         BOOST_TEST_CONTEXT(p.name << ", " << part.name)
         {
            BOOST_TEST_MESSAGE(
               p.name << ", " << part.name << ": analytic = " << part.analytic
                      << ", difference = " << part.npf - part.analytic);
            BOOST_TEST(part.analytic != 0.);
            BOOST_CHECK_SMALL(part.npf - part.analytic, max_difference);
         }
      }
   }
}

BOOST_AUTO_TEST_CASE(test_total)
{
   Loop_library::set(1);

   for (const auto& p : points) {
      const auto mssm = make_mssm(p);
      const auto mssmnpf = make_mssmnpf(mssm);
      const double analytic = calculate_delta_vb_bsm<MSSM_weinberg_angle>(mssm);
      const double npf =
         calculate_delta_vb_bsm<MSSMNPF_weinberg_angle>(mssmnpf);

      BOOST_TEST_CONTEXT(p.name)
      {
         BOOST_TEST_MESSAGE(p.name << ": analytic = " << analytic
                                   << ", difference = " << npf - analytic);
         BOOST_TEST(analytic != 0.);
         BOOST_CHECK_SMALL(npf - analytic, max_difference);
      }
   }
}

// the full calculation of the weak mixing angle and the W pole mass from
// the Fermi constant, which iterates Delta r
BOOST_AUTO_TEST_CASE(test_weak_mixing_angle_and_mw)
{
   Loop_library::set(1);

   for (const auto& p : points) {
      const auto mssm = make_mssm(p);
      const auto mssmnpf = make_mssmnpf(mssm);

      auto analytic = make_weinberg_angle<MSSM_weinberg_angle>(mssm);
      auto npf = make_weinberg_angle<MSSMNPF_weinberg_angle>(mssmnpf);

      const auto [sin_analytic, mw_analytic] = analytic.calculate();
      const auto [sin_npf, mw_npf] = npf.calculate();

      // without the corrections compared here
      npf.disable_dvb_bsm();
      const auto [sin_without, mw_without] = npf.calculate();

      BOOST_TEST_CONTEXT(p.name)
      {
         BOOST_TEST_MESSAGE(
            p.name << ": sin(theta_W) = " << sin_analytic
                   << ", difference = " << sin_npf - sin_analytic
                   << " (without delta_VB^BSM: " << sin_without - sin_analytic
                   << "), M_W = " << mw_analytic
                   << ", difference = " << mw_npf - mw_analytic
                   << " (without: " << mw_without - mw_analytic << ")");
         BOOST_CHECK_CLOSE_FRACTION(sin_npf, sin_analytic, 1e-12);
         BOOST_CHECK_CLOSE_FRACTION(mw_npf, mw_analytic, 1e-12);
         // the corrections matter at this precision
         BOOST_CHECK_GT(std::abs(sin_without / sin_analytic - 1.), 1e-10);
         BOOST_CHECK_GT(std::abs(mw_without / mw_analytic - 1.), 1e-10);
      }
   }
}
