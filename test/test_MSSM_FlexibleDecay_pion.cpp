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
 * Decay of a wino-like chargino into the wino-like neutralino and a
 * charged pion, for the mass difference of the 1-loop pole masses
 * (about 160 MeV).  The width is compared with the wino limit
 * 2 G_F^2 |V_ud|^2 f_pi^2 Delta m^3/pi sqrt(1 - m_pi^2/Delta m^2).
 */

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_MSSM_FlexibleDecay_pion

#include <boost/test/unit_test.hpp>

#include "MSSM_info.hpp"
#include "MSSM_input_parameters.hpp"
#include "MSSM_mass_eigenstates.hpp"
#include "MSSM_slha_io.hpp"
#include "MSSM_two_scale_spectrum_generator.hpp"
#include "decays/MSSM_decays.hpp"

#include "decays/decay_functions.hpp"
#include "decays/flexibledecay_settings.hpp"
#include "loop_libraries/loop_library.hpp"
#include "lowe.h"
#include "physical_input.hpp"
#include "spectrum_generator_settings.hpp"

#include <Eigen/Core>

#include <cmath>
#include <numbers>

using namespace flexiblesusy;

BOOST_AUTO_TEST_CASE(test_wino_chargino_to_neutralino_pion)
{
   Loop_library::set(-1);

   MSSM_slha_io slha_io;
   slha_io.read_from_file("model_files/MSSM/LesHouches.in.MSSM");

   softsusy::QedQcd qedqcd;
   Physical_input physical_input;
   Spectrum_generator_settings settings;
   MSSM_input_parameters input;
   slha_io.fill(settings);
   slha_io.fill(qedqcd);
   slha_io.fill(physical_input);
   slha_io.fill(input);

   // the decays need the SM pole masses (as run_MSSM.x sets automatically)
   settings.set(Spectrum_generator_settings::calculate_sm_masses, 1.);

   // wino-like chargino and neutralino, everything else heavy
   input.Qin = 1000.;
   input.mHd2IN = 4e6;
   input.mHu2IN = -4e6;
   for (auto* m2 : {&input.mq2Input, &input.ml2Input, &input.md2Input,
                    &input.mu2Input, &input.me2Input}) {
      *m2 = 9e6 * Eigen::Matrix<double, 3, 3>::Identity();
   }
   input.MassBInput = 1500.;
   input.MassWBInput = 500.;
   input.MassGInput = 3000.;

   MSSM_spectrum_generator<Two_scale> spectrum_generator;
   spectrum_generator.set_settings(settings);
   spectrum_generator.run(qedqcd, input);
   BOOST_REQUIRE(!spectrum_generator.get_problems().have_problem());

   const auto model = spectrum_generator.get_model();
   const double m_cha = model.get_physical().MCha(0);
   const double m_chi = model.get_physical().MChi(0);
   const double dm = m_cha - m_chi;
   BOOST_TEST_MESSAGE("m(Cha(1)) = " << m_cha << ", m(Chi(1)) = " << m_chi
                                     << ", Delta m = " << dm);
   BOOST_REQUIRE_GT(dm, pion_charged_mass);
   BOOST_REQUIRE_LT(dm, pion_decay_max_mass_difference);

   MSSM_decays decays(model, qedqcd, physical_input, FlexibleDecay_settings());
   decays.calculate_decays();
   for (const auto& p : decays.get_problems().get_problem_strings()) {
      BOOST_TEST_MESSAGE("decay problem: " << p);
   }
   BOOST_REQUIRE(!decays.get_problems().have_problem());

   const auto& cha_decays = decays.get_decay_table().get_Cha_decays(0);
   const int pdg_chi = MSSM_info::get_pdg_code_for_particle(MSSM_info::Chi, 0);
   // Cha is the negatively charged chargino
   const double width = cha_decays.get_decay({pdg_chi, -211}).get_width();

   // the only open decay
   BOOST_CHECK_CLOSE_FRACTION(cha_decays.get_total_width(), width, 1e-12);

   const double G_F = qedqcd.displayFermiConstant();
   const double V_ud = std::abs(qedqcd.get_complex_ckm()(0, 0));
   const double f_pi = pion_decay_constant;
   const double m_pi = pion_charged_mass;
   const double wino_limit = 2. * G_F * G_F * V_ud * V_ud * f_pi * f_pi * dm *
                             dm * dm / std::numbers::pi *
                             std::sqrt(1. - m_pi * m_pi / (dm * dm));

   BOOST_TEST_MESSAGE("width = " << width << " GeV, wino limit = " << wino_limit
                                 << " GeV, c tau = "
                                 << 1.973269804e-16 / width * 100. << " cm");

   // corrections: gaugino-higgsino mixing (mu = 2 TeV) and O(Delta m/m)
   BOOST_CHECK_CLOSE_FRACTION(width, wino_limit, 1e-2);
}
