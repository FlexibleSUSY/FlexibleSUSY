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
 * Tree-level mu -> e conversion in Al of the S1 leptoquark of
 * ScalarLeptoquarks (ScalarLeptoquarksLFV: ScalarLeptoquarks with
 * BrLTo3L and LToLConversion), with left-handed couplings only and with
 * left- and right-handed couplings (scalar and tensor operators).
 *
 * The SARAH model has a real singlet named S, like FeynArts' scalar
 * head. SARAH's FeynArts model file then had no conjugated scalars, so
 * the leptoquark didn't contribute at all (tree-level rate 0); see
 * NPointFunctions/MakeModelFile.m.
 *
 * The reference values are the Fierz-transformed tree-level leptoquark
 * exchange, written in terms of the charge-conjugated up quark with
 * explicit Dirac matrices, for the DR-bar couplings, masses and fermion
 * rotations of FlexibleSUSY at the leptoquark mass, and the rate of
 * Kitano, Koike, Okada [hep-ph/0203110] with FlexibleSUSY's nucleon
 * inputs.  They agreed with FlexibleSUSY to 1e-6 (1.5207364e-10 and
 * 1.1481660e-07) before the Wilson coefficients were run to 1 GeV in the
 * weak effective theory (#984).  The references below include this
 * running (QED for the vector operators, QCD and QED for the scalar ones,
 * combined with the u, d, s masses at 1 GeV): +4.2 % and -0.85 %.  flavio
 * 2.6.1, running the coefficients at the matching scale itself, agrees on
 * the running to 3e-5 and 9e-4.
 */

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_ScalarLeptoquarksLFV_lfv

#include <boost/test/unit_test.hpp>

#include "ScalarLeptoquarksLFV_input_parameters.hpp"
#include "ScalarLeptoquarksLFV_observables.hpp"
#include "ScalarLeptoquarksLFV_slha_io.hpp"
#include "ScalarLeptoquarksLFV_spectrum_generator.hpp"
#include "ScalarLeptoquarksLFV_two_scale_spectrum_generator.hpp"

#include "loop_libraries/loop_library.hpp"
#include "lowe.h"
#include "observables/l_to_l_conversion/settings.hpp"
#include "physical_input.hpp"
#include "spectrum_generator_settings.hpp"
#include "two_scale_solver.hpp"

#include <string>
#include <tuple>

using namespace flexiblesusy;

namespace
{

/// tree-level CR(mu -> e, Al)
double calculate(const std::string& file)
{
   ScalarLeptoquarksLFV_slha_io slha_io;
   slha_io.read_from_file(file);

   Spectrum_generator_settings settings;
   Physical_input physical_input;
   softsusy::QedQcd qedqcd;
   ScalarLeptoquarksLFV_input_parameters input;
   LToLConversion_settings lto;
   slha_io.fill(settings);
   slha_io.fill(qedqcd);
   slha_io.fill(input);
   slha_io.fill(physical_input);
   slha_io.fill(lto);
   settings.set(Spectrum_generator_settings::calculate_observables, 0);
   settings.set(Spectrum_generator_settings::loop_library, 1);
   Loop_library::set(1);

   ScalarLeptoquarksLFV_spectrum_generator<Two_scale> spectrum_generator;
   spectrum_generator.set_settings(settings);
   spectrum_generator.run(qedqcd, input);
   BOOST_REQUIRE(!spectrum_generator.get_problems().have_problem());

   const auto model = std::get<0>(spectrum_generator.get_models_slha());
   const auto obs =
      calculate_observables(model, qedqcd, lto, physical_input, settings);

   return obs.Fe2Fe1inAl_All_0loop(0).real();
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_left_handed)
{
   const double ref = 1.5846913394e-10;
   BOOST_CHECK_CLOSE_FRACTION(
      calculate("test/data/ScalarLeptoquarksLFV/left.in"), ref, 1e-5);
}

BOOST_AUTO_TEST_CASE(test_left_and_right_handed)
{
   const double ref = 1.1384355304e-07;
   BOOST_CHECK_CLOSE_FRACTION(
      calculate("test/data/ScalarLeptoquarksLFV/mixed.in"), ref, 1e-5);
}
