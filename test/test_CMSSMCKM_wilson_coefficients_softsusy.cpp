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

// The one-loop four-fermion coefficients of DLToDLCoefficients and
// BrLToLP need the tensor coefficients of the loop library (C_i, D_i,
// ...), which softsusy doesn't have.  The library can be chosen only once
// per process here, so this is a test program of its own.

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_CMSSMCKM_wilson_coefficients_softsusy

#include <boost/test/unit_test.hpp>

#include "CMSSMCKM_input_parameters.hpp"
#include "CMSSMCKM_observables.hpp"
#include "CMSSMCKM_slha_io.hpp"
#include "observables/CMSSMCKM_br_l_to_l_p.hpp"
#include "observables/CMSSMCKM_d_l_to_d_l_coefficients.hpp"
#include "test_CMSSMCKM.hpp"

#include "loop_libraries/loop_library.hpp"
#include "lowe.h"
#include "physical_input.hpp"
#include "spectrum_generator_settings.hpp"
#include "wcxf.hpp"

#include <cmath>

using namespace flexiblesusy;

BOOST_AUTO_TEST_CASE(test_softsusy_without_tensor_coefficients)
{
   Loop_library::set(0);
   BOOST_REQUIRE(!Loop_library::has_tensor_coefficients());

   CMSSMCKM_slha_io slha_io;
   slha_io.read_from_file("model_files/CMSSMCKM/LesHouches.in.CMSSMCKM");

   softsusy::QedQcd qedqcd;
   CMSSMCKM_input_parameters input;
   Spectrum_generator_settings settings;

   slha_io.fill(settings);
   slha_io.fill(qedqcd);
   slha_io.fill(input);

   settings.set(Spectrum_generator_settings::calculate_observables, 0);

   const CMSSMCKM_slha model = setup_CMSSMCKM(input, qedqcd, settings);

   wcxf::Coefficients wet;

   // b -> s mu mu: the dipoles C7, C7', C8, C8' are calculated, the
   // four-fermion coefficients not (NaN), and only the dipoles are added
   // for flavio
   const auto bsmumu = CMSSMCKM_d_l_to_d_l_coefficients::
      calculate_FdFe_FdFe_ListVectorsScalarsBoxes_List01(
         2, 1, 1, 1, model, qedqcd, Physical_input(), &wet);
   BOOST_CHECK(bsmumu.segment<4>(1).isFinite().all());
   BOOST_CHECK(bsmumu.segment<8>(5).isNaN().all());

   // tau -> mu pi0: not calculated
   const auto taumupi =
      CMSSMCKM_br_l_to_l_p::calculate_Fe_to_Fe_P_ListVectorsScalarsBoxes_List01(
         2, 1, model, qedqcd, &wet);
   BOOST_CHECK(taumupi.isNaN().all());

   BOOST_CHECK(wet.get_values().contains("C7_bs"));
   BOOST_CHECK(!wet.get_values().contains("C9_bsmumu"));
   for (const auto& [name, value] : wet.get_values()) {
      BOOST_CHECK_MESSAGE(std::isfinite(value.real()) &&
                             std::isfinite(value.imag()),
                          name);
   }

   // calculate_observables() warns about it in OBSINFO
   const auto observables =
      calculate_observables(model, qedqcd, Physical_input(), settings);
   BOOST_CHECK(observables.problems.general.have_missing_tensor_coefficients());
   BOOST_CHECK_EQUAL(
      observables.problems.general.get_missing_tensor_coefficients_observables(),
      "BrLToLP, DLToDLCoefficients (four-fermion coefficients) at one loop");
   BOOST_CHECK(observables.wet.get_values().contains("C7_bs"));
   BOOST_CHECK(!observables.wet.get_values().contains("C9_bsmumu"));
}
