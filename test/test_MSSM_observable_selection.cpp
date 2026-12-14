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

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_MSSM_observable_selection

#include <boost/test/unit_test.hpp>

#include "MSSM_input_parameters.hpp"
#include "MSSM_observables.hpp"
#include "MSSM_slha_io.hpp"
#include "MSSM_two_scale_spectrum_generator.hpp"

#include "loop_libraries/loop_library.hpp"
#include "lowe.h"
#include "observables/l_to_l_conversion/settings.hpp"
#include "physical_input.hpp"
#include "spectrum_generator_settings.hpp"
#include "two_scale_solver.hpp"

#include <cstddef>
#include <sstream>
#include <string>

using namespace flexiblesusy;

namespace
{

/// MSSM at a CMSSM-like point with slepton flavour mixing, so that the
/// a_l and the LFV observables are non-zero (the EDMs vanish: real
/// parameters)
MSSM_mass_eigenstates calculate_model(softsusy::QedQcd& qedqcd,
                                      Spectrum_generator_settings& settings)
{
   const double M = 1000.;
   const double M2 = M * M;
   std::ostringstream s;
   s << "Block MODSEL\n    6   1\n"
        "Block FlexibleSUSY\n    0   1.0e-04\n   31   1\n"
        "Block MINPAR\n    3   10\n    4   1\n"
        "Block EXTPAR\n    0   1.9422e+16\n   21   "
     << M2 << "\n   22   " << M2 << "\n"
     << "Block MSOFTIN\n    1   " << M << "\n    2   " << M << "\n    3   " << M
     << "\n";
   for (const char* block :
        {"MSQ2IN", "MSU2IN", "MSD2IN", "MSL2IN", "MSE2IN"}) {
      const bool sleptons =
         std::string(block) == "MSL2IN" || std::string(block) == "MSE2IN";
      s << "Block " << block << '\n';
      for (int i = 1; i <= 3; i++) {
         for (int k = 1; k <= 3; k++) {
            const double v =
               i == k ? M2 : (sleptons && i + k == 3 ? 0.1 * M2 : 0.);
            s << "  " << i << "  " << k << "  " << v << '\n';
         }
      }
   }

   std::istringstream istr(s.str());
   MSSM_slha_io slha_io;
   slha_io.read_from_stream(istr);
   MSSM_input_parameters input;
   slha_io.fill(settings);
   slha_io.fill(qedqcd);
   slha_io.fill(input);
   Loop_library::set(1);

   MSSM_spectrum_generator<Two_scale> spectrum_generator;
   spectrum_generator.set_settings(settings);
   spectrum_generator.run(qedqcd, input);
   BOOST_REQUIRE(!spectrum_generator.get_problems().have_problem());

   return std::get<0>(spectrum_generator.get_models_slha());
}

MSSM_observables calculate(const MSSM_mass_eigenstates& model,
                           const softsusy::QedQcd& qedqcd,
                           const Spectrum_generator_settings& settings,
                           const MSSM_observables::Selection& selection)
{
   return calculate_observables(model, qedqcd, LToLConversion_settings{},
                                Physical_input{}, settings, selection);
}

} // anonymous namespace

// Each observable can be calculated alone, with the same value as
// when all are calculated; the others aren't calculated.
BOOST_AUTO_TEST_CASE(test_selection)
{
   softsusy::QedQcd qedqcd;
   Spectrum_generator_settings settings;
   const auto model = calculate_model(qedqcd, settings);
   const auto names = MSSM_observables::get_names();
   const auto n =
      static_cast<std::size_t>(MSSM_observables::NUMBER_OF_OBSERVABLES);
   BOOST_REQUIRE_EQUAL(names.size(), n);

   const auto all = calculate_observables(
      model, qedqcd, LToLConversion_settings{}, Physical_input{}, settings);
   BOOST_CHECK(all.calculated.all());
   BOOST_CHECK(!all.problems.have_problem());
   const auto all_values = all.get();

   const auto none = calculate(model, qedqcd, settings, {});
   BOOST_CHECK(none.calculated.none());
   BOOST_CHECK(!none.problems.have_problem());

   for (std::size_t i = 0; i < n; i++) {
      MSSM_observables::Selection selection;
      selection.set(i);
      const auto obs = calculate(model, qedqcd, settings, selection);
      const auto values = obs.get();
      BOOST_TEST_MESSAGE(names[i] << " = " << values(i));

      BOOST_CHECK_MESSAGE(obs.calculated.test(i), names[i]);
      BOOST_CHECK_EQUAL(values(i), all_values(i));
      // a selected real or imaginary part calculates the whole complex
      // observable (and an array all its entries), nothing else
      const bool complex_part =
         names[i].starts_with("Re(") || names[i].starts_with("Im(");
      if (!complex_part) {
         BOOST_CHECK_EQUAL(obs.calculated.count(), 1);
      }
      for (std::size_t k = 0; k < n; k++) {
         if (obs.calculated.test(k)) {
            BOOST_CHECK_EQUAL(values(k), all_values(k));
         } else {
            BOOST_CHECK_EQUAL(values(k), 0.);
         }
      }
   }
}
