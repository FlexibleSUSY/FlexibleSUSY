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

// In UMSSM the SM gauge couplings belong to the SLHA block "gauge" and
// the U(1)' coupling gp to "GAUGE" (SARAH's names).  SLHA block names
// are case-insensitive, so all four must be written to one block, and
// UMSSM_slha_io::fill() must read them back.

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_UMSSM_slha_gauge_blocks

#include <boost/test/unit_test.hpp>

#include "UMSSM_mass_eigenstates.hpp"
#include "UMSSM_model_slha.hpp"
#include "UMSSM_slha_io.hpp"

#include <sstream>
#include <string>

using namespace flexiblesusy;

BOOST_AUTO_TEST_CASE(test_gauge_couplings_written_and_read)
{
   UMSSM_mass_eigenstates model;
   model.set_scale(1000.);
   model.set_g1(0.47);
   model.set_g2(0.64);
   model.set_g3(1.03);
   model.set_gp(0.55);
   model.set_vd(24.);
   model.set_vu(240.);
   model.set_vS(5000.);

   const UMSSM_slha slha(model, false);

   UMSSM_slha_io slha_io;
   slha_io.set_spectrum(slha);

   std::stringstream ss;
   slha_io.write_to_stream(ss);
   const std::string output = ss.str();

   // one block, which contains all gauge couplings
   BOOST_CHECK_EQUAL(output.find("Block GAUGE"), std::string::npos);
   BOOST_CHECK_NE(output.find("Block gauge"), std::string::npos);

   UMSSM_slha_io slha_io_read;
   slha_io_read.read_from_stream(ss);

   UMSSM_mass_eigenstates read;
   slha_io_read.fill(read);

   // the output has 9 significant digits
   const double eps = 1e-8;

   BOOST_CHECK_CLOSE_FRACTION(read.get_g1(), model.get_g1(), eps);
   BOOST_CHECK_CLOSE_FRACTION(read.get_g2(), model.get_g2(), eps);
   BOOST_CHECK_CLOSE_FRACTION(read.get_g3(), model.get_g3(), eps);
   BOOST_CHECK_CLOSE_FRACTION(read.get_gp(), model.get_gp(), eps);
}
