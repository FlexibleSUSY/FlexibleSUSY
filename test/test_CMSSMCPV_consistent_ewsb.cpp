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

// Consistent EWSB solution in the CP-violating CMSSM with the EWSB
// output parameters {Re[BMu], Im[BMu], Mu}: the real and imaginary
// parts of the complex parameter BMu are outputs, and the complex
// parameter Mu is an output with a fixed phase (Mu = PhaseMu |Mu|).
// Mu enters the chargino, neutralino and sfermion masses and the
// sfermion couplings.  There are four EWSB eqs. (two CP-even, two
// CP-odd, one of them linearly dependent) for three outputs, so the
// Jacobian is built from the linearly independent eqs.  The symbolic
// 2-loop shifts are compared with the numerical derivative at random
// points with CP phases.

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_CMSSMCPV_consistent_ewsb

#include <boost/test/unit_test.hpp>

#include "test_consistent_ewsb.hpp"
#include "wrappers.hpp"
#include "models/CMSSMCPV/CMSSMCPV_two_scale_spectrum_generator.hpp"
#include "models/CMSSMCPV/CMSSMCPV_mass_eigenstates_landau_gauge.hpp"

#include <Eigen/LU>

#include <algorithm>
#include <cmath>
#include <random>

using namespace flexiblesusy;
using namespace flexiblesusy::test_consistent_ewsb;

namespace {

using Spectrum_generator = CMSSMCPV_spectrum_generator<Two_scale>;

constexpr unsigned seed = 769109274u;

CMSSMCPV_input_parameters random_input(std::mt19937& rng)
{
   std::uniform_real_distribution<double> u(0., 1.);
   const auto uni = [&](double a, double b) { return a + (b - a)*u(rng); };

   CMSSMCPV_input_parameters input;
   input.m0 = uni(300., 1000.);
   input.m12 = uni(300., 1000.);
   input.TanBeta = uni(5., 20.);
   const double phi_mu = uni(-Pi, Pi);
   input.CosPhiMu = std::cos(phi_mu);
   input.SinPhiMu = std::sin(phi_mu);
   input.Azero = uni(-1000., 1000.);
   input.ImAzero = uni(-1000., 1000.);
   input.Imm12 = uni(-200., 200.);
   input.etaInput = uni(-0.2, 0.2);

   return input;
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE( test_consistent_ewsb_CMSSMCPV )
{
   std::mt19937 rng(seed);
   BOOST_TEST_MESSAGE("random seed: " << seed);

   for (int point = 0; point < 2; point++) {
      CMSSMCPV_input_parameters input;
      Spectrum_generator sg;
      int tries = 0;
      do {
         input = random_input(rng);
         sg = run<Spectrum_generator>(input, 1);
         tries++;
      } while (sg.get_problems().have_problem() && tries < 100);

      BOOST_REQUIRE(!sg.get_problems().have_problem());

      const auto tree = make_tree_level_model(sg.get_model());

      // the Jacobian of the linearly independent EWSB eqs. is regular
      const Eigen::FullPivLU<Eigen::Matrix<double,4,4> > lu(tree.ewsb_jacobian());
      BOOST_CHECK(lu.isInvertible());

      // symbolic shifts (exact derivatives) agree with the numerical derivative
      const auto cmp = compare_symbolic_numerical_shifts(tree);
      BOOST_CHECK(cmp.symbolic);
      BOOST_CHECK_GT(cmp.norm, 0.);
      BOOST_CHECK_LE(cmp.deviation, std::max(1e-7, 10*cmp.error_estimate));

      const auto shifts = tree.calculate_consistent_ewsb_shifts();
      BOOST_CHECK(shifts.symbolic);

      std::cout << "CMSSMCPV point " << point << " (tries " << tries << "): m0 = " << input.m0
                << ", m12 = " << input.m12 << ", tb = " << input.TanBeta
                << ", phase(Mu) = " << std::atan2(input.SinPhiMu, input.CosPhiMu)
                << ", eta = " << input.etaInput << '\n'
                << "   shifts: delta t = " << shifts.tadpoles.transpose()
                << ", |delta Sigma_hh| = " << shifts.self_energy_hh.cwiseAbs().maxCoeff() << '\n';
   }
}
