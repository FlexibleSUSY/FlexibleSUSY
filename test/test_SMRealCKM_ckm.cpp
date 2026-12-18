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

// SMRealCKM builds the up-type Yukawa couplings from the CKM matrix of
// the input, Yu = sqrt(2)/v upQuarksDRbar CKM, but its parameters are
// real.  The low-scale constraint must then use the real CKM matrix
// (e^(i delta) -> +1 or -1), so that the CKM matrix of the SLHA output
// is unitary and has the input angles, in particular |V_ub| =
// sin(theta_13).  Before, the real part of the complex CKM matrix was
// used, which isn't unitary, and |V_ub| came out too small.

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_SMRealCKM_ckm

#include <boost/test/unit_test.hpp>

#include "SMRealCKM_input_parameters.hpp"
#include "SMRealCKM_model_slha.hpp"
#include "SMRealCKM_two_scale_low_scale_constraint.hpp"
#include "SMRealCKM_two_scale_model.hpp"
#include "SMRealCKM_two_scale_spectrum_generator.hpp"
#include "ckm.hpp"
#include "lowe.h"
#include "spectrum_generator_settings.hpp"

#include <Eigen/Core>

#include <cmath>
#include <complex>
#include <numbers>
#include <tuple>

using namespace flexiblesusy;

namespace
{

using CMat3 = Eigen::Matrix<std::complex<double>, 3, 3>;

CKM_parameters make_ckm_parameters(double delta)
{
   CKM_parameters pars;
   pars.theta_12 = 0.22735;
   pars.theta_13 = 0.0036;
   pars.theta_23 = 0.04208;
   pars.delta = delta;
   return pars;
}

softsusy::QedQcd make_qedqcd(const CKM_parameters& pars)
{
   softsusy::QedQcd qedqcd;
   qedqcd.setCKM(pars);
   return qedqcd;
}

SMRealCKM_input_parameters make_input()
{
   SMRealCKM_input_parameters input;
   input.LambdaIN = 0.2;
   input.Qin = 1000.;
   input.QEWSB = 173.34;
   return input;
}

struct Result {
   CMat3 constraint_ckm; ///< CKM matrix used by the low-scale constraint
   CMat3 slha_ckm;       ///< CKM matrix of the SLHA output
};

Result solve(const CKM_parameters& pars)
{
   const softsusy::QedQcd qedqcd = make_qedqcd(pars);

   Spectrum_generator_settings settings;
   settings.set(Spectrum_generator_settings::pole_mass_loop_order, 1);
   settings.set(Spectrum_generator_settings::ewsb_loop_order, 1);
   SMRealCKM_spectrum_generator<Two_scale> spectrum_generator;
   spectrum_generator.set_settings(settings);
   spectrum_generator.run(qedqcd, make_input());

   BOOST_REQUIRE(!spectrum_generator.get_problems().have_problem());

   auto model = std::get<0>(spectrum_generator.get_models());

   // apply the low-scale constraint to get the CKM matrix it uses
   softsusy::QedQcd qedqcd_mz = qedqcd;
   qedqcd_mz.to(qedqcd_mz.displayPoleMZ());
   SMRealCKM_low_scale_constraint<Two_scale> constraint(&model, qedqcd_mz);
   constraint.initialize();
   model.run_to(constraint.get_scale());
   constraint.apply();
   model.calculate_DRbar_masses();

   const bool convert_masses_to_slha = false;
   const SMRealCKM_slha slha(model, convert_masses_to_slha);

   return {.constraint_ckm = constraint.get_ckm(),
           .slha_ckm = slha.get_ckm_matrix()};
}

double max_diff(const CMat3& a, const CMat3& b)
{
   return (a - b).cwiseAbs().maxCoeff();
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_real_ckm_from_complex_input)
{
   const double pi = std::numbers::pi;

   // delta of the input -> 0 for cos(delta) >= 0, pi otherwise
   for (const auto& [delta, delta_real] :
        {std::tuple{1.2, 0.}, std::tuple{2.5, pi}, std::tuple{0., 0.}}) {
      BOOST_TEST_MESSAGE("delta = " << delta);

      const CMat3 expected = make_ckm_parameters(delta_real).get_complex_ckm();
      const auto result = solve(make_ckm_parameters(delta));

      BOOST_CHECK_LT(max_diff(result.constraint_ckm, expected), 1e-15);
      BOOST_CHECK_LT(max_diff(result.slha_ckm, expected), 1e-6);
      BOOST_CHECK_LT(max_diff(result.slha_ckm * result.slha_ckm.adjoint(),
                              CMat3::Identity()),
                     1e-12);
      BOOST_CHECK_CLOSE_FRACTION(std::abs(result.slha_ckm(0, 2)),
                                 std::sin(0.0036), 1e-6);
   }
}
