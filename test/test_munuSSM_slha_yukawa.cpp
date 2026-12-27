#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_munuSSM_slha_yukawa

#include <boost/test/unit_test.hpp>

#include <sstream>

#include <Eigen/Core>

#include "munuSSM_mass_eigenstates.hpp"
#include "munuSSM_model_slha.hpp"
#include "munuSSM_slha_io.hpp"

using namespace flexiblesusy;

// The charged leptons mix with the charginos in the munuSSM, so the 5x5
// mixing matrices can't diagonalize the 3x3 matrix Ye.  The SLHA output
// must then contain the full matrix, not only its diagonal (bug: the
// off-diagonal elements were written as zeros).
BOOST_AUTO_TEST_CASE(test_non_diagonal_lepton_yukawa_coupling)
{
   Eigen::Matrix<double, 3, 3> Ye;
   Ye << 1e-5, 2e-4, 3e-4, 4e-4, 5e-3, -6e-3, 7e-3, 8e-3, 0.1;

   munuSSM_mass_eigenstates model;
   model.set_scale(1000.);
   model.set_Ye(Ye);

   const munuSSM_slha model_slha(model);

   BOOST_TEST((model_slha.get_Ye_slha().matrix() - Ye).norm() == 0.);

   munuSSM_slha_io slha_output;
   slha_output.set_spectrum(model_slha);
   std::ostringstream ostr;
   slha_output.write_to_stream(ostr);

   std::istringstream istr(ostr.str());
   munuSSM_slha_io slha_input;
   slha_input.read_from_stream(istr);
   munuSSM_mass_eigenstates model_read;
   slha_input.fill(model_read);

   // the output has 9 significant digits
   BOOST_TEST((model_read.get_Ye() - Ye).cwiseAbs().maxCoeff() < 1e-9);
}
