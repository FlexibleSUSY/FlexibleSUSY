#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_SM_tree_level_pole_masses

#include <boost/test/unit_test.hpp>

#include "SM_input_parameters.hpp"
#include "SM_mass_eigenstates.hpp"
#include "standard_model.hpp"
#include "test_SM.hpp"

#include <Eigen/Core>

#include <cmath>
#include <complex>

using namespace flexiblesusy;

/// masses and mixings as complex arrays, to compare them element-wise
template <class T>
Eigen::ArrayXcd to_array(const T& x)
{
   using Array = Eigen::Array<typename T::Scalar, Eigen::Dynamic, 1>;
   return Eigen::Map<const Array>(x.data(), x.size())
      .template cast<std::complex<double>>();
}

Eigen::ArrayXcd to_array(double x) { return Eigen::ArrayXcd::Constant(1, x); }

#define CHECK_POLE_EQUAL_RUNNING(model, par)                                   \
   do {                                                                        \
      const auto running = to_array((model).get_##par());                      \
      const auto pole = to_array((model).get_physical().par);                  \
      BOOST_REQUIRE_EQUAL(running.size(), pole.size());                        \
      for (Eigen::Index i = 0; i < running.size(); i++) {                      \
         BOOST_CHECK_EQUAL(running(i), pole(i));                               \
      }                                                                        \
   } while (false)

// Issue #405: with pole mass loop order 0 the calculate_M<X>_pole()
// functions must give the tree-level masses and mixings.
template <class T>
void test_tree_level_pole_masses(T& m)
{
   SM_input_parameters input;
   input.LambdaIN = 0.25;
   setup_SM_const(m, input);
   m.calculate_DRbar_masses();
   BOOST_REQUIRE(!m.get_problems().have_problem());

   m.set_pole_mass_loop_order(0);
   m.calculate_pole_masses();

   CHECK_POLE_EQUAL_RUNNING(m, Mhh);
   CHECK_POLE_EQUAL_RUNNING(m, MVZ);
   CHECK_POLE_EQUAL_RUNNING(m, MVWp);
   CHECK_POLE_EQUAL_RUNNING(m, MFu);
   CHECK_POLE_EQUAL_RUNNING(m, Vu);
   CHECK_POLE_EQUAL_RUNNING(m, Uu);
   CHECK_POLE_EQUAL_RUNNING(m, MFd);
   CHECK_POLE_EQUAL_RUNNING(m, Vd);
   CHECK_POLE_EQUAL_RUNNING(m, Ud);
   CHECK_POLE_EQUAL_RUNNING(m, MFe);
   CHECK_POLE_EQUAL_RUNNING(m, Ve);
   CHECK_POLE_EQUAL_RUNNING(m, Ue);

   // a single pole mass, as used in a constraint
   m.set_pole_mass_loop_order(1);
   m.calculate_Mhh_pole();
   const double Mh_1l = m.get_physical().Mhh;

   m.set_pole_mass_loop_order(0);
   m.calculate_Mhh_pole();
   const double Mh_0l = m.get_physical().Mhh;

   BOOST_CHECK_EQUAL(Mh_0l, m.get_Mhh());
   // make sure the check above isn't trivial
   BOOST_CHECK_GT(std::abs(Mh_1l - Mh_0l), 1.);
}

BOOST_AUTO_TEST_CASE(test_SM_tree_level_pole_masses)
{
   SM_mass_eigenstates m;
   m.do_calculate_sm_pole_masses(true);
   test_tree_level_pole_masses(m);
}

BOOST_AUTO_TEST_CASE(test_standard_model_tree_level_pole_masses)
{
   standard_model::Standard_model m;
   test_tree_level_pole_masses(m);
}
