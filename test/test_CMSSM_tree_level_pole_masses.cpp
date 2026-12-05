#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_CMSSM_tree_level_pole_masses

#include <boost/test/unit_test.hpp>

#include "CMSSM_mass_eigenstates.hpp"
#include "wrappers.hpp"

#include <Eigen/Core>

#include <cmath>
#include <complex>

using namespace flexiblesusy;

namespace
{

/// masses and mixings as complex arrays, to compare them element-wise
template <class T>
Eigen::ArrayXcd to_array(const T& x)
{
   using Array = Eigen::Array<typename T::Scalar, Eigen::Dynamic, 1>;
   return Eigen::Map<const Array>(x.data(), x.size())
      .template cast<std::complex<double>>();
}

Eigen::ArrayXcd to_array(double x) { return Eigen::ArrayXcd::Constant(1, x); }

CMSSM_mass_eigenstates make_model()
{
   const double vev = 246.;
   const double tan_beta = 10.;
   const double vu = vev * Sin(ArcTan(tan_beta));
   const double vd = vev * Cos(ArcTan(tan_beta));
   const double m0 = 500.;
   const double m12 = 600.;
   const double a0 = -300.;
   const double mu = 400.;

   Eigen::Matrix<double, 3, 3> Yu(Eigen::Matrix<double, 3, 3>::Zero());
   Eigen::Matrix<double, 3, 3> Yd(Eigen::Matrix<double, 3, 3>::Zero());
   Eigen::Matrix<double, 3, 3> Ye(Eigen::Matrix<double, 3, 3>::Zero());
   Yu(2, 2) = 165. * Sqrt(2.) / vu;
   Yd(2, 2) = 2.9 * Sqrt(2.) / vd;
   Ye(2, 2) = 1.777 * Sqrt(2.) / vd;
   const Eigen::Matrix<double, 3, 3> mm0 =
      Sqr(m0) * Eigen::Matrix<double, 3, 3>::Identity();

   CMSSM_mass_eigenstates m;
   m.set_scale(1000.);
   m.set_loops(1);
   m.set_g1(0.47);
   m.set_g2(0.64);
   m.set_g3(1.05);
   m.set_Yu(Yu);
   m.set_Yd(Yd);
   m.set_Ye(Ye);
   m.set_MassB(m12);
   m.set_MassWB(m12);
   m.set_MassG(m12);
   m.set_mq2(mm0);
   m.set_ml2(mm0);
   m.set_md2(mm0);
   m.set_mu2(mm0);
   m.set_me2(mm0);
   m.set_mHd2(Sqr(m0));
   m.set_mHu2(-Sqr(m0));
   m.set_TYu(a0 * Yu);
   m.set_TYd(a0 * Yd);
   m.set_TYe(a0 * Ye);
   m.set_Mu(mu);
   m.set_BMu(Sqr(300.));
   m.set_vu(vu);
   m.set_vd(vd);
   m.set_ewsb_loop_order(0);
   m.solve_ewsb_tree_level();
   m.calculate_DRbar_masses();

   return m;
}

} // anonymous namespace

#define CHECK_EQUAL_TO_RUNNING(par)                                            \
   do {                                                                        \
      const auto running = to_array(m.get_##par());                            \
      const auto pole = to_array(m.get_physical().par);                        \
      BOOST_REQUIRE_EQUAL(running.size(), pole.size());                        \
      for (Eigen::Index i = 0; i < running.size(); i++) {                      \
         BOOST_CHECK_EQUAL(running(i), pole(i));                               \
      }                                                                        \
   } while (false)

// Issue #405: with pole mass loop order 0 the calculate_M<X>_pole()
// functions must give the tree-level masses and mixings.
BOOST_AUTO_TEST_CASE(test_tree_level_pole_masses)
{
   auto m = make_model();
   BOOST_REQUIRE(!m.get_problems().have_problem());

   m.do_calculate_sm_pole_masses(true);
   m.set_pole_mass_loop_order(0);
   m.calculate_pole_masses();

   CHECK_EQUAL_TO_RUNNING(MGlu);
   CHECK_EQUAL_TO_RUNNING(MVZ);
   CHECK_EQUAL_TO_RUNNING(MVWm);
   CHECK_EQUAL_TO_RUNNING(MSd);
   CHECK_EQUAL_TO_RUNNING(ZD);
   CHECK_EQUAL_TO_RUNNING(MSu);
   CHECK_EQUAL_TO_RUNNING(ZU);
   CHECK_EQUAL_TO_RUNNING(MSe);
   CHECK_EQUAL_TO_RUNNING(ZE);
   CHECK_EQUAL_TO_RUNNING(MSv);
   CHECK_EQUAL_TO_RUNNING(ZV);
   CHECK_EQUAL_TO_RUNNING(Mhh);
   CHECK_EQUAL_TO_RUNNING(ZH);
   CHECK_EQUAL_TO_RUNNING(MAh);
   CHECK_EQUAL_TO_RUNNING(ZA);
   CHECK_EQUAL_TO_RUNNING(MHpm);
   CHECK_EQUAL_TO_RUNNING(ZP);
   CHECK_EQUAL_TO_RUNNING(MChi);
   CHECK_EQUAL_TO_RUNNING(ZN);
   CHECK_EQUAL_TO_RUNNING(MCha);
   CHECK_EQUAL_TO_RUNNING(UM);
   CHECK_EQUAL_TO_RUNNING(UP);
   CHECK_EQUAL_TO_RUNNING(MFe);
   CHECK_EQUAL_TO_RUNNING(ZEL);
   CHECK_EQUAL_TO_RUNNING(ZER);
   CHECK_EQUAL_TO_RUNNING(MFd);
   CHECK_EQUAL_TO_RUNNING(ZDL);
   CHECK_EQUAL_TO_RUNNING(ZDR);
   CHECK_EQUAL_TO_RUNNING(MFu);
   CHECK_EQUAL_TO_RUNNING(ZUL);
   CHECK_EQUAL_TO_RUNNING(ZUR);
}

// A single pole mass, as used in a constraint, at tree level.
BOOST_AUTO_TEST_CASE(test_tree_level_single_pole_mass)
{
   auto m = make_model();

   m.set_pole_mass_loop_order(1);
   m.calculate_Mhh_pole();
   const double Mh_1l = m.get_physical().Mhh(0);

   m.set_pole_mass_loop_order(0);
   m.calculate_Mhh_pole();
   const double Mh_0l = m.get_physical().Mhh(0);

   BOOST_CHECK_EQUAL(Mh_0l, m.get_Mhh(0));
   // make sure the check above isn't trivial
   BOOST_CHECK_GT(std::abs(Mh_1l - Mh_0l), 1.);
}
