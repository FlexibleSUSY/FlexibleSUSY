#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_CMSSMGSLBroyden_ewsb_failure

#include <boost/test/unit_test.hpp>

#include "CMSSMGSLBroyden_input_parameters.hpp"
#include "CMSSMGSLBroyden_mass_eigenstates.hpp"
#include "CMSSMGSLBroyden_two_scale_ewsb_solver.hpp"
#include "ew_input.hpp"
#include "wrappers.hpp"

#include <Eigen/Core>

#include <cmath>
#include <numbers>

using namespace flexiblesusy;

namespace
{

struct Point {
   double tanBeta, mHd2, mHu2, mu;
   int loop_order;
};

CMSSMGSLBroyden_mass_eigenstates setup(const Point& p)
{
   const double tanBeta = p.tanBeta;
   const double g1 = 0.46;
   const double g2 = 0.65;
   const double g3 = 1.22;
   const double vev = 246.;
   const double vu = vev * std::sin(std::atan(tanBeta));
   const double vd = vev * std::cos(std::atan(tanBeta));
   const double m0 = 1000.;
   const double m12 = 300.;

   Eigen::Matrix<double, 3, 3> Yu(Eigen::Matrix<double, 3, 3>::Zero());
   Eigen::Matrix<double, 3, 3> Yd(Eigen::Matrix<double, 3, 3>::Zero());
   Eigen::Matrix<double, 3, 3> Ye(Eigen::Matrix<double, 3, 3>::Zero());
   Yu(2, 2) = 165.0 * std::numbers::sqrt2 / vu;
   Yd(2, 2) = 2.9 * std::numbers::sqrt2 / vd;
   Ye(2, 2) = 1.777 * std::numbers::sqrt2 / vd;
   const Eigen::Matrix<double, 3, 3> mm0 =
      Sqr(m0) * Eigen::Matrix<double, 3, 3>::Identity();

   CMSSMGSLBroyden_input_parameters input;
   input.m0 = m0;
   input.m12 = m12;
   input.TanBeta = tanBeta;
   input.SignMu = 1;

   CMSSMGSLBroyden_mass_eigenstates m(input);
   m.set_scale(Electroweak_constants::MZ);
   m.set_loops(1);
   m.set_g1(g1);
   m.set_g2(g2);
   m.set_g3(g3);
   m.set_Yu(Yu);
   m.set_Yd(Yd);
   m.set_Ye(Ye);
   m.set_MassB(m12);
   m.set_MassG(m12);
   m.set_MassWB(m12);
   m.set_mq2(mm0);
   m.set_ml2(mm0);
   m.set_md2(mm0);
   m.set_mu2(mm0);
   m.set_me2(mm0);
   m.set_mHd2(p.mHd2);
   m.set_mHu2(p.mHu2);
   m.set_Mu(p.mu);
   m.set_BMu(Sqr(p.mu));
   m.set_vu(vu);
   m.set_vd(vd);
   m.calculate_DRbar_masses();

   return m;
}

double residual(const CMSSMGSLBroyden_mass_eigenstates& m)
{
   return Total(Abs(m.tadpole_equations()));
}

} // anonymous namespace

// At these points the EWSB equations have no solution (mHd2 = mHu2 > 0)
// and GSLBroyden fails.  The EWSB output parameters must then be the
// point closest to a solution: before, they were set to the last
// point of the solver, which was farther away than the initial guess
// (residual larger by up to a factor 1500).
BOOST_AUTO_TEST_CASE(test_CMSSMGSLBroyden_ewsb_no_solution)
{
   const Point points[] = {
      {.tanBeta = 2., .mHd2 = 1e4, .mHu2 = 1e4, .mu = 1., .loop_order = 1},
      {.tanBeta = 10., .mHd2 = 1e4, .mHu2 = 1e4, .mu = 120., .loop_order = 1},
      {.tanBeta = 10., .mHd2 = 1e4, .mHu2 = 1e4, .mu = 120., .loop_order = 2},
   };

   for (const auto& p : points) {
      auto m = setup(p);
      m.set_ewsb_loop_order(p.loop_order);
      const double res_before = residual(m);

      CMSSMGSLBroyden_ewsb_solver<Two_scale> solver;
      solver.set_loop_order(p.loop_order);
      solver.set_precision(1e-5);
      solver.set_number_of_iterations(100);
      const int error = solver.solve(m);
      const double res_after = residual(m);

      BOOST_TEST_MESSAGE("tan(beta) = " << p.tanBeta << ", loop order "
                                        << p.loop_order << ": residual before "
                                        << res_before << ", after "
                                        << res_after);

      BOOST_CHECK_NE(error, 0);
      BOOST_CHECK(std::isfinite(m.get_Mu()));
      BOOST_CHECK(std::isfinite(m.get_BMu()));
      BOOST_CHECK(std::isfinite(res_after));
      BOOST_CHECK_LE(res_after, res_before);
   }
}
