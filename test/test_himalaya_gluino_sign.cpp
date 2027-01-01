#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_himalaya_gluino_sign

#include <boost/test/unit_test.hpp>

#include "himalaya_gluino_sign.hpp"

#include <Eigen/Core>

using namespace flexiblesusy;

namespace
{

/// same members as himalaya::Parameters (Himalaya >= 2), as far as needed
struct Parameters {
   double mu{1.}, g3{2.}, M1{3.}, M2{4.}, MG{5.}, MA{6.};
   double s2t{0.1}, s2b{0.2}, s2tau{0.3};
   double theta_t{0.4}, theta_b{0.5}, theta_tau{0.6};
   Eigen::Matrix3d Au{Eigen::Matrix3d::Constant(7.)};
   Eigen::Matrix3d Ad{Eigen::Matrix3d::Constant(8.)};
   Eigen::Matrix3d Ae{Eigen::Matrix3d::Constant(9.)};
};

/// members in Himalaya 1
struct Parameters_v1 {
   double mu{1.}, MG{5.}, s2t{0.1}, s2b{0.2}, At{7.}, Ab{8.};
};

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_positive_unchanged)
{
   Parameters p;
   make_gluino_mass_positive(p);

   BOOST_CHECK_EQUAL(p.MG, 5.);
   BOOST_CHECK_EQUAL(p.mu, 1.);
   BOOST_CHECK_EQUAL(p.Au(2, 2), 7.);
   BOOST_CHECK_EQUAL(p.s2t, 0.1);
}

BOOST_AUTO_TEST_CASE(test_negative_rotated)
{
   Parameters p;
   p.MG = -5.;
   make_gluino_mass_positive(p);

   BOOST_CHECK_EQUAL(p.MG, 5.);
   BOOST_CHECK_EQUAL(p.M1, -3.);
   BOOST_CHECK_EQUAL(p.M2, -4.);
   BOOST_CHECK_EQUAL(p.mu, -1.);
   BOOST_CHECK_EQUAL(p.Au(2, 2), -7.);
   BOOST_CHECK_EQUAL(p.Ad(2, 2), -8.);
   BOOST_CHECK_EQUAL(p.Ae(0, 1), -9.);
   BOOST_CHECK_EQUAL(p.s2t, -0.1);
   BOOST_CHECK_EQUAL(p.s2b, -0.2);
   BOOST_CHECK_EQUAL(p.s2tau, -0.3);
   BOOST_CHECK_EQUAL(p.theta_t, -0.4);
   BOOST_CHECK_EQUAL(p.theta_b, -0.5);
   BOOST_CHECK_EQUAL(p.theta_tau, -0.6);
   // not affected by the R rotation
   BOOST_CHECK_EQUAL(p.g3, 2.);
   BOOST_CHECK_EQUAL(p.MA, 6.);
}

BOOST_AUTO_TEST_CASE(test_himalaya_1)
{
   Parameters_v1 p;
   p.MG = -5.;
   make_gluino_mass_positive(p);

   BOOST_CHECK_EQUAL(p.MG, 5.);
   BOOST_CHECK_EQUAL(p.mu, -1.);
   BOOST_CHECK_EQUAL(p.At, -7.);
   BOOST_CHECK_EQUAL(p.Ab, -8.);
   BOOST_CHECK_EQUAL(p.s2t, -0.1);
   BOOST_CHECK_EQUAL(p.s2b, -0.2);
}
