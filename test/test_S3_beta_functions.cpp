#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_S3_beta_functions

#include <boost/test/unit_test.hpp>

#include "S3_soft_parameters.hpp"

#include <numbers>

using namespace flexiblesusy;

/**
 * 1-loop beta functions of the scalar quartic couplings and mass
 * parameters of the S3 leptoquark model at vanishing gauge and Yukawa
 * couplings, compared with the general formula for the potential
 *
 * V = mu2 |H|^2 + mS3 Tr(S3^+ S3) + Lambdax/2 |H|^4
 *     + lambdaS3/8 (Tr S3^+ S3)^2 + lambdaHS3/2 Tr(S3^+ S3) |H|^2,
 *
 * where the traces include the colour indices: S3 has 9 complex
 * components and H 2, so lambdaS3 is an O(18) and Lambdax an O(4)
 * coupling.  The coefficients follow from
 * 16 pi^2 beta(lambda_abcd) = lambda_abef lambda_efcd + 2 perms and
 * 16 pi^2 beta(m2_ab) = lambda_abef m2_ef.
 */
BOOST_AUTO_TEST_CASE(test_S3_quartic_and_mass_betas)
{
   const double Lambdax = 0.3, lambdaHS3 = 0.4, lambdaS3 = 0.7;
   const double mu2 = 1.3e4, mS3 = 2.1e6;

   S3_soft_parameters p;
   p.set_scale(1000.);
   p.set_loops(1);
   p.set_Lambdax(Lambdax);
   p.set_lambdaHS3(lambdaHS3);
   p.set_lambdaS3(lambdaS3);
   p.set_mu2(mu2);
   p.set_mS3(mS3);

   const S3_soft_parameters beta = p.calc_beta();
   const double k = 1. / (16 * std::numbers::pi * std::numbers::pi);

   BOOST_CHECK_CLOSE_FRACTION(
      beta.get_Lambdax(),
      k * (12 * Lambdax * Lambdax + 4.5 * lambdaHS3 * lambdaHS3), 1e-14);
   BOOST_CHECK_CLOSE_FRACTION(beta.get_lambdaHS3(),
                              k * (2 * lambdaHS3 * lambdaHS3 +
                                   6 * Lambdax * lambdaHS3 +
                                   5 * lambdaS3 * lambdaHS3),
                              1e-14);
   BOOST_CHECK_CLOSE_FRACTION(
      beta.get_lambdaS3(),
      k * (6.5 * lambdaS3 * lambdaS3 + 4 * lambdaHS3 * lambdaHS3), 1e-14);
   BOOST_CHECK_CLOSE_FRACTION(
      beta.get_mu2(), k * (6 * Lambdax * mu2 + 9 * lambdaHS3 * mS3), 1e-14);
   BOOST_CHECK_CLOSE_FRACTION(
      beta.get_mS3(), k * (5 * lambdaS3 * mS3 + 2 * lambdaHS3 * mu2), 1e-14);
}
