#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_amm_loop_functions

#include <boost/test/unit_test.hpp>
#include "amm_loop_functions.hpp"
#include "read_data.hpp"

/**
 * Compares the Barr-Zee 2-loop function FP (arXiv:1502.04199 Eq 26)
 * with generated data.
 *
 * Note: The data has been taken from GM2Calc, where Eq. (70) from
 * arXiv:hep-ph/0609168 is implemented, which differs by
 * Eq. (26) from arXiv:1502.04199 by a factor 2.
 */
BOOST_AUTO_TEST_CASE( test_FP )
{
   using namespace flexiblesusy;
   using namespace amm_loop_functions::two_loop;
   const double eps = 1e-14;
   const auto data = test::read_from_file<double>(
      std::string(TEST_DATA_DIR) + test::PATH_SEPARATOR + "fPS.txt");

   for (const auto d: data) {
      BOOST_REQUIRE(d.size() == 2);
      const double x = d.at(0);
      const double expected = d.at(1);
      const double value = 2*BarrZeeLoopFP(x); // note the factor 2
      BOOST_CHECK_CLOSE_FRACTION(value, expected, eps);
   }
}

/**
 * Compares the Barr-Zee 2-loop function FS (arXiv:1502.04199 Eq 25)
 * with generated data.
 *
 * Note: The data has been taken from GM2Calc, where Eq. (71)
 * arXiv:hep-ph/0609168 from arXiv:hep-ph/0609168 is implemented,
 * which differs by Eq. (25) from arXiv:1502.04199 by a factor 2.
 */
BOOST_AUTO_TEST_CASE( test_FS )
{
   using namespace flexiblesusy;
   using namespace amm_loop_functions::two_loop;
   const double eps = 5e-14;
   const auto data = test::read_from_file<double>(
      std::string(TEST_DATA_DIR) + test::PATH_SEPARATOR + "fS.txt");

   for (const auto d: data) {
      BOOST_REQUIRE(d.size() == 2);
      const double x = d.at(0);
      const double expected = d.at(1);
      const double value = 2*BarrZeeLoopFS(x); // note the factor 2
      BOOST_CHECK_CLOSE_FRACTION(value, expected, eps);
   }
}

/**
 * Compares the Barr-Zee 2-loop function S (arXiv:1502.04199 Eq 27)
 * with generated data.
 *
 * Note: The data has been taken from GM2Calc, where Eq. (72)
 * arXiv:hep-ph/0609168 from arXiv:hep-ph/0609168 is implemented,
 * which differs by Eq. (27) from arXiv:1502.04199 by a prefactor
 * given by the mass ratio passed to the loop function.
 */
BOOST_AUTO_TEST_CASE( test_S )
{
   using namespace flexiblesusy;
   using namespace amm_loop_functions::two_loop;
   const double eps = 1e-14;
   const auto data = test::read_from_file<double>(
      std::string(TEST_DATA_DIR) + test::PATH_SEPARATOR + "fsferm.txt");

   for (const auto d: data) {
      BOOST_REQUIRE(d.size() == 2);
      const double x = d.at(0);
      const double expected = d.at(1);
      const double value = x*BarrZeeLoopS(x); // note the factor x
      BOOST_CHECK_CLOSE_FRACTION(value, expected, eps);
   }
}

/**
 * Compares the Barr-Zee 2-loop function V (arXiv:1502.04199 Eq 28)
 * with generated data.
 */
BOOST_AUTO_TEST_CASE( test_V )
{
   using namespace flexiblesusy;
   using namespace amm_loop_functions::two_loop;
   const double eps = 1e-14;
   const auto data = test::read_from_file<double>(
      std::string(TEST_DATA_DIR) + test::PATH_SEPARATOR + "fv.txt");

   for (const auto d: data) {
      BOOST_REQUIRE(d.size() == 2);
      const double x = d.at(0);
      const double expected = d.at(1);
      const double value = BarrZeeLoopV(x);
      BOOST_CHECK_CLOSE_FRACTION(value, expected, eps);
   }
}

/**
 * Compares the Barr-Zee 2-loop function FPZ with generated data.
 */
BOOST_AUTO_TEST_CASE( test_FPZ )
{
   using namespace flexiblesusy;
   using namespace amm_loop_functions::two_loop;
   const double eps = 1e-7;
   const auto data = test::read_from_file<double>(
      std::string(TEST_DATA_DIR) + test::PATH_SEPARATOR + "FPZ.txt");

   for (const auto d: data) {
      BOOST_REQUIRE(d.size() == 3);
      const double x = d.at(0);
      const double y = d.at(1);
      const double expected = d.at(2);
      const double value = 2*BarrZeeLoopFPZ(x, y);
      BOOST_CHECK_CLOSE_FRACTION(value, expected, eps);
   }
}

/**
 * Compares the Barr-Zee 2-loop function FSZ with generated data.
 */
BOOST_AUTO_TEST_CASE( test_FSZ )
{
   using namespace flexiblesusy;
   using namespace amm_loop_functions::two_loop;
   const double eps = 1e-7;
   const auto data = test::read_from_file<double>(
      std::string(TEST_DATA_DIR) + test::PATH_SEPARATOR + "FSZ.txt");

   for (const auto d: data) {
      BOOST_REQUIRE(d.size() == 3);
      const double x = d.at(0);
      const double y = d.at(1);
      const double expected = d.at(2);
      const double value = 2*BarrZeeLoopFSZ(x, y);
      BOOST_CHECK_CLOSE_FRACTION(value, expected, eps);
   }
}

/**
 * Compares the Barr-Zee 2-loop functions FFZ (fermion loop with two
 * different fermions, scalar and Z boson mediators) with data
 * calculated with mpmath at 30 digits (columns: m_x^2, m_y^2, m_S^2,
 * m_Z^2, A, B, C).  The points include m_S = m_Z, m_S at and above the
 * threshold m_x + m_y, an electron next to a TeV fermion and m_x = 0.
 */
BOOST_AUTO_TEST_CASE(test_FFZ)
{
   using namespace flexiblesusy;
   using namespace amm_loop_functions::two_loop;
   const double eps = 1e-12;
   const auto data = test::read_from_file<double>(
      std::string(TEST_DATA_DIR) + test::PATH_SEPARATOR + "BarrZeeLoopFFZ.txt");

   BOOST_REQUIRE(!data.empty());

   for (const auto& d : data) {
      BOOST_REQUIRE(d.size() == 7);
      const auto value = BarrZeeLoopFFZ(d.at(0), d.at(1), d.at(2), d.at(3));
      for (int i = 0; i < 3; i++) {
         BOOST_TEST_INFO("point " << d.at(0) << ' ' << d.at(1) << ' ' << d.at(2)
                                  << ", function " << i);
         if (d.at(4 + i) == 0) {
            BOOST_CHECK_EQUAL(value.at(i), 0.);
         } else {
            BOOST_CHECK_CLOSE_FRACTION(value.at(i), d.at(4 + i), eps);
         }
      }
   }
}

/**
 * For equal fermion masses m, the functions FFZ reduce to the closed
 * forms of the diagonal case:
 *    m^2 (A + B - 2C) = 4 FSZ(m^2/m_S^2, m^2/m_Z^2)   (scalar coupling)
 *    m^2 (A + B + 2C) = -4 FPZ(m^2/m_S^2, m^2/m_Z^2)  (pseudoscalar coupling)
 */
BOOST_AUTO_TEST_CASE(test_FFZ_equal_masses)
{
   using namespace flexiblesusy;
   using namespace amm_loop_functions::two_loop;
   // BarrZeeLoopFS uses a truncated expansion for arguments > 100,
   // which deviates by up to 1e-11
   const double eps = 1e-10;
   const double mz2 = 91.1876 * 91.1876;

   for (const double m : {1., 50., 125. / 2, 91.1876 / 2, 200., 1000., 1e4}) {
      for (const double ms : {10., 125., 91.1876, 500., 3000.}) {
         const double m2 = m * m;
         const double ms2 = ms * ms;
         const auto [A, B, C] = BarrZeeLoopFFZ(m2, m2, ms2, mz2);
         BOOST_TEST_INFO("m = " << m << ", ms = " << ms);
         BOOST_CHECK_CLOSE_FRACTION(
            m2 * (A + B - 2 * C), 4 * BarrZeeLoopFSZ(m2 / ms2, m2 / mz2), eps);
         BOOST_TEST_INFO("m = " << m << ", ms = " << ms);
         BOOST_CHECK_CLOSE_FRACTION(
            m2 * (A + B + 2 * C), -4 * BarrZeeLoopFPZ(m2 / ms2, m2 / mz2), eps);
      }
   }
}
