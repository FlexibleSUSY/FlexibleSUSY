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

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_threshold_loop_functions

#include <boost/test/unit_test.hpp>

#include "config.h"
#include "threshold_loop_functions.hpp"
#include "numerics.h"
#include "Li2.hpp"
#include "logger.hpp"
#include "benchmark.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <iterator>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

const char PATH_SEPARATOR =
#ifdef _WIN32
   '\\';
#else
   '/';
#endif

using namespace flexiblesusy;

// D0 at zero momentum for heavy masses with a spread of a few percent
// (MRSSM2 sleptons and neutralinos).  Before the nodes of the divided
// difference were scaled, the polynomial part of x log(x) lost 2.5e-9.
// Reference values: divided differences with 200 digits (mpmath),
// confirmed by a numerical integration over the Feynman parameters.
BOOST_AUTO_TEST_CASE(test_D0_heavy_nearly_degenerate)
{
   using namespace flexiblesusy::threshold_loop_functions;

   struct Values {
      double m12, m22, m32, m42, d0;
   };

   const Values values[] = {
      {957997.58728676219, 957997.58728676219, 998812.54749839008,
       967935.78388883907, 1.76916463671315e-13},
      {1046540.9400157914, 991946.2671180655, 998957.42545691098,
       998957.42545691098, 1.6371946793024939e-13},
   };

   for (const auto& v : values) {
      BOOST_CHECK_CLOSE_FRACTION(D0(std::sqrt(v.m12), std::sqrt(v.m22),
                                    std::sqrt(v.m32), std::sqrt(v.m42)),
                                 v.d0, 1e-12);
   }
}

BOOST_AUTO_TEST_CASE( test_C0 )
{
   using namespace flexiblesusy::threshold_loop_functions;

   struct Values {
      double m1, m2, m3;
   };

   Values value[] = {
      {0, 0, 0},
      {0, 0, 1},
      {0, 1, 1},
      {0, 1, 2},
      {1, 1, 1},
      {1, 1, 0},
      {1, 2, 0},
      {0, 1, 0},
      {1, 0, 1},
      {1, 0, 2},
      {1, 2, 3}
   };

   for (unsigned i = 0; i < sizeof(value)/sizeof(value[0]); i++) {
      BOOST_TEST_MESSAGE("> m1 = " << value[i].m1
                    << ", m2 = " << value[i].m2
                    << ", m3 = " << value[i].m3);
      BOOST_CHECK_CLOSE(softsusy::c0(value[i].m1, value[i].m2, value[i].m3),
                        -Iabc(value[i].m1, value[i].m2, value[i].m3),
                        1e-10);
   }
}

namespace {
   template <typename T> T sqr(T x) { return x*x; }
   template <typename T> T cube(T x) { return x*x*x; }
   template <typename T> T quad(T x) { return x*x*x*x; }
   template <typename T> T pow5(T x) { return x*x*x*x*x; }

   const auto pass_all_1 = [] (double, double) -> bool { return true; };
   const auto pass_all_2 = [] (double, double, double) -> bool { return true; };

   /// tests mono-variate `func' against values from file
   template <typename T>
   void test_1(const char* func_name, T func, double eps,
               std::function<bool(double, double)> filter = pass_all_1)
   {
      const std::string filename(std::string(TEST_DATA_DIR) + PATH_SEPARATOR +
                                 func_name + ".txt");
      BOOST_TEST_MESSAGE("reading file " << filename);

      std::ifstream fstr(filename);
      BOOST_REQUIRE_MESSAGE(fstr, "cannot open file " << filename);
      int n_checked = 0;
      std::string line;
      std::istringstream iss;
      std::vector<double> v(2, 0.0);

      while (std::getline(fstr, line)) {
         iss.clear();
         iss.str(line);

         v.assign(std::istream_iterator<double>(iss),
                  std::istream_iterator<double>());

         if (v.size() < 2) {
            continue;
         }

         const auto x          = v.at(0);
         const auto f_expected = v.at(1);

         if (!filter(x, f_expected)) {
            continue;
         }

         const auto f_fs = func(x);

         BOOST_TEST_MESSAGE("x = " << x << ", " << func_name
                                   << "(expected) = " << f_expected << ", "
                                   << func_name << "(FS) = " << f_fs);

         BOOST_CHECK_CLOSE_FRACTION(f_expected, f_fs, eps);
         n_checked++;
      }

      BOOST_CHECK_MESSAGE(n_checked > 0, "no points checked from " << filename);
   }

   /// tests bi-variate `func' against values from file
   template <typename T>
   void test_2(const char* func_name, T func, double eps,
               std::function<bool(double, double, double)> filter = pass_all_2)
   {
      const std::string filename(std::string(TEST_DATA_DIR) + PATH_SEPARATOR +
                                 func_name + ".txt");
      BOOST_TEST_MESSAGE("reading file " << filename);

      std::ifstream fstr(filename);
      BOOST_REQUIRE_MESSAGE(fstr, "cannot open file " << filename);
      int n_checked = 0;
      std::string line;
      std::istringstream iss;
      std::vector<double> v(2, 0.0);

      while (std::getline(fstr, line)) {
         iss.clear();
         iss.str(line);

         v.assign(std::istream_iterator<double>(iss),
                  std::istream_iterator<double>());

         if (v.size() < 3) {
            continue;
         }

         const auto x          = v.at(0);
         const auto y          = v.at(1);
         const auto f_expected = v.at(2);

         if (!filter(x, y, f_expected)) {
            continue;
         }

         const auto f_fs = func(x, y);

         BOOST_TEST_MESSAGE("x = " << x << ", y = " << y << ", " << func_name
                                   << "(expected) = " << f_expected << ", "
                                   << func_name << "(FS) = " << f_fs);

         BOOST_CHECK_CLOSE_FRACTION(f_expected, f_fs, eps);
         n_checked++;
      }

      BOOST_CHECK_MESSAGE(n_checked > 0, "no points checked from " << filename);
   }
} // anonymous namespace

double F1_bare(double x)
{
   const double x2 = sqr(x);

   return x*std::log(x2)/(x2-1);
}

double F2_bare(double x)
{
   const double x2 = sqr(x);

   return 6*x2*(2-2*x2+(1+x2)*std::log(x2))/cube(x2-1);
}

double F3_bare(double x)
{
   const double x2 = sqr(x);

   return 2*x*(5*(1-x2)+(1+4*x2)*std::log(x2))/(3*sqr(x2-1));
}

double F4_bare(double x)
{
   const double x2 = sqr(x);

   return 2*x*(x2-1-std::log(x2))/sqr(x2-1);
}

double F5_bare(double x)
{
   const double x2 = sqr(x);
   const double x4 = quad(x);

   return 3*x*(1-x4+2*x2*std::log(x2))/cube(1-x2);
}

double F6_bare(double x)
{
   const double x2 = sqr(x);

   return (x2-3)/(4*(1-x2)) + x2*(x2-2)/(2*sqr(1.-x2))*std::log(x2);
}

double F7_bare(double x)
{
   const double x2 = sqr(x);
   const double x4 = quad(x);

   return (-3*(x4-6*x2+1.))/(2*sqr(x2-1))
      + (3*x4*(x2-3.))/(cube(x2-1.))*std::log(x2);
}

double F8_bare(double x1, double x2)
{
   const double x12 = sqr(x1);
   const double x22 = sqr(x2);

   return -2. + 2./(x12-x22)
      *(quad(x1)/(x12-1.)*std::log(x12)
        -quad(x2)/(x22-1.)*std::log(x22));
}

double F9_bare(double x1, double x2)
{
   const double x12 = sqr(x1);
   const double x22 = sqr(x2);

   return 2./(x12-x22)*(x12/(x12-1.)*std::log(x12)-x22/(x22-1.)*std::log(x22));
}

double f1_bare(double r)
{
   const double r2 = sqr(r);

   return (6*(r2+3)*r2)/(7*sqr(r2-1))
      + (6*(r2-5)*quad(r)*std::log(r2))/(7*cube(r2-1));
}

double f2_bare(double r)
{
   const double r2 = sqr(r);

   return (2*(r2+11)*r2)/(9*sqr(r2-1))
      + (2*(5*r2-17)*quad(r)*std::log(r2))/(9*cube(r2-1));
}

double f3_bare(double r)
{
   const double r2 = sqr(r);
   const double r4 = quad(r);

   return (2*(r4+9*r2+2))/(3*sqr(r2-1))
      + (2*(r4-7*r2-6)*r2*std::log(r2))/(3*cube(r2-1));
}

double f4_bare(double r)
{
   const double r2 = sqr(r);
   const double r4 = quad(r);

   return (2*(5*r4+25*r2+6))/(7*sqr(r2-1))
      + (2*(r4-19*r2-18)*r2*std::log(r2))/(7*cube(r2-1));
}

double f5_bare(double r1, double r2)
{
   const double r12 = sqr(r1);
   const double r22 = sqr(r2);

   const double result
      = (1+sqr(r1+r2)-r12*r22)/((r12-1)*(r22-1))
      + (cube(r1)*(r12+1)*std::log(r12))/(sqr(r12-1)*(r1-r2))
      - (cube(r2)*(r22+1)*std::log(r22))/((r1-r2)*sqr(r22-1));

   return 0.75 * result;
}

double f6_bare(double r1, double r2)
{
   const double r12 = sqr(r1);
   const double r22 = sqr(r2);

   const double result
      = (r12+r22+r1*r2-r12*r22)/((r12-1)*(r22-1))
      + (pow5(r1)*std::log(r12))/(sqr(r12-1)*(r1-r2))
      - (pow5(r2)*std::log(r22))/((r1-r2)*sqr(r22-1));

   return 6./7. * result;
}

double f7_bare(double r1, double r2)
{
   const double r12 = sqr(r1);
   const double r22 = sqr(r2);

   const double result
      = (1+r1*r2)/((r12-1)*(r22-1))
      + (cube(r1)*std::log(r12))/(sqr(r12-1)*(r1-r2))
      - (cube(r2)*std::log(r22))/((r1-r2)*sqr(r22-1));

   return 6. * result;
}

double f8_bare(double r1, double r2)
{
   const double r12 = sqr(r1);
   const double r22 = sqr(r2);

   const double result
      = (r1+r2)/((r12-1)*(r22-1))
      + (quad(r1)*std::log(r12))/(sqr(r12-1)*(r1-r2))
      - (quad(r2)*std::log(r22))/((r1-r2)*sqr(r22-1));

   return 1.5 * result;
}

BOOST_AUTO_TEST_CASE(test_F1)
{
   using namespace flexiblesusy::threshold_loop_functions;

   double x;

   x = 1.1;     BOOST_CHECK_CLOSE(F1(x), F1_bare(x), 1e-5);
   x = 1.02;    BOOST_CHECK_CLOSE(F1(x), F1_bare(x), 1e-5);
   x = 1.01;    BOOST_CHECK_CLOSE(F1(x), F1_bare(x), 1e-5);
   x = 1.001;   BOOST_CHECK_CLOSE(F1(x), F1_bare(x), 1e-5);
   x = 1.0001;  BOOST_CHECK_CLOSE(F1(x), F1_bare(x), 1e-5);

   x = 0.1;     BOOST_CHECK_CLOSE(F1(x), F1_bare(x), 1e-5);
   x = 0.02;    BOOST_CHECK_CLOSE(F1(x), F1_bare(x), 1e-5);
   x = 0.01;    BOOST_CHECK_CLOSE(F1(x), F1_bare(x), 1e-5);
   x = 0.001;   BOOST_CHECK_CLOSE(F1(x), F1_bare(x), 1e-5);
   x = 0.0001;  BOOST_CHECK_CLOSE(F1(x), F1_bare(x), 1e-5);
   x = 0.00001; BOOST_CHECK_CLOSE(F1(x), F1_bare(x), 1e-5);

   BOOST_CHECK(!std::isnan(F1(0)));
   BOOST_CHECK(!std::isnan(F1(1)));
}

BOOST_AUTO_TEST_CASE(test_F1_data)
{
   using namespace flexiblesusy::threshold_loop_functions;

   test_1("F1", [] (double x) { return F1(x); }, 1e-14);
}

BOOST_AUTO_TEST_CASE(test_F2)
{
   using namespace flexiblesusy::threshold_loop_functions;

   double x;

   x = 1.1;     BOOST_CHECK_CLOSE(F2(x), F2_bare(x), 1e-5);
   x = 1.02;    BOOST_CHECK_CLOSE(F2(x), F2_bare(x), 1e-5);
   x = 1.01;    BOOST_CHECK_CLOSE(F2(x), F2_bare(x), 1e-5);
   x = 1.001;   BOOST_CHECK_CLOSE(F2(x), F2_bare(x), 1e-5);
   x = 1.0001;  BOOST_CHECK_CLOSE(F2(x), F2_bare(x), 1e-5);

   x = 0.1;     BOOST_CHECK_CLOSE(F2(x), F2_bare(x), 1e-5);
   x = 0.02;    BOOST_CHECK_CLOSE(F2(x), F2_bare(x), 1e-5);
   x = 0.01;    BOOST_CHECK_CLOSE(F2(x), F2_bare(x), 1e-5);
   x = 0.001;   BOOST_CHECK_CLOSE(F2(x), F2_bare(x), 1e-5);
   x = 0.0001;  BOOST_CHECK_CLOSE(F2(x), F2_bare(x), 1e-5);
   x = 0.00001; BOOST_CHECK_CLOSE(F2(x), F2_bare(x), 1e-5);

   BOOST_CHECK(!std::isnan(F2(0)));
   BOOST_CHECK(!std::isnan(F2(1)));
}

BOOST_AUTO_TEST_CASE(test_F2_data)
{
   using namespace flexiblesusy::threshold_loop_functions;

   test_1("F2", [] (double x) { return F2(x); }, 1e-11);
}

BOOST_AUTO_TEST_CASE(test_F3)
{
   using namespace flexiblesusy::threshold_loop_functions;

   double x;

   x = 1.1;     BOOST_CHECK_CLOSE(F3(x), F3_bare(x), 1e-5);
   x = 1.02;    BOOST_CHECK_CLOSE(F3(x), F3_bare(x), 1e-5);
   x = 1.01;    BOOST_CHECK_CLOSE(F3(x), F3_bare(x), 1e-5);
   x = 1.001;   BOOST_CHECK_CLOSE(F3(x), F3_bare(x), 1e-5);
   x = 1.0001;  BOOST_CHECK_CLOSE(F3(x), F3_bare(x), 1e-5);

   x = 0.1;     BOOST_CHECK_CLOSE(F3(x), F3_bare(x), 1e-5);
   x = 0.02;    BOOST_CHECK_CLOSE(F3(x), F3_bare(x), 1e-5);
   x = 0.01;    BOOST_CHECK_CLOSE(F3(x), F3_bare(x), 1e-5);
   x = 0.001;   BOOST_CHECK_CLOSE(F3(x), F3_bare(x), 1e-5);
   x = 0.0001;  BOOST_CHECK_CLOSE(F3(x), F3_bare(x), 1e-5);
   x = 0.00001; BOOST_CHECK_CLOSE(F3(x), F3_bare(x), 1e-5);

   BOOST_CHECK(!std::isnan(F3(0)));
   BOOST_CHECK(!std::isnan(F3(1)));
}

BOOST_AUTO_TEST_CASE(test_F3_data)
{
   using namespace flexiblesusy::threshold_loop_functions;

   test_1("F3", [] (double x) { return F3(x); }, 1e-13);
}

BOOST_AUTO_TEST_CASE(test_F4)
{
   using namespace flexiblesusy::threshold_loop_functions;

   double x;

   x = 1.1;     BOOST_CHECK_CLOSE(F4(x), F4_bare(x), 1e-5);
   x = 1.02;    BOOST_CHECK_CLOSE(F4(x), F4_bare(x), 1e-5);
   x = 1.01;    BOOST_CHECK_CLOSE(F4(x), F4_bare(x), 1e-5);
   x = 1.001;   BOOST_CHECK_CLOSE(F4(x), F4_bare(x), 1e-5);
   x = 1.0001;  BOOST_CHECK_CLOSE(F4(x), F4_bare(x), 1e-5);

   x = 0.1;     BOOST_CHECK_CLOSE(F4(x), F4_bare(x), 1e-5);
   x = 0.02;    BOOST_CHECK_CLOSE(F4(x), F4_bare(x), 1e-5);
   x = 0.01;    BOOST_CHECK_CLOSE(F4(x), F4_bare(x), 1e-5);
   x = 0.001;   BOOST_CHECK_CLOSE(F4(x), F4_bare(x), 1e-5);
   x = 0.0001;  BOOST_CHECK_CLOSE(F4(x), F4_bare(x), 1e-5);
   x = 0.00001; BOOST_CHECK_CLOSE(F4(x), F4_bare(x), 1e-5);

   BOOST_CHECK(!std::isnan(F4(0)));
   BOOST_CHECK(!std::isnan(F4(1)));
}

BOOST_AUTO_TEST_CASE(test_F4_data)
{
   using namespace flexiblesusy::threshold_loop_functions;

   test_1("F4", [] (double x) { return F4(x); }, 1e-14);
}

BOOST_AUTO_TEST_CASE(test_F5)
{
   using namespace flexiblesusy::threshold_loop_functions;

   double x;

   // F5_bare cancels to O((x^2-1)^3) near |x| = 1, so its rounding error
   // is ~eps/(x^2-1)^3: up to 1e-5 relative at |x| = 1.0001
   x = 1.1;     BOOST_CHECK_CLOSE(F5(x), F5_bare(x), 1e-5);
   x = 1.02;    BOOST_CHECK_CLOSE(F5(x), F5_bare(x), 1e-5);
   x = 1.01;    BOOST_CHECK_CLOSE(F5(x), F5_bare(x), 1e-5);
   x = 1.001;   BOOST_CHECK_CLOSE(F5(x), F5_bare(x), 1e-5);
   x = 1.0001;  BOOST_CHECK_CLOSE(F5(x), F5_bare(x), 1e-2);

   x = -1.1;    BOOST_CHECK_CLOSE(F5(x), F5_bare(x), 1e-5);
   x = -1.02;   BOOST_CHECK_CLOSE(F5(x), F5_bare(x), 1e-5);
   x = -1.01;   BOOST_CHECK_CLOSE(F5(x), F5_bare(x), 1e-5);
   x = -1.001;  BOOST_CHECK_CLOSE(F5(x), F5_bare(x), 1e-5);
   x = -1.0001; BOOST_CHECK_CLOSE(F5(x), F5_bare(x), 1e-2);

   x = 0.1;     BOOST_CHECK_CLOSE(F5(x), F5_bare(x), 1e-5);
   x = 0.02;    BOOST_CHECK_CLOSE(F5(x), F5_bare(x), 1e-5);
   x = 0.01;    BOOST_CHECK_CLOSE(F5(x), F5_bare(x), 1e-5);
   x = 0.001;   BOOST_CHECK_CLOSE(F5(x), F5_bare(x), 1e-5);
   x = 0.0001;  BOOST_CHECK_CLOSE(F5(x), F5_bare(x), 1e-5);
   x = 0.00001; BOOST_CHECK_CLOSE(F5(x), F5_bare(x), 1e-5);

   BOOST_CHECK(!std::isnan(F5(0)));
   BOOST_CHECK(!std::isnan(F5(1)));
   BOOST_CHECK(!std::isnan(F5(-1)));
}

BOOST_AUTO_TEST_CASE(test_F5_data)
{
   using namespace flexiblesusy::threshold_loop_functions;

   test_1("F5", [] (double x) { return F5(x); }, 1e-11);
}

BOOST_AUTO_TEST_CASE(test_F6)
{
   using namespace flexiblesusy::threshold_loop_functions;

   double x;

   x = 1.1;     BOOST_CHECK_CLOSE(F6(x), F6_bare(x), 1e-5);
   x = 1.02;    BOOST_CHECK_CLOSE(F6(x), F6_bare(x), 1e-5);
   x = 1.01;    BOOST_CHECK_CLOSE(F6(x), F6_bare(x), 1e-5);
   x = 1.001;   BOOST_CHECK_CLOSE(F6(x), F6_bare(x), 1e-5);
   x = 1.0001;  BOOST_CHECK_CLOSE(F6(x), F6_bare(x), 1e-5);

   x = -1.1;    BOOST_CHECK_CLOSE(F6(x), F6_bare(x), 1e-5);
   x = -1.02;   BOOST_CHECK_CLOSE(F6(x), F6_bare(x), 1e-5);
   x = -1.01;   BOOST_CHECK_CLOSE(F6(x), F6_bare(x), 1e-5);
   x = -1.001;  BOOST_CHECK_CLOSE(F6(x), F6_bare(x), 1e-5);
   x = -1.0001; BOOST_CHECK_CLOSE(F6(x), F6_bare(x), 1e-5);

   x = 0.1;     BOOST_CHECK_CLOSE(F6(x), F6_bare(x), 1e-5);
   x = 0.02;    BOOST_CHECK_CLOSE(F6(x), F6_bare(x), 1e-5);
   x = 0.01;    BOOST_CHECK_CLOSE(F6(x), F6_bare(x), 1e-5);
   x = 0.001;   BOOST_CHECK_CLOSE(F6(x), F6_bare(x), 1e-5);
   x = 0.0001;  BOOST_CHECK_CLOSE(F6(x), F6_bare(x), 1e-5);
   x = 0.00001; BOOST_CHECK_CLOSE(F6(x), F6_bare(x), 1e-5);

   BOOST_CHECK(!std::isnan(F6(0)));
   BOOST_CHECK(!std::isnan(F6(1)));
   BOOST_CHECK(!std::isnan(F6(-1)));
}

BOOST_AUTO_TEST_CASE(test_F6_data)
{
   using namespace flexiblesusy::threshold_loop_functions;

   auto filter_small = [](double x, double f) {
      return std::abs(x - 1.0) > 1e-3 && std::abs(f) > 0.01;
   };

   test_1("F6", [] (double x) { return F6(x); }, 1e-14, filter_small);
}

BOOST_AUTO_TEST_CASE(test_F7)
{
   using namespace flexiblesusy::threshold_loop_functions;

   double x;

   x = 1.1;     BOOST_CHECK_CLOSE(F7(x), F7_bare(x), 1e-5);
   x = 1.02;    BOOST_CHECK_CLOSE(F7(x), F7_bare(x), 1e-5);
   x = 1.01;    BOOST_CHECK_CLOSE(F7(x), F7_bare(x), 1e-5);
   x = 1.001;   BOOST_CHECK_CLOSE(F7(x), F7_bare(x), 1e-5);
   x = 1.0001;  BOOST_CHECK_CLOSE(F7(x), F7_bare(x), 1e-5);

   x = -1.1;    BOOST_CHECK_CLOSE(F7(x), F7_bare(x), 1e-5);
   x = -1.02;   BOOST_CHECK_CLOSE(F7(x), F7_bare(x), 1e-5);
   x = -1.01;   BOOST_CHECK_CLOSE(F7(x), F7_bare(x), 1e-5);
   x = -1.001;  BOOST_CHECK_CLOSE(F7(x), F7_bare(x), 1e-5);
   x = -1.0001; BOOST_CHECK_CLOSE(F7(x), F7_bare(x), 1e-5);

   x = 0.1;     BOOST_CHECK_CLOSE(F7(x), F7_bare(x), 1e-5);
   x = 0.02;    BOOST_CHECK_CLOSE(F7(x), F7_bare(x), 1e-5);
   x = 0.01;    BOOST_CHECK_CLOSE(F7(x), F7_bare(x), 1e-5);
   x = 0.001;   BOOST_CHECK_CLOSE(F7(x), F7_bare(x), 1e-5);
   x = 0.0001;  BOOST_CHECK_CLOSE(F7(x), F7_bare(x), 1e-5);
   x = 0.00001; BOOST_CHECK_CLOSE(F7(x), F7_bare(x), 1e-5);

   BOOST_CHECK(!std::isnan(F7(0)));
   BOOST_CHECK(!std::isnan(F7(1)));
   BOOST_CHECK(!std::isnan(F7(-1)));
}

BOOST_AUTO_TEST_CASE(test_F7_data)
{
   using namespace flexiblesusy::threshold_loop_functions;

   test_1("F7", [] (double x) { return F7(x); }, 1e-11);
}

BOOST_AUTO_TEST_CASE(test_F8)
{
   using namespace flexiblesusy::threshold_loop_functions;

   double x, y = 2.;

   x = 1.1;     BOOST_CHECK_CLOSE(F8(x,y), F8_bare(x,y), 1e-5);
   x = 1.02;    BOOST_CHECK_CLOSE(F8(x,y), F8_bare(x,y), 1e-5);
   x = 1.01;    BOOST_CHECK_CLOSE(F8(x,y), F8_bare(x,y), 1e-5);
   x = 1.001;   BOOST_CHECK_CLOSE(F8(x,y), F8_bare(x,y), 1e-5);
   x = 1.0001;  BOOST_CHECK_CLOSE(F8(x,y), F8_bare(x,y), 1e-5);

   x = 1.1;     BOOST_CHECK_CLOSE(F8(y,x), F8_bare(y,x), 1e-5);
   x = 1.02;    BOOST_CHECK_CLOSE(F8(y,x), F8_bare(y,x), 1e-5);
   x = 1.01;    BOOST_CHECK_CLOSE(F8(y,x), F8_bare(y,x), 1e-5);
   x = 1.001;   BOOST_CHECK_CLOSE(F8(y,x), F8_bare(y,x), 1e-5);
   x = 1.0001;  BOOST_CHECK_CLOSE(F8(y,x), F8_bare(y,x), 1e-5);

   x = 1.1;     BOOST_CHECK_CLOSE(F8(x,x), F8_bare(x,x + 0.0001), 2e-2);
   x = 1.02;    BOOST_CHECK_CLOSE(F8(x,x), F8_bare(x,x + 0.0001), 2e-2);
   x = 1.01;    BOOST_CHECK_CLOSE(F8(x,x), F8_bare(x,x + 0.0001), 2e-2);
   x = 1.001;   BOOST_CHECK_CLOSE(F8(x,x), F8_bare(x,x + 0.0001), 2e-2);
   x = 1.0001;  BOOST_CHECK_CLOSE(F8(x,x), F8_bare(x,x + 0.0001), 2e-2);

   x = 2.1;     BOOST_CHECK_CLOSE(F8(x,x), F8_bare(x,x + 0.0001), 1e-2);
   x = 2.02;    BOOST_CHECK_CLOSE(F8(x,x), F8_bare(x,x + 0.0001), 1e-2);
   x = 2.01;    BOOST_CHECK_CLOSE(F8(x,x), F8_bare(x,x + 0.0001), 1e-2);
   x = 2.001;   BOOST_CHECK_CLOSE(F8(x,x), F8_bare(x,x + 0.0001), 1e-2);
   x = 2.0001;  BOOST_CHECK_CLOSE(F8(x,x), F8_bare(x,x + 0.0001), 1e-2);

   x = 0.1;     BOOST_CHECK_CLOSE(F8(x,1), F8_bare(x,1.000001), 2e-2);
   x = 0.02;    BOOST_CHECK_SMALL(F8(x,1) - F8_bare(x,1.00001), 1e-2);
   x = 0.01;    BOOST_CHECK_SMALL(F8(x,1) - F8_bare(x,1.00001), 1e-2);
   x = 0.001;   BOOST_CHECK_SMALL(F8(x,1) - F8_bare(x,1.00001), 1e-2);
   x = 0.0001;  BOOST_CHECK_SMALL(F8(x,1) - F8_bare(x,1.00001), 1e-2);

   x = 0.1;     BOOST_CHECK_CLOSE(F8(1,x), F8_bare(1.000001,x), 2e-2);
   x = 0.02;    BOOST_CHECK_SMALL(F8(1,x) - F8_bare(1.00001,x), 1e-2);
   x = 0.01;    BOOST_CHECK_SMALL(F8(1,x) - F8_bare(1.00001,x), 1e-2);
   x = 0.001;   BOOST_CHECK_SMALL(F8(1,x) - F8_bare(1.00001,x), 1e-2);
   x = 0.0001;  BOOST_CHECK_SMALL(F8(1,x) - F8_bare(1.00001,x), 1e-2);

   x = 0.1;     BOOST_CHECK_CLOSE(F8(x,0), F8_bare(x,0.00001), 1e-2);
   x = 0.02;    BOOST_CHECK_CLOSE(F8(x,0), F8_bare(x,0.00001), 1e-2);
   x = 0.01;    BOOST_CHECK_CLOSE(F8(x,0), F8_bare(x,0.00001), 1e-2);
   x = 0.001;   BOOST_CHECK_CLOSE(F8(x,0), F8_bare(x,0.00001), 1e-2);
   x = 0.0001;  BOOST_CHECK_CLOSE(F8(x,0), F8_bare(x,0.00001), 1e-2);

   x = 0.1;     BOOST_CHECK_CLOSE(F8(0,x), F8_bare(0.00001,x), 1e-2);
   x = 0.02;    BOOST_CHECK_CLOSE(F8(0,x), F8_bare(0.00001,x), 1e-2);
   x = 0.01;    BOOST_CHECK_CLOSE(F8(0,x), F8_bare(0.00001,x), 1e-2);
   x = 0.001;   BOOST_CHECK_CLOSE(F8(0,x), F8_bare(0.00001,x), 1e-2);
   x = 0.0001;  BOOST_CHECK_CLOSE(F8(0,x), F8_bare(0.00001,x), 1e-2);

   x = 0.0001;  BOOST_CHECK_CLOSE(F8(0,0), F8_bare(x,x+0.00001), 1e-2);

   BOOST_CHECK(!std::isnan(F8(0,0)));
   BOOST_CHECK(!std::isnan(F8(0,1)));
   BOOST_CHECK(!std::isnan(F8(1,0)));
   BOOST_CHECK(!std::isnan(F8(1,1)));
   BOOST_CHECK(!std::isnan(F8(2,2)));

   BOOST_CHECK_CLOSE_FRACTION(F8(-1,0), F8(1,0), 1e-15);
   BOOST_CHECK_CLOSE_FRACTION(F8(0,-1), F8(0,1), 1e-15);
   BOOST_CHECK_CLOSE_FRACTION(F8(-1,-1), F8(1,1), 1e-15);
   BOOST_CHECK_CLOSE_FRACTION(F8(-2,0), F8(2,0), 1e-15);
   BOOST_CHECK_CLOSE_FRACTION(F8(0,-2), F8(0,2), 1e-15);
   BOOST_CHECK_CLOSE_FRACTION(F8(-2,1), F8(2,1), 1e-15);
   BOOST_CHECK_CLOSE_FRACTION(F8(1,-2), F8(1,2), 1e-15);
   BOOST_CHECK_CLOSE_FRACTION(F8(-2,2), F8(2,-2), 1e-15);
   BOOST_CHECK_CLOSE_FRACTION(F8(-2,-2), F8(2,2), 1e-15);
}

BOOST_AUTO_TEST_CASE(test_F8_data)
{
   using namespace flexiblesusy::threshold_loop_functions;

   test_2("F8", [] (double x, double y) { return F8(x, y); }, 1e-10);
}

BOOST_AUTO_TEST_CASE(test_F9)
{
   using namespace flexiblesusy::threshold_loop_functions;

   double x, y = 2.;

   x = 1.1;     BOOST_CHECK_CLOSE(F9(x,y), F9_bare(x,y), 1e-5);
   x = 1.02;    BOOST_CHECK_CLOSE(F9(x,y), F9_bare(x,y), 1e-5);
   x = 1.01;    BOOST_CHECK_CLOSE(F9(x,y), F9_bare(x,y), 1e-5);
   x = 1.001;   BOOST_CHECK_CLOSE(F9(x,y), F9_bare(x,y), 1e-5);
   x = 1.0001;  BOOST_CHECK_CLOSE(F9(x,y), F9_bare(x,y), 1e-5);

   x = 1.1;     BOOST_CHECK_CLOSE(F9(y,x), F9_bare(y,x), 1e-5);
   x = 1.02;    BOOST_CHECK_CLOSE(F9(y,x), F9_bare(y,x), 1e-5);
   x = 1.01;    BOOST_CHECK_CLOSE(F9(y,x), F9_bare(y,x), 1e-5);
   x = 1.001;   BOOST_CHECK_CLOSE(F9(y,x), F9_bare(y,x), 1e-5);
   x = 1.0001;  BOOST_CHECK_CLOSE(F9(y,x), F9_bare(y,x), 1e-5);

   x = 1.1;     BOOST_CHECK_CLOSE(F9(x,x), F9_bare(x,x + 0.0001), 1e-2);
   x = 1.02;    BOOST_CHECK_CLOSE(F9(x,x), F9_bare(x,x + 0.0001), 1e-2);
   x = 1.01;    BOOST_CHECK_CLOSE(F9(x,x), F9_bare(x,x + 0.0001), 1e-2);
   x = 1.001;   BOOST_CHECK_CLOSE(F9(x,x), F9_bare(x,x + 0.0001), 1e-2);
   x = 1.0001;  BOOST_CHECK_CLOSE(F9(x,x), F9_bare(x,x + 0.0001), 1e-2);

   x = -1.1;    BOOST_CHECK_CLOSE(F9(x,x), F9_bare(x,x + 0.0001), 1e-2);
   x = -1.02;   BOOST_CHECK_CLOSE(F9(x,x), F9_bare(x,x + 0.0001), 1e-2);
   x = -1.01;   BOOST_CHECK_CLOSE(F9(x,x), F9_bare(x,x + 0.0001), 1e-2);
   x = -1.001;  BOOST_CHECK_CLOSE(F9(x,x), F9_bare(x,x + 0.0001), 1e-2);
   x = -1.0001; BOOST_CHECK_CLOSE(F9(x,x), F9_bare(x,x - 0.0001), 1e-2);

   x = 2.1;     BOOST_CHECK_CLOSE(F9(x,x), F9_bare(x,x + 0.0001), 1e-2);
   x = 2.02;    BOOST_CHECK_CLOSE(F9(x,x), F9_bare(x,x + 0.0001), 1e-2);
   x = 2.01;    BOOST_CHECK_CLOSE(F9(x,x), F9_bare(x,x + 0.0001), 1e-2);
   x = 2.001;   BOOST_CHECK_CLOSE(F9(x,x), F9_bare(x,x + 0.0001), 1e-2);
   x = 2.0001;  BOOST_CHECK_CLOSE(F9(x,x), F9_bare(x,x + 0.0001), 1e-2);

   x = 0.1;     BOOST_CHECK_CLOSE(F9(x,1), F9_bare(x,1.00001), 1e-2);
   x = 0.02;    BOOST_CHECK_CLOSE(F9(x,1), F9_bare(x,1.00001), 1e-2);
   x = 0.01;    BOOST_CHECK_CLOSE(F9(x,1), F9_bare(x,1.00001), 1e-2);
   x = 0.001;   BOOST_CHECK_CLOSE(F9(x,1), F9_bare(x,1.00001), 1e-2);
   x = 0.0001;  BOOST_CHECK_CLOSE(F9(x,1), F9_bare(x,1.00001), 1e-2);

   x = 0.1;     BOOST_CHECK_CLOSE(F9(1,x), F9_bare(1.00001,x), 1e-2);
   x = 0.02;    BOOST_CHECK_CLOSE(F9(1,x), F9_bare(1.00001,x), 1e-2);
   x = 0.01;    BOOST_CHECK_CLOSE(F9(1,x), F9_bare(1.00001,x), 1e-2);
   x = 0.001;   BOOST_CHECK_CLOSE(F9(1,x), F9_bare(1.00001,x), 1e-2);
   x = 0.0001;  BOOST_CHECK_CLOSE(F9(1,x), F9_bare(1.00001,x), 1e-2);

   x = 0.1;     BOOST_CHECK_CLOSE(F9(x,0), F9_bare(x,0.00001), 1e-2);
   x = 0.02;    BOOST_CHECK_CLOSE(F9(x,0), F9_bare(x,0.00001), 1e-2);
   x = 0.01;    BOOST_CHECK_CLOSE(F9(x,0), F9_bare(x,0.00001), 1e-2);
   x = 0.001;   BOOST_CHECK_CLOSE(F9(x,0), F9_bare(x,0.00001), 1e-2);

   x = 0.1;     BOOST_CHECK_CLOSE(F9(0,x), F9_bare(0.00001,x), 1e-2);
   x = 0.02;    BOOST_CHECK_CLOSE(F9(0,x), F9_bare(0.00001,x), 1e-2);
   x = 0.01;    BOOST_CHECK_CLOSE(F9(0,x), F9_bare(0.00001,x), 1e-2);
   x = 0.001;   BOOST_CHECK_CLOSE(F9(0,x), F9_bare(0.00001,x), 1e-2);

   BOOST_CHECK(!std::isnan(F9(0,1)));
   BOOST_CHECK(!std::isnan(F9(1,0)));
   BOOST_CHECK(!std::isnan(F9(1,1)));
   BOOST_CHECK(!std::isnan(F9(-1,-1)));
   BOOST_CHECK(!std::isnan(F9(2,2)));

   BOOST_CHECK_CLOSE_FRACTION(F9(-1,0), F9(1,0), 1e-15);
   BOOST_CHECK_CLOSE_FRACTION(F9(0,-1), F9(0,1), 1e-15);
   BOOST_CHECK_CLOSE_FRACTION(F9(-1,-1), F9(1,1), 1e-15);
   BOOST_CHECK_CLOSE_FRACTION(F9(-2,0), F9(2,0), 1e-15);
   BOOST_CHECK_CLOSE_FRACTION(F9(0,-2), F9(0,2), 1e-15);
   BOOST_CHECK_CLOSE_FRACTION(F9(-2,1), F9(2,1), 1e-15);
   BOOST_CHECK_CLOSE_FRACTION(F9(1,-2), F9(1,2), 1e-15);
   BOOST_CHECK_CLOSE_FRACTION(F9(-2,2), F9(2,-2), 1e-15);
   BOOST_CHECK_CLOSE_FRACTION(F9(-2,-2), F9(2,2), 1e-15);
}

BOOST_AUTO_TEST_CASE(test_F9_data)
{
   using namespace flexiblesusy::threshold_loop_functions;

   test_2("F9", [] (double x, double y) { return F9(x, y); }, 1e-11);
}

/**
 * F6 at both sides of the borders of its series around |x| = 1 (where the
 * expansion had a wrong sign).  The reference values were calculated with 120
 * digits (mpmath) from the closed form.
 */
BOOST_AUTO_TEST_CASE(test_F6_close_to_one)
{
   using namespace threshold_loop_functions;

   struct Reference {
      double x, F6;
   };

   const std::vector<Reference> references = {
      {0.5, -0.3775521928978203},          {0.83, -0.11830356736282345},
      {0.84, -0.1110620398672255},         {0.98999, -0.006690066697832547},
      {0.9905, -0.006348403509803133},     {0.999, -0.0006668333666583149},
      {1.00000001, 6.666666609483527e-09}, {1.0095, 0.00631832031224892},
      {1.0101, 0.006716366094768459},      {1.14, 0.09016043857003729},
      {1.15, 0.09636546499847505},         {3.0, 0.8939464716576705}};

   for (const auto& r : references) {
      BOOST_TEST_MESSAGE("x = " << r.x);
      BOOST_CHECK_CLOSE_FRACTION(F6(r.x), r.F6, 1e-14);
      BOOST_CHECK_CLOSE_FRACTION(F6(-r.x), r.F6, 1e-14);
   }

   BOOST_CHECK_SMALL(F6(1.), 1e-16);
   BOOST_CHECK_SMALL(F6(-1.), 1e-16);
}

/**
 * F8 with arguments close to 0, to 1 and to each other, and combinations of
 * these limits.  Reference values as in test_F6_close_to_one.
 */
BOOST_AUTO_TEST_CASE(test_F8_limits)
{
   using namespace threshold_loop_functions;

   struct Reference {
      double x1, x2, F8;
   };

   const std::vector<Reference> references = {
      {0.0, 1e-12, -2.0},
      {1e-12, 1e-12, -2.0},
      {1e-12, 1e-07, -1.9999999999993552},
      {0.0, 1e-05, -1.9999999953948298},
      {5e-06, 2e-05, -1.9999999816156189},
      {9e-06, 2.0, 1.6967849630612348},
      {0.0, 1.0, 3e-40},
      {0.0099, 0.9905, -0.018832346756447956},
      {0.005, 1.009, 0.01802254199003221},
      {0.0, 1.009, 0.01797300043349085},
      {1.0, 1.0, 1.0},
      {0.995, 1.009, 1.0053632171800766},
      {1.009, 1.011, 1.026600788477496},
      {1.011, 1.011, 1.0292528446092295},
      {0.5, 1.0099, 0.3755193509203754},
      {1.0, 3.0, 3.3117247113823054},
      {0.3, 0.30001, -1.198084780252132},
      {2.0, 2.00000001, 3.1311899838762334},
      {2.0, 2.00003, 3.131215631240308},
      {100.0, 100.5, 18.430871252100637}};

   // absolute, as F8 has zeros, e.g. F8(0,1) = 0
   const double eps = 1e-12;

   for (const auto& r : references) {
      BOOST_TEST_MESSAGE("x1 = " << r.x1 << ", x2 = " << r.x2);
      // F8 is even in both arguments and symmetric
      for (const double s1 : {1., -1.}) {
         for (const double s2 : {1., -1.}) {
            BOOST_CHECK_SMALL(F8(s1 * r.x1, s2 * r.x2) - r.F8, eps);
            BOOST_CHECK_SMALL(F8(s2 * r.x2, s1 * r.x1) - r.F8, eps);
         }
      }
   }

   BOOST_CHECK_EQUAL(F8(0., 0.), -2.);
}

/**
 * F9 with arguments close to 0, to 1 and to each other, and combinations of
 * these limits.  Reference values as in test_F6_close_to_one.
 */
BOOST_AUTO_TEST_CASE(test_F9_limits)
{
   using namespace threshold_loop_functions;

   struct Reference {
      double x1, x2, F9;
   };

   const std::vector<Reference> references = {
      {0.005, 1.009, 1.9816622616542823},
      {0.0, 1.009, 1.9821340349476035},
      {0.0099, 0.9905, 2.0175087101704356},
      {0.0099, 1.0, 1.9983863334392786},
      {5e-05, 5e-05, 37.61395040321426},
      {1e-07, 1e-07, 62.472382603834546},
      {1e-12, 5e-05, 39.61395030917936},
      {0.0, 5e-05, 39.61395030917939},
      {0.0, 1e-12, 110.52408446371419},
      {0.0, 1.0, 2.0},
      {9e-05, 2.0, 0.9241961671609131},
      {1.0, 1.0, 1.0},
      {0.995, 1.009, 0.9973386699796325},
      {1.009, 1.011, 0.9867988115340603},
      {1.011, 1.011, 0.9854930844558926},
      {0.5, 1.0099, 1.423008081145076},
      {1.0, 3.0, 0.3679694123758117},
      {0.3, 0.30001, 3.617739770755316},
      {2.0, 2.00000001, 0.35860125163645207},
      {2.0, 2.00003, 0.3585969090755266},
      {100.0, 100.5, 0.00019884144014738724}};

   const double eps = 1e-12;

   for (const auto& r : references) {
      BOOST_TEST_MESSAGE("x1 = " << r.x1 << ", x2 = " << r.x2);
      // F9 is even in both arguments and symmetric
      for (const double s1 : {1., -1.}) {
         for (const double s2 : {1., -1.}) {
            BOOST_CHECK_CLOSE_FRACTION(F9(s1 * r.x1, s2 * r.x2), r.F9, eps);
            BOOST_CHECK_CLOSE_FRACTION(F9(s2 * r.x2, s1 * r.x1), r.F9, eps);
         }
      }
   }

   // logarithmic divergence
   BOOST_CHECK(std::isinf(F9(0., 0.)));
}

BOOST_AUTO_TEST_CASE(test_f1)
{
   using namespace flexiblesusy::threshold_loop_functions;

   double x;

   x = 1.1;     BOOST_CHECK_CLOSE(f1(x), f1_bare(x), 1e-5);
   x = 1.02;    BOOST_CHECK_CLOSE(f1(x), f1_bare(x), 1e-5);
   x = 1.01;    BOOST_CHECK_CLOSE(f1(x), f1_bare(x), 1e-5);
   x = 1.001;   BOOST_CHECK_CLOSE(f1(x), f1_bare(x), 1e-5);
   x = 1.0001;  BOOST_CHECK_CLOSE(f1(x), f1_bare(x), 1e-5);

   x = -1.1;    BOOST_CHECK_CLOSE(f1(x), f1_bare(x), 1e-5);
   x = -1.02;   BOOST_CHECK_CLOSE(f1(x), f1_bare(x), 1e-5);
   x = -1.01;   BOOST_CHECK_CLOSE(f1(x), f1_bare(x), 1e-5);
   x = -1.001;  BOOST_CHECK_CLOSE(f1(x), f1_bare(x), 1e-5);
   x = -1.0001; BOOST_CHECK_CLOSE(f1(x), f1_bare(x), 1e-5);

   x = 0.1;     BOOST_CHECK_CLOSE(f1(x), f1_bare(x), 1e-5);
   x = 0.02;    BOOST_CHECK_CLOSE(f1(x), f1_bare(x), 1e-5);
   x = 0.01;    BOOST_CHECK_CLOSE(f1(x), f1_bare(x), 1e-5);
   x = 0.001;   BOOST_CHECK_SMALL(f1(x) - f1_bare(x), 1e-5);
   x = 0.0001;  BOOST_CHECK_SMALL(f1(x) - f1_bare(x), 1e-5);

   BOOST_CHECK(!std::isnan(f1(0.)));
}

BOOST_AUTO_TEST_CASE(test_f1_data)
{
   using namespace flexiblesusy::threshold_loop_functions;

   auto filter_small = [](double x, double f) {
      return std::abs(f) > 1e-5;
   };

   test_1("f1_", [] (double x) { return f1(x); }, 1e-11, filter_small);
}

BOOST_AUTO_TEST_CASE(test_f2)
{
   using namespace flexiblesusy::threshold_loop_functions;

   double x;

   x = 1.1;     BOOST_CHECK_CLOSE(f2(x), f2_bare(x), 1e-5);
   x = 1.02;    BOOST_CHECK_CLOSE(f2(x), f2_bare(x), 1e-5);
   x = 1.01;    BOOST_CHECK_CLOSE(f2(x), f2_bare(x), 1e-5);
   x = 1.001;   BOOST_CHECK_CLOSE(f2(x), f2_bare(x), 1e-5);
   x = 1.0001;  BOOST_CHECK_CLOSE(f2(x), f2_bare(x), 1e-5);

   x = -1.1;    BOOST_CHECK_CLOSE(f2(x), f2_bare(x), 1e-5);
   x = -1.02;   BOOST_CHECK_CLOSE(f2(x), f2_bare(x), 1e-5);
   x = -1.01;   BOOST_CHECK_CLOSE(f2(x), f2_bare(x), 1e-5);
   x = -1.001;  BOOST_CHECK_CLOSE(f2(x), f2_bare(x), 1e-5);
   x = -1.0001; BOOST_CHECK_CLOSE(f2(x), f2_bare(x), 1e-5);

   x = 0.1;     BOOST_CHECK_CLOSE(f2(x), f2_bare(x), 1e-5);
   x = 0.02;    BOOST_CHECK_CLOSE(f2(x), f2_bare(x), 1e-5);
   x = 0.01;    BOOST_CHECK_CLOSE(f2(x), f2_bare(x), 1e-5);
   x = 0.001;   BOOST_CHECK_SMALL(f2(x) - f2_bare(x), 1e-5);
   x = 0.0001;  BOOST_CHECK_SMALL(f2(x) - f2_bare(x), 1e-5);
   x = 0.00001; BOOST_CHECK_SMALL(f2(x) - f2_bare(x), 1e-5);
   x = 1e-8;    BOOST_CHECK_SMALL(f2(x) - f2_bare(x), 1e-5);

   BOOST_CHECK(!std::isnan(f2(0.)));
}

BOOST_AUTO_TEST_CASE(test_f2_data)
{
   using namespace flexiblesusy::threshold_loop_functions;

   auto filter_small = [](double x, double f) {
      return std::abs(f) > 1e-5;
   };

   test_1("f2_", [] (double x) { return f2(x); }, 1e-11, filter_small);
}

BOOST_AUTO_TEST_CASE(test_f3)
{
   using namespace flexiblesusy::threshold_loop_functions;

   double x;

   x = 1.1;     BOOST_CHECK_CLOSE(f3(x), f3_bare(x), 1e-5);
   x = 1.02;    BOOST_CHECK_CLOSE(f3(x), f3_bare(x), 1e-5);
   x = 1.01;    BOOST_CHECK_CLOSE(f3(x), f3_bare(x), 1e-5);
   x = 1.001;   BOOST_CHECK_CLOSE(f3(x), f3_bare(x), 1e-5);
   x = 1.0001;  BOOST_CHECK_CLOSE(f3(x), f3_bare(x), 1e-5);

   x = -1.1;    BOOST_CHECK_CLOSE(f3(x), f3_bare(x), 1e-5);
   x = -1.02;   BOOST_CHECK_CLOSE(f3(x), f3_bare(x), 1e-5);
   x = -1.01;   BOOST_CHECK_CLOSE(f3(x), f3_bare(x), 1e-5);
   x = -1.001;  BOOST_CHECK_CLOSE(f3(x), f3_bare(x), 1e-5);
   x = -1.0001; BOOST_CHECK_CLOSE(f3(x), f3_bare(x), 1e-5);

   x = 0.1;     BOOST_CHECK_CLOSE(f3(x), f3_bare(x), 1e-5);
   x = 0.02;    BOOST_CHECK_CLOSE(f3(x), f3_bare(x), 1e-5);
   x = 0.01;    BOOST_CHECK_CLOSE(f3(x), f3_bare(x), 1e-5);
   x = 0.001;   BOOST_CHECK_SMALL(f3(x) - f3_bare(x), 1e-5);
   x = 0.0001;  BOOST_CHECK_SMALL(f3(x) - f3_bare(x), 1e-5);
   x = 0.00001; BOOST_CHECK_SMALL(f3(x) - f3_bare(x), 1e-5);
   x = 1e-8;    BOOST_CHECK_SMALL(f3(x) - f3_bare(x), 1e-5);

   BOOST_CHECK(!std::isnan(f3(0.)));
}

BOOST_AUTO_TEST_CASE(test_f3_data)
{
   using namespace flexiblesusy::threshold_loop_functions;

   test_1("f3_", [] (double x) { return f3(x); }, 1e-11);
}

BOOST_AUTO_TEST_CASE(test_f4)
{
   using namespace flexiblesusy::threshold_loop_functions;

   double x;

   x = 1.1;     BOOST_CHECK_CLOSE(f4(x), f4_bare(x), 1e-5);
   x = 1.02;    BOOST_CHECK_CLOSE(f4(x), f4_bare(x), 1e-5);
   x = 1.01;    BOOST_CHECK_CLOSE(f4(x), f4_bare(x), 1e-5);
   x = 1.001;   BOOST_CHECK_CLOSE(f4(x), f4_bare(x), 1e-5);
   x = 1.0001;  BOOST_CHECK_CLOSE(f4(x), f4_bare(x), 1e-5);

   x = -1.1;    BOOST_CHECK_CLOSE(f4(x), f4_bare(x), 1e-5);
   x = -1.02;   BOOST_CHECK_CLOSE(f4(x), f4_bare(x), 1e-5);
   x = -1.01;   BOOST_CHECK_CLOSE(f4(x), f4_bare(x), 1e-5);
   x = -1.001;  BOOST_CHECK_CLOSE(f4(x), f4_bare(x), 1e-5);
   x = -1.0001; BOOST_CHECK_CLOSE(f4(x), f4_bare(x), 1e-5);

   x = 0.1;     BOOST_CHECK_CLOSE(f4(x), f4_bare(x), 1e-5);
   x = 0.02;    BOOST_CHECK_CLOSE(f4(x), f4_bare(x), 1e-5);
   x = 0.01;    BOOST_CHECK_CLOSE(f4(x), f4_bare(x), 1e-5);
   x = 0.001;   BOOST_CHECK_SMALL(f4(x) - f4_bare(x), 1e-5);
   x = 0.0001;  BOOST_CHECK_SMALL(f4(x) - f4_bare(x), 1e-5);
   x = 0.00001; BOOST_CHECK_SMALL(f4(x) - f4_bare(x), 1e-5);
   x = 1e-8;    BOOST_CHECK_SMALL(f4(x) - f4_bare(x), 1e-5);

   BOOST_CHECK(!std::isnan(f4(0.)));
}

BOOST_AUTO_TEST_CASE(test_f4_data)
{
   using namespace flexiblesusy::threshold_loop_functions;

   test_1("f4_", [] (double x) { return f4(x); }, 1e-11);
}

BOOST_AUTO_TEST_CASE(test_f5)
{
   using namespace flexiblesusy::threshold_loop_functions;

   double x, y = 2.;

   x = 1.1;     BOOST_CHECK_CLOSE(f5(x,y), f5_bare(x,y), 1e-5);
   x = 1.02;    BOOST_CHECK_CLOSE(f5(x,y), f5_bare(x,y), 1e-5);
   x = 1.01;    BOOST_CHECK_CLOSE(f5(x,y), f5_bare(x,y), 1e-5);
   x = 1.001;   BOOST_CHECK_CLOSE(f5(x,y), f5_bare(x,y), 1e-5);
   x = 1.0001;  BOOST_CHECK_CLOSE(f5(x,y), f5_bare(x,y), 1e-5);

   x = 1.1;     BOOST_CHECK_CLOSE(f5(y,x), f5_bare(y,x), 1e-5);
   x = 1.02;    BOOST_CHECK_CLOSE(f5(y,x), f5_bare(y,x), 1e-5);
   x = 1.01;    BOOST_CHECK_CLOSE(f5(y,x), f5_bare(y,x), 1e-5);
   x = 1.001;   BOOST_CHECK_CLOSE(f5(y,x), f5_bare(y,x), 1e-5);
   x = 1.0001;  BOOST_CHECK_CLOSE(f5(y,x), f5_bare(y,x), 1e-5);

   x = 1.1;     BOOST_CHECK_CLOSE(f5(x,x), f5_bare(x,x + 0.0001), 1e-2);
   x = 1.02;    BOOST_CHECK_CLOSE(f5(x,x), f5_bare(x,x + 0.0001), 1e-2);
   x = 1.01;    BOOST_CHECK_CLOSE(f5(x,x), f5_bare(x,x + 0.0001), 1e-2);
   x = 1.001;   BOOST_CHECK_CLOSE(f5(x,x), f5_bare(x,x + 0.0001), 1e-2);
   x = 1.0001;  BOOST_CHECK_CLOSE(f5(x,x), f5_bare(x,x + 0.0001), 1e-2);

   x = -1.1;    BOOST_CHECK_CLOSE(f5(x,x), f5_bare(x,x + 0.0001), 1e-2);
   x = -1.02;   BOOST_CHECK_CLOSE(f5(x,x), f5_bare(x,x + 0.0001), 1e-2);
   x = -1.01;   BOOST_CHECK_CLOSE(f5(x,x), f5_bare(x,x + 0.0001), 1e-2);
   x = -1.001;  BOOST_CHECK_CLOSE(f5(x,x), f5_bare(x,x + 0.0001), 1e-2);
   x = -1.0001; BOOST_CHECK_CLOSE(f5(x,x), f5_bare(x,x - 0.0001), 1e-2);

   x = 2.1;     BOOST_CHECK_CLOSE(f5(x,x), f5_bare(x,x + 0.0001), 1e-2);
   x = 2.02;    BOOST_CHECK_CLOSE(f5(x,x), f5_bare(x,x + 0.0001), 1e-2);
   x = 2.01;    BOOST_CHECK_CLOSE(f5(x,x), f5_bare(x,x + 0.0001), 1e-2);
   x = 2.001;   BOOST_CHECK_CLOSE(f5(x,x), f5_bare(x,x + 0.0001), 1e-2);
   x = 2.0001;  BOOST_CHECK_CLOSE(f5(x,x), f5_bare(x,x + 0.0001), 1e-2);

   x = 0.1;     BOOST_CHECK_CLOSE(f5(x,0), f5_bare(x,0.00001), 1e-2);
   x = 0.02;    BOOST_CHECK_CLOSE(f5(x,0), f5_bare(x,0.00001), 1e-2);
   x = 0.01;    BOOST_CHECK_CLOSE(f5(x,0), f5_bare(x,0.00001), 1e-2);
   x = 0.001;   BOOST_CHECK_CLOSE(f5(x,0), f5_bare(x,0.00001), 1e-2);
   x = 0.0001;  BOOST_CHECK_CLOSE(f5(x,0), f5_bare(x,0.00001), 1e-2);

   x = 0.1;     BOOST_CHECK_CLOSE(f5(0,x), f5_bare(0.00001,x), 1e-2);
   x = 0.02;    BOOST_CHECK_CLOSE(f5(0,x), f5_bare(0.00001,x), 1e-2);
   x = 0.01;    BOOST_CHECK_CLOSE(f5(0,x), f5_bare(0.00001,x), 1e-2);
   x = 0.001;   BOOST_CHECK_CLOSE(f5(0,x), f5_bare(0.00001,x), 1e-2);
   x = 0.0001;  BOOST_CHECK_CLOSE(f5(0,x), f5_bare(0.00001,x), 1e-2);

   x = 0.0001;  BOOST_CHECK_CLOSE(f5(0,0), f5_bare(x,x+0.00001), 1e-2);

   x = 0.1;     BOOST_CHECK_CLOSE(f5(x,1), f5_bare(x,1.00001), 1e-2);
   x = 0.02;    BOOST_CHECK_CLOSE(f5(x,1), f5_bare(x,1.00001), 1e-2);
   x = 0.01;    BOOST_CHECK_CLOSE(f5(x,1), f5_bare(x,1.00001), 1e-2);
   x = 0.001;   BOOST_CHECK_CLOSE(f5(x,1), f5_bare(x,1.00001), 1e-2);
   x = 0.0001;  BOOST_CHECK_CLOSE(f5(x,1), f5_bare(x,1.00001), 1e-2);

   x = 0.1;     BOOST_CHECK_CLOSE(f5(1,x), f5_bare(1.00001,x), 1e-2);
   x = 0.02;    BOOST_CHECK_CLOSE(f5(1,x), f5_bare(1.00001,x), 1e-2);
   x = 0.01;    BOOST_CHECK_CLOSE(f5(1,x), f5_bare(1.00001,x), 1e-2);
   x = 0.001;   BOOST_CHECK_CLOSE(f5(1,x), f5_bare(1.00001,x), 1e-2);
   x = 0.0001;  BOOST_CHECK_CLOSE(f5(1,x), f5_bare(1.00001,x), 1e-2);

   BOOST_CHECK(!std::isnan(f5(0,0)));
   BOOST_CHECK(!std::isnan(f5(0,1)));
   BOOST_CHECK(!std::isnan(f5(1,0)));
   BOOST_CHECK(!std::isnan(f5(1,1)));
   BOOST_CHECK(!std::isnan(f5(2,2)));
}

BOOST_AUTO_TEST_CASE(test_f5_data)
{
   using namespace flexiblesusy::threshold_loop_functions;

   test_2("f5_", [] (double x, double y) { return f5(x, y); }, 3e-10);
}

BOOST_AUTO_TEST_CASE(test_f6)
{
   using namespace flexiblesusy::threshold_loop_functions;

   double x, y = 2.;

   x = 1.1;     BOOST_CHECK_CLOSE(f6(x,y), f6_bare(x,y), 1e-5);
   x = 1.02;    BOOST_CHECK_CLOSE(f6(x,y), f6_bare(x,y), 1e-5);
   x = 1.01;    BOOST_CHECK_CLOSE(f6(x,y), f6_bare(x,y), 1e-5);
   x = 1.001;   BOOST_CHECK_CLOSE(f6(x,y), f6_bare(x,y), 1e-5);
   x = 1.0001;  BOOST_CHECK_CLOSE(f6(x,y), f6_bare(x,y), 1e-5);

   x = 1.1;     BOOST_CHECK_CLOSE(f6(y,x), f6_bare(y,x), 1e-5);
   x = 1.02;    BOOST_CHECK_CLOSE(f6(y,x), f6_bare(y,x), 1e-5);
   x = 1.01;    BOOST_CHECK_CLOSE(f6(y,x), f6_bare(y,x), 1e-5);
   x = 1.001;   BOOST_CHECK_CLOSE(f6(y,x), f6_bare(y,x), 1e-5);
   x = 1.0001;  BOOST_CHECK_CLOSE(f6(y,x), f6_bare(y,x), 1e-5);

   x = 1.1;     BOOST_CHECK_CLOSE(f6(x,x), f6_bare(x,x + 0.0001), 1e-2);
   x = 1.02;    BOOST_CHECK_CLOSE(f6(x,x), f6_bare(x,x + 0.0001), 1e-2);
   x = 1.01;    BOOST_CHECK_CLOSE(f6(x,x), f6_bare(x,x + 0.0001), 1e-2);
   x = 1.001;   BOOST_CHECK_CLOSE(f6(x,x), f6_bare(x,x + 0.0001), 1e-2);
   x = 1.0001;  BOOST_CHECK_CLOSE(f6(x,x), f6_bare(x,x + 0.0001), 1e-2);

   x = -1.1;    BOOST_CHECK_CLOSE(f6(x,x), f6_bare(x,x + 0.0001), 1e-2);
   x = -1.02;   BOOST_CHECK_CLOSE(f6(x,x), f6_bare(x,x + 0.0001), 1e-2);
   x = -1.01;   BOOST_CHECK_CLOSE(f6(x,x), f6_bare(x,x + 0.0001), 1e-2);
   x = -1.001;  BOOST_CHECK_CLOSE(f6(x,x), f6_bare(x,x + 0.0001), 1e-2);
   x = -1.0001; BOOST_CHECK_CLOSE(f6(x,x), f6_bare(x,x - 0.0001), 1e-2);

   x = 2.1;     BOOST_CHECK_CLOSE(f6(x,x), f6_bare(x,x + 0.0001), 1e-2);
   x = 2.02;    BOOST_CHECK_CLOSE(f6(x,x), f6_bare(x,x + 0.0001), 1e-2);
   x = 2.01;    BOOST_CHECK_CLOSE(f6(x,x), f6_bare(x,x + 0.0001), 1e-2);
   x = 2.001;   BOOST_CHECK_CLOSE(f6(x,x), f6_bare(x,x + 0.0001), 1e-2);
   x = 2.0001;  BOOST_CHECK_CLOSE(f6(x,x), f6_bare(x,x + 0.0001), 1e-2);

   x = 0.1;     BOOST_CHECK_CLOSE(f6(x,0), f6_bare(x,0.000001), 1e-2);
   x = 0.02;    BOOST_CHECK_CLOSE(f6(x,0), f6_bare(x,0.000001), 1e-2);
   x = 0.01;    BOOST_CHECK_SMALL(f6(x,0) - f6_bare(x,0.000001), 1e-2);
   x = 0.001;   BOOST_CHECK_SMALL(f6(x,0) - f6_bare(x,0.000001), 1e-2);
   x = 0.0001;  BOOST_CHECK_SMALL(f6(x,0) - f6_bare(x,0.000001), 1e-2);

   x = 0.1;     BOOST_CHECK_CLOSE(f6(0,x), f6_bare(0.000001,x), 1e-2);
   x = 0.02;    BOOST_CHECK_CLOSE(f6(0,x), f6_bare(0.000001,x), 1e-2);
   x = 0.01;    BOOST_CHECK_SMALL(f6(0,x) - f6_bare(0.00001,x), 1e-2);
   x = 0.001;   BOOST_CHECK_SMALL(f6(0,x) - f6_bare(0.00001,x), 1e-2);
   x = 0.0001;  BOOST_CHECK_SMALL(f6(0,x) - f6_bare(0.00001,x), 1e-2);

   x = 0.0001;  BOOST_CHECK_SMALL(f6(0,0) - f6_bare(x,x+0.00001), 1e-5);

   x = 0.1;     BOOST_CHECK_CLOSE(f6(x,1), f6_bare(x,1.00001), 1e-2);
   x = 0.02;    BOOST_CHECK_CLOSE(f6(x,1), f6_bare(x,1.00001), 1e-2);
   x = 0.01;    BOOST_CHECK_CLOSE(f6(x,1), f6_bare(x,1.00001), 1e-2);
   x = 0.001;   BOOST_CHECK_CLOSE(f6(x,1), f6_bare(x,1.00001), 1e-2);
   x = 0.0001;  BOOST_CHECK_CLOSE(f6(x,1), f6_bare(x,1.00001), 1e-2);

   x = 0.1;     BOOST_CHECK_CLOSE(f6(1,x), f6_bare(1.00001,x), 1e-2);
   x = 0.02;    BOOST_CHECK_CLOSE(f6(1,x), f6_bare(1.00001,x), 1e-2);
   x = 0.01;    BOOST_CHECK_CLOSE(f6(1,x), f6_bare(1.00001,x), 1e-2);
   x = 0.001;   BOOST_CHECK_CLOSE(f6(1,x), f6_bare(1.00001,x), 1e-2);
   x = 0.0001;  BOOST_CHECK_CLOSE(f6(1,x), f6_bare(1.00001,x), 1e-2);

   BOOST_CHECK(!std::isnan(f6(0,0)));
   BOOST_CHECK(!std::isnan(f6(0,1)));
   BOOST_CHECK(!std::isnan(f6(1,0)));
   BOOST_CHECK(!std::isnan(f6(1,1)));
   BOOST_CHECK(!std::isnan(f6(2,2)));
}

BOOST_AUTO_TEST_CASE(test_f6_data)
{
   using namespace flexiblesusy::threshold_loop_functions;

   auto filter_small = [](double x, double y, double f) {
      return std::abs(f) > 1e-9;
   };

   test_2("f6_", [] (double x, double y) { return f6(x, y); }, 1e-11, filter_small);
}

BOOST_AUTO_TEST_CASE(test_f7)
{
   using namespace flexiblesusy::threshold_loop_functions;

   double x, y = 2.;

   x = 1.1;     BOOST_CHECK_CLOSE(f7(x,y), f7_bare(x,y), 1e-5);
   x = 1.02;    BOOST_CHECK_CLOSE(f7(x,y), f7_bare(x,y), 1e-5);
   x = 1.01;    BOOST_CHECK_CLOSE(f7(x,y), f7_bare(x,y), 1e-5);
   x = 1.001;   BOOST_CHECK_CLOSE(f7(x,y), f7_bare(x,y), 1e-5);
   x = 1.0001;  BOOST_CHECK_CLOSE(f7(x,y), f7_bare(x,y), 1e-5);

   x = 1.1;     BOOST_CHECK_CLOSE(f7(y,x), f7_bare(y,x), 1e-5);
   x = 1.02;    BOOST_CHECK_CLOSE(f7(y,x), f7_bare(y,x), 1e-5);
   x = 1.01;    BOOST_CHECK_CLOSE(f7(y,x), f7_bare(y,x), 1e-5);
   x = 1.001;   BOOST_CHECK_CLOSE(f7(y,x), f7_bare(y,x), 1e-5);
   x = 1.0001;  BOOST_CHECK_CLOSE(f7(y,x), f7_bare(y,x), 1e-5);

   x = 1.1;     BOOST_CHECK_CLOSE(f7(x,x), f7_bare(x,x + 0.00001), 1e-2);
   x = 1.02;    BOOST_CHECK_CLOSE(f7(x,x), f7_bare(x,x + 0.00001), 1e-2);
   x = 1.01;    BOOST_CHECK_CLOSE(f7(x,x), f7_bare(x,x + 0.00001), 1e-2);
   x = 1.001;   BOOST_CHECK_CLOSE(f7(x,x), f7_bare(x,x + 0.00001), 1e-2);
   x = 1.0001;  BOOST_CHECK_CLOSE(f7(x,x), f7_bare(x,x + 0.00001), 7e-2);

   x = -1.1;    BOOST_CHECK_CLOSE(f7(x,x), f7_bare(x,x + 0.00001), 1e-2);
   x = -1.02;   BOOST_CHECK_CLOSE(f7(x,x), f7_bare(x,x + 0.00001), 1e-2);
   x = -1.01;   BOOST_CHECK_CLOSE(f7(x,x), f7_bare(x,x + 0.00001), 1e-2);
   x = -1.001;  BOOST_CHECK_CLOSE(f7(x,x), f7_bare(x,x + 0.00001), 1e-2);
   x = -1.0001; BOOST_CHECK_CLOSE(f7(x,x), f7_bare(x,x + 0.00001), 1.2e-1);

   x = 2.1;     BOOST_CHECK_CLOSE(f7(x,x), f7_bare(x,x + 0.00001), 4e-2);
   x = 2.02;    BOOST_CHECK_CLOSE(f7(x,x), f7_bare(x,x + 0.00001), 1e-2);
   x = 2.01;    BOOST_CHECK_CLOSE(f7(x,x), f7_bare(x,x + 0.00001), 1e-2);
   x = 2.001;   BOOST_CHECK_CLOSE(f7(x,x), f7_bare(x,x + 0.00001), 1e-2);
   x = 2.0001;  BOOST_CHECK_CLOSE(f7(x,x), f7_bare(x,x + 0.00001), 1e-2);

   x = 0.1;     BOOST_CHECK_CLOSE(f7(x,0), f7_bare(x,0.000001), 1e-2);
   x = 0.02;    BOOST_CHECK_CLOSE(f7(x,0), f7_bare(x,0.000001), 1e-2);
   x = 0.01;    BOOST_CHECK_SMALL(f7(x,0) - f7_bare(x,0.000001), 1e-2);
   x = 0.001;   BOOST_CHECK_SMALL(f7(x,0) - f7_bare(x,0.000001), 1e-2);
   x = 0.0001;  BOOST_CHECK_SMALL(f7(x,0) - f7_bare(x,0.000001), 1e-2);

   x = 0.1;     BOOST_CHECK_CLOSE(f7(0,x), f7_bare(0.000001,x), 1e-2);
   x = 0.02;    BOOST_CHECK_CLOSE(f7(0,x), f7_bare(0.000001,x), 1e-2);
   x = 0.01;    BOOST_CHECK_SMALL(f7(0,x) - f7_bare(0.00001,x), 1e-2);
   x = 0.001;   BOOST_CHECK_SMALL(f7(0,x) - f7_bare(0.00001,x), 1e-2);
   x = 0.0001;  BOOST_CHECK_SMALL(f7(0,x) - f7_bare(0.00001,x), 1e-2);

   x = 0.0001;  BOOST_CHECK_CLOSE(f7(0,0), f7_bare(x,x+0.00001), 1e-2);

   x = 0.1;     BOOST_CHECK_CLOSE(f7(x,1), f7_bare(x,1.00001), 1e-2);
   x = 0.02;    BOOST_CHECK_CLOSE(f7(x,1), f7_bare(x,1.00001), 1e-2);
   x = 0.01;    BOOST_CHECK_CLOSE(f7(x,1), f7_bare(x,1.00001), 1e-2);
   x = 0.001;   BOOST_CHECK_CLOSE(f7(x,1), f7_bare(x,1.00001), 1e-2);
   x = 0.0001;  BOOST_CHECK_CLOSE(f7(x,1), f7_bare(x,1.00001), 1e-2);

   x = 0.1;     BOOST_CHECK_CLOSE(f7(1,x), f7_bare(1.00001,x), 1e-2);
   x = 0.02;    BOOST_CHECK_CLOSE(f7(1,x), f7_bare(1.00001,x), 1e-2);
   x = 0.01;    BOOST_CHECK_CLOSE(f7(1,x), f7_bare(1.00001,x), 1e-2);
   x = 0.001;   BOOST_CHECK_CLOSE(f7(1,x), f7_bare(1.00001,x), 1e-2);
   x = 0.0001;  BOOST_CHECK_CLOSE(f7(1,x), f7_bare(1.00001,x), 1e-2);

   BOOST_CHECK(!std::isnan(f7(0,0)));
   BOOST_CHECK(!std::isnan(f7(0,1)));
   BOOST_CHECK(!std::isnan(f7(1,0)));
   BOOST_CHECK(!std::isnan(f7(1,1)));
   BOOST_CHECK(!std::isnan(f7(2,2)));
}

BOOST_AUTO_TEST_CASE(test_f7_data)
{
   using namespace flexiblesusy::threshold_loop_functions;

   test_2("f7_", [] (double x, double y) { return f7(x, y); }, 5e-10);
}

BOOST_AUTO_TEST_CASE(test_f8)
{
   using namespace flexiblesusy::threshold_loop_functions;

   double x, y = 2.;

   x = 1.1;     BOOST_CHECK_CLOSE(f8(x,y), f8_bare(x,y), 1e-5);
   x = 1.02;    BOOST_CHECK_CLOSE(f8(x,y), f8_bare(x,y), 1e-5);
   x = 1.01;    BOOST_CHECK_CLOSE(f8(x,y), f8_bare(x,y), 1e-5);
   x = 1.001;   BOOST_CHECK_CLOSE(f8(x,y), f8_bare(x,y), 1e-5);
   x = 1.0001;  BOOST_CHECK_CLOSE(f8(x,y), f8_bare(x,y), 1e-5);

   x = 1.1;     BOOST_CHECK_CLOSE(f8(y,x), f8_bare(y,x), 1e-5);
   x = 1.02;    BOOST_CHECK_CLOSE(f8(y,x), f8_bare(y,x), 1e-5);
   x = 1.01;    BOOST_CHECK_CLOSE(f8(y,x), f8_bare(y,x), 1e-5);
   x = 1.001;   BOOST_CHECK_CLOSE(f8(y,x), f8_bare(y,x), 1e-5);
   x = 1.0001;  BOOST_CHECK_CLOSE(f8(y,x), f8_bare(y,x), 1e-5);

   x = 1.1;     BOOST_CHECK_CLOSE(f8(x,x), f8_bare(x,x + 0.0001), 1e-2);
   x = 1.02;    BOOST_CHECK_CLOSE(f8(x,x), f8_bare(x,x + 0.0001), 1e-2);
   x = 1.01;    BOOST_CHECK_CLOSE(f8(x,x), f8_bare(x,x + 0.0001), 1e-2);
   x = 1.001;   BOOST_CHECK_CLOSE(f8(x,x), f8_bare(x,x + 0.0001), 1e-2);
   x = 1.0001;  BOOST_CHECK_CLOSE(f8(x,x), f8_bare(x,x + 0.0001), 1e-2);

   x = -1.1;    BOOST_CHECK_CLOSE(f8(x,x), f8_bare(x,x + 0.0001), 1e-2);
   x = -1.02;   BOOST_CHECK_CLOSE(f8(x,x), f8_bare(x,x + 0.0001), 1e-2);
   x = -1.01;   BOOST_CHECK_CLOSE(f8(x,x), f8_bare(x,x + 0.0001), 1e-2);
   x = -1.001;  BOOST_CHECK_CLOSE(f8(x,x), f8_bare(x,x + 0.0001), 1e-2);
   x = -1.0001; BOOST_CHECK_CLOSE(f8(x,x), f8_bare(x,x - 0.0001), 1e-2);

   x = 2.1;     BOOST_CHECK_CLOSE(f8(x,x), f8_bare(x,x + 0.0001), 1e-2);
   x = 2.02;    BOOST_CHECK_CLOSE(f8(x,x), f8_bare(x,x + 0.0001), 1e-2);
   x = 2.01;    BOOST_CHECK_CLOSE(f8(x,x), f8_bare(x,x + 0.0001), 1e-2);
   x = 2.001;   BOOST_CHECK_CLOSE(f8(x,x), f8_bare(x,x + 0.0001), 1e-2);
   x = 2.0001;  BOOST_CHECK_CLOSE(f8(x,x), f8_bare(x,x + 0.0001), 1e-2);

   x = 0.1;     BOOST_CHECK_CLOSE(f8(x,0), f8_bare(x,0.000001), 1e-2);
   x = 0.02;    BOOST_CHECK_CLOSE(f8(x,0), f8_bare(x,0.000001), 1e-2);
   x = 0.01;    BOOST_CHECK_SMALL(f8(x,0) - f8_bare(x,0.000001), 1e-2);
   x = 0.001;   BOOST_CHECK_SMALL(f8(x,0) - f8_bare(x,0.000001), 1e-2);
   x = 0.0001;  BOOST_CHECK_SMALL(f8(x,0) - f8_bare(x,0.000001), 1e-2);

   x = 0.1;     BOOST_CHECK_CLOSE(f8(0,x), f8_bare(0.000001,x), 1e-2);
   x = 0.02;    BOOST_CHECK_CLOSE(f8(0,x), f8_bare(0.000001,x), 1e-2);
   x = 0.01;    BOOST_CHECK_SMALL(f8(0,x) - f8_bare(0.00001,x), 1e-2);
   x = 0.001;   BOOST_CHECK_SMALL(f8(0,x) - f8_bare(0.00001,x), 1e-2);
   x = 0.0001;  BOOST_CHECK_SMALL(f8(0,x) - f8_bare(0.00001,x), 1e-2);

   x = 0.0001;  BOOST_CHECK_SMALL(f8(0,0) - f8_bare(x,x+0.00001), 1e-2);

   x = 0.1;     BOOST_CHECK_CLOSE(f8(x,1), f8_bare(x,1.00001), 1e-2);
   x = 0.02;    BOOST_CHECK_CLOSE(f8(x,1), f8_bare(x,1.00001), 1e-2);
   x = 0.01;    BOOST_CHECK_CLOSE(f8(x,1), f8_bare(x,1.00001), 1e-2);
   x = 0.001;   BOOST_CHECK_CLOSE(f8(x,1), f8_bare(x,1.00001), 1e-2);
   x = 0.0001;  BOOST_CHECK_CLOSE(f8(x,1), f8_bare(x,1.00001), 1e-2);

   x = 0.1;     BOOST_CHECK_CLOSE(f8(1,x), f8_bare(1.00001,x), 1e-2);
   x = 0.02;    BOOST_CHECK_CLOSE(f8(1,x), f8_bare(1.00001,x), 1e-2);
   x = 0.01;    BOOST_CHECK_CLOSE(f8(1,x), f8_bare(1.00001,x), 1e-2);
   x = 0.001;   BOOST_CHECK_CLOSE(f8(1,x), f8_bare(1.00001,x), 1e-2);
   x = 0.0001;  BOOST_CHECK_CLOSE(f8(1,x), f8_bare(1.00001,x), 1e-2);

   BOOST_CHECK(!std::isnan(f8(0,0)));
   BOOST_CHECK(!std::isnan(f8(0,1)));
   BOOST_CHECK(!std::isnan(f8(1,0)));
   BOOST_CHECK(!std::isnan(f8(1,1)));
   BOOST_CHECK(!std::isnan(f8(2,2)));
}

/**
 * f5-f8 with one or both arguments at or close to 1 and -1 (HSSUSY with
 * MuInput = -M1Input or -M2Input).  The reference values were calculated
 * with 110 digits (mpmath) from the closed forms.
 */
BOOST_AUTO_TEST_CASE(test_f5_f6_f7_f8_close_to_poles)
{
   using namespace threshold_loop_functions;

   struct Reference {
      double r1, r2, f5, f6, f7, f8;
   };

   const std::vector<Reference> references = {
      {0.0, -1.0, 0.75, 0.42857142857142855, 3.0, -0.75},
      {1e-07, -1.0, 0.75, 0.42857138571429, 3.00000029999997,
       -0.7499999249999925},
      {0.01, -1.0, 0.7499946438832317, 0.424328995059795, 3.029654185647289,
       -0.7424258645358818},
      {0.5, -1.0, 0.724125783177793, 0.3369430361549241, 3.434405012337875,
       -0.3206993734577656},
      {1.0, -1.0, 0.75, 0.42857142857142855, 3.0, 1.2142857142857143e-29},
      {2.0, -1.0, 0.9569937345776562, 0.789251414471, 2.13118997532425,
       0.315594987662125},
      {1000.0, -1.0, 9.60280969372854, 10.974200532917799,
       0.0030738194037304247, 0.01845485093260615},
      {0.5, -1.00000001, 0.7241257850169545, 0.33694304057530383,
       3.4344049961085084, -0.3206993779864364},
      {1.0, -0.9999999999, 0.7499999999875, 0.4285714285428571, 3.0000000001,
       5.000000413951855e-11},
      {1.0, -0.99999999, 0.74999999875, 0.4285714257142857, 3.00000001,
       5.000000050123797e-09},
      {1.0, -1.001, 0.75012512495, 0.4288572856143285, 2.9990000002997004,
       -0.0004997500749999236},
      {1.00000001, -1.0, 0.75000000125, 0.4285714314285714, 2.99999999,
       4.9999999446126456e-09},
      {0.99, -1.005, 0.7493969185917894, 0.42717510554421456,
       3.0049496099248127, -0.00751874024683412},
      {1.005, 1.005, 1.0037518501001457, 1.0057099929143118, 0.9900448504009829,
       0.9999925373664722},
      {1.0, 1.011, 1.0041279589180268, 1.0062787812526706, 0.9890722025755209,
       0.9999879992009628},
      {0.98, 1.03, 1.0037668674678304, 1.005674109942291, 0.9904161701466054,
       0.9999309517092065},
      {-1.0, -1.002, 1.0007500996005139, 1.0011426284574363, 0.9980023976020558,
       -0.9999996005993149},
      {3.0, -1.02, 1.2213447963506763, 1.1708286846782783, 1.574957578057462,
       0.4263169954409235},
      {2.0, -2.00000001, 1.060490603521025, 0.9695914099031, 1.6967849588465003,
       -2.17202504090858e-09}};

   const double eps = 1e-10;

   for (const auto& r : references) {
      BOOST_TEST_MESSAGE("r1 = " << r.r1 << ", r2 = " << r.r2);
      // f5, f6, f7 are even and f8 is odd under (r1,r2) -> (-r1,-r2),
      // all are symmetric under r1 <-> r2
      for (const double s : {1., -1.}) {
         const double x = s * r.r1;
         const double y = s * r.r2;
         BOOST_CHECK_CLOSE_FRACTION(f5(x, y), r.f5, eps);
         BOOST_CHECK_CLOSE_FRACTION(f5(y, x), r.f5, eps);
         BOOST_CHECK_CLOSE_FRACTION(f6(x, y), r.f6, eps);
         BOOST_CHECK_CLOSE_FRACTION(f6(y, x), r.f6, eps);
         BOOST_CHECK_CLOSE_FRACTION(f7(x, y), r.f7, eps);
         BOOST_CHECK_CLOSE_FRACTION(f7(y, x), r.f7, eps);
         BOOST_CHECK_SMALL(f8(x, y) - s * r.f8, eps);
         BOOST_CHECK_SMALL(f8(y, x) - s * r.f8, eps);
      }
   }
}

BOOST_AUTO_TEST_CASE(test_f8_data)
{
   using namespace flexiblesusy::threshold_loop_functions;

   auto filter_small = [](double x, double y, double f) {
      return std::abs(f) > 1e-10;
   };

   test_2("f8_", [] (double x, double y) { return f8(x, y); }, 3e-10, filter_small);
}

/**
 * Functions of one argument and their derivatives at and close to x = 1 and
 * x = -1, and at both sides of the border |x^2 - 1| = 0.3 of the series.  The
 * reference values were calculated with 300 digits (mpmath) from the
 * closed forms.
 */
BOOST_AUTO_TEST_CASE(test_one_argument_close_to_one)
{
   using namespace threshold_loop_functions;

   struct Reference {
      const char* name;
      double (*function)(double);
      double parity; ///< f(-x) = parity f(x)
      std::vector<double> values;
   };

   const std::vector<double> x = {0.5,        0.83,   0.84,  0.99, 0.9989, 1.0,
                                  1.00000001, 1.0011, 1.011, 1.14, 1.15,   3.0};

   const std::vector<Reference> references = {
      {"F1",
       [](double y) { return F1(y); },
       -1.,
       {0.9241962407465938, 0.9942369006682067, 0.9949513940326992,
        0.9999831653232589, 0.9999997981113046, 1.0, 1.0, 0.9999997985549716,
        0.9999800532305088, 0.9971443200487361, 0.996751837094155,
        0.8239592165010823}},
      {"F2",
       [](double y) { return F2(y); },
       1.,
       {0.827974938310625, 0.9862265744430377, 0.9879278716446248,
        0.9999595972713762, 0.9999995154672023, 1.0, 1.0, 0.9999995165320028,
        0.9999521284489288, 0.9931606198904144, 0.9922228461569207,
        0.6298852964092939}},
      {"F3",
       [](double y) { return F3(y); },
       -1.,
       {0.5792066831171667, 0.8915544751965772, 0.8987721726662383,
        0.9943997769995495, 0.9993883508152195, 1.0, 1.0000000055555556,
        1.0006105736289972, 1.0060576279731779, 1.06964698128635,
        1.0740445588056542, 1.2905409175450036}},
      {"F4",
       [](double y) { return F4(y); },
       -1.,
       {1.13118997532425, 1.0558463559511846, 1.0526589268525757,
        1.0033331983174847, 1.0003666664889557, 1.0, 0.9999999966666667,
        0.9996333335105562, 0.9963335083849073, 0.9536427233061677,
        0.9503762040672555, 0.5440101958747294}},
      {"fth2",
       [](double y) { return fth2(y); },
       1.,
       {0.7172025061689375, 0.5618237622802584, 0.5578832507219182,
        0.5033500668328451, 0.5003668684220911, 0.5, 0.4999999966666667,
        0.49963353491129103, 0.4963534115114294, 0.4564236477154845,
        0.4535336826613281, 0.18398470618790586}},
      {"fth3",
       [](double y) { return fth3(y); },
       1.,
       {0.4212638684335556, -1.1332057626326815, -1.1921012265349227,
        -2.1771401860250164, -2.241939078864675, -2.25, -2.250000073333333,
        -2.258072416134811, -2.331243382484703, -3.37375479016724,
        -3.4617738961288436, -44.99988734301677}},
      {"D1F1",
       [](double y) { return D1F1(y); },
       1.,
       {0.4139874691553125, 0.07422825937708162, 0.06869944383318632,
        0.0033838717113390477, 0.00036727237726609383, 0.,
        -3.333333263075098e-09, -0.0003660623758020294, -0.0036068692834831614,
        -0.03815929538821791, -0.04032663741469524, -0.09331634020878428}},
      {"D1F2",
       [](double y) { return D1F2(y); },
       -1.,
       {0.8861794571334998, 0.1766542327569488, 0.1636674580519394,
        0.008121092888569397, 0.000881453446131998, 0., -7.999999831380235e-09,
        -0.0008785494440405151, -0.008656234678469243, -0.09120153001263537,
        -0.09632626801125706, -0.16938720813580566}},
      {"D1F3",
       [](double y) { return D1F3(y); },
       1.,
       {1.1947112207811112, 0.7274530630794318, 0.7161135713569091,
        0.5645114224448397, 0.5565341404141235, 0.5555555555555556,
        0.5555555466666667, 0.5545785840303906, 0.5458580307282771,
        0.44333988943218866, 0.436193538084312, -0.024379304133673067}},
      {"D1F4",
       [](double y) { return D1F4(y); },
       1.,
       {-0.05444678182016672, -0.3177066228443285, -0.3197490326810474,
        -0.33329265872876135, -0.33333284844484834, -0.3333333333333333,
        -0.3333333333333333, -0.3333328502195176, -0.3332858092905393,
        -0.32705880628046186, -0.3262387427140996, -0.134678561853851}},
      {"D1F5",
       [](double y) { return D1F5(y); },
       1.,
       {0.6881002467575001, 0.13281991858208494, 0.12301761231700305,
        0.006090863611629198, 0.0006610901417989885, 0., -5.999999873535176e-09,
        -0.0006589121399166399, -0.006492231509138677, -0.06848511458196595,
        -0.07234561714492388, -0.1387930138465148}},
      {"D1f",
       [](double y) { return D1f(y); },
       1.,
       {0.6881002467575001, 0.13281991858208494, 0.12301761231700305,
        0.006090863611629198, 0.0006610901417989885, 0., -5.999999873535176e-09,
        -0.0006589121399166399, -0.006492231509138677, -0.06848511458196595,
        -0.07234561714492388, -0.1387930138465148}},
      {"D1g",
       [](double y) { return D1g(y); },
       -1.,
       {2.950480197406, 3.079211951475079, 3.076143051531757, 3.005939048508169,
        3.000659272743801, 3.0, 2.999999994, 2.9993392752536887,
        2.9933286424939562, 2.906528934924821, 2.8992917462073953,
        1.7167241916920912}},
      {"D1f1",
       [](double y) { return D1f1(y); },
       -1.,
       {1.1895258129887143, 1.1940313210234836, 1.191546837601866,
        1.1462682003794002, 1.1432340777962373, 1.1428571428571428,
        1.1428571394285714, 1.1424797930598298, 1.1390654550346997,
        1.0923780646145143, 1.088644958609167, 0.5746798746370739}},
      {"D1f2",
       [](double y) { return D1f2(y); },
       -1.,
       {1.1826119359321852, 1.2219227725542599, 1.2203693435358192,
        1.187829251508191, 1.1854782491305211, 1.1851851851851851,
        1.1851851825185185, 1.184891583461049, 1.182225456488687,
        1.1444028863592655, 1.1412906918490122, 0.6576500983702314}},
      {"D1f3",
       [](double y) { return D1f3(y); },
       -1.,
       {-0.20464851601088874, 0.3220781291326932, 0.33130439940025885,
        0.43901691489393985, 0.44385664730275026, 0.4444444444444444,
        0.44444444977777764, 0.44502998291779877, 0.450199310311527,
        0.5029642741637216, 0.5060677647369948, 0.4289400992359646}},
      {"D1f4",
       [](double y) { return D1f4(y); },
       -1.,
       {-0.5940947680809522, 0.037088208052897746, 0.04846333799900271,
        0.18350948187536315, 0.1897205897319604, 0.19047619047619047,
        0.19047619733333318, 0.1912291637899369, 0.19788898137835115,
        0.26767127750595804, 0.2719297666080018, 0.2806241614644452}},
      {"D2F1",
       [](double y) { return D2F1(y); },
       -1.,
       {-1.7648434402615834, -0.5616423392752913, -0.5442237146993095,
        -0.3434953557085247, -0.334435271998579, -0.3333333333333333,
        -0.33333332333333354, -0.3322352666745715, -0.3225243033863235,
        -0.21994755745967198, -0.21355258076931227, 0.017318039521239184}},
      {"D2F2",
       [](double y) { return D2F2(y); },
       1.,
       {-3.204231832123669, -1.3174345357875439, -1.280083873228745,
        -0.8243285871414265, -0.8026439449480149, -0.8, -0.7999999760000005,
        -0.7973639373423005, -0.7739903344334131, -0.5205952666761281,
        -0.5044258615096202, 0.05882539564525846}}};

   for (const auto& r : references) {
      BOOST_REQUIRE_EQUAL(r.values.size(), x.size());
      for (std::size_t i = 0; i < x.size(); i++) {
         BOOST_TEST_MESSAGE(r.name << "(" << x[i] << ")");
         BOOST_CHECK_SMALL(r.function(x[i]) - r.values[i], 1e-10);
         BOOST_CHECK_SMALL(r.function(-x[i]) - r.parity * r.values[i], 1e-10);
      }
   }
}

/**
 * First derivatives of f5-f8 for arguments close to each other, to 1 and to
 * -1 (HSSUSY scale variation with M1, M2 and mu nearly degenerate, bug
 * 370).  Reference values as in test_one_argument_close_to_one.
 */
BOOST_AUTO_TEST_CASE(test_two_argument_derivatives_close_to_poles)
{
   using namespace threshold_loop_functions;

   struct Reference {
      double x, y, D10f5, D01f5, D10f6, D01f6, D10f7, D01f7, D10f8, D01f8;
   };

   const std::vector<Reference> references = {
      {1.0, 1.0, 0.375, 0.375, 0.5714285714285714, 0.5714285714285714, -1.0,
       -1.0, 0., 0.},
      {1.0, 1.0011, 0.37502743954275863, 0.375054818671011, 0.571365697024429,
       0.5713028053834125, -0.9993403628289341, -0.9986810883157993,
       -0.00010990930701150898, -0.00021972797801467282},
      {1.0, 1.00000001, 0.37500000025, 0.3750000005, 0.5714285708571428,
       0.5714285702857143, -0.9999999940000001, -0.9999999880000001,
       -9.99999986422529e-10, -1.9999999653450587e-09},
      {1.0011, 1.0025, 0.375116732405147, 0.37515122990438843,
       0.5711597810882989, 0.5710796379444649, -0.9971846083769166,
       -0.9963476263761472, -0.00046884837352955186, -0.0006080943725186071},
      {1.003, 1.006, 0.37529507249027455, 0.3753673923575794,
       0.5707414556946835, 0.5705692670297247, -0.9928296099405881,
       -0.9910457303474376, -0.0011926049870556227, -0.0014885814768337345},
      {0.99, 1.02, 0.3749850628470874, 0.37570573021283216, 0.5714243213549974,
       0.5697018441315993, -1.000089746708283, -0.9822670672185381,
       2.2416202967387238e-05, -0.0029334736274597623},
      {1.03, 1.06, 0.3775268410368093, 0.3780258957605729, 0.5644423477714583,
       0.5626616431746408, -0.9308817061057335, -0.9144243361379026,
       -0.011286623495117845, -0.013907033249435688},
      {1.0, -1.0, 0.125, -0.125, 0.2857142857142857, -0.2857142857142857, -1.0,
       1.0, 0.5, 0.5},
      {1.0, -1.0011, 0.12486250003325668, -0.1252748185001175,
       0.2854000864475439, -0.28602820865665324, -0.9989006048667537,
       0.9999989125956326, 0.49999984888302684, 0.4994502722498433},
      {-0.99, 1.02, -0.11998535027628653, 0.1311896904712107,
       -0.27711345311935043, 0.29414518693258324, 0.9799113696251608,
       -1.009498784758397, 0.5049227008679956, 0.49002857473683165},
      {0.5, 1.0, 0.29007305868392186, 0.3447546990667578, 0.6030778377547679,
       0.5930867883581161, -1.9009603948120002, -1.3935699259727499,
       0.1865761913950937, 0.07580375925340625},
      {0.5, 1.0011, 0.29019324009209346, 0.3448875209523587, 0.6030558010275914,
       0.5929913919660038, -1.899844686456392, -1.3918395761431572,
       0.1863326611952202, 0.07547059708304049},
      {0.5, -1.0011, -0.027807690268654293, -0.18419615315242027,
       0.042960698665801246, -0.44222740202273325, -0.5231864128098431,
       1.6220225889397708, 0.7927567695640773, 0.45220336771840647},
      {2.0, 2.0, 0.3243371558841953, 0.3243371558841953, 0.3981628359922143,
       0.3981628359922143, -0.19244260487193754, -0.19244260487193754,
       -0.08601253084468752, -0.08601253084468752},
      {2.0, 2.0011, 0.32430487250735135, 0.32427258970328793,
       0.39811041737704206, 0.39805800629452615, -0.19233394158048345,
       -0.19222532643537926, -0.0860110910328951, -0.08600964542511273},
      {2.0, -2.0, 0.16545407252452343, -0.16545407252452343,
       0.24823143562164285, -0.24823143562164285, -0.4139874691553125,
       0.4139874691553125, 0.2172025061689375, 0.2172025061689375},
      {2.0, 4.1, 0.27024497898526084, 0.22507965964858292, 0.3207283927708181,
       0.2612134282836555, -0.08313891751363987, -0.027856720796924965,
       -0.0750086188601996, -0.061992298920227756},
      {0.01, 1.0, 0.001493643729238913, 0.2525197330089419, 0.4370128886701169,
       0.5728287193832627, -3.047141070856907, -1.9896431716113032,
       0.7348188322966553, 0.24502589207097175},
      {0.0, 0.5, -0.15524530093324218, 0.02041754318256252, 0.30737250264383037,
       0.4964628712432857, -3.39356992597275, -3.3118997532425,
       1.0758037592534062, 0.6618162900980937},
      {1000.0, 1.0011, 0.0014925595066597821, 0.008628355284084222,
       0.0017053729918016056, 0.01000408205986467, 2.8651106670183676e-06,
       -0.0010017321463789174, -1.550631410464776e-05, -0.0009824924937942234}};

   const double eps = 1e-8;

   for (const auto& r : references) {
      BOOST_TEST_MESSAGE("x = " << r.x << ", y = " << r.y);
      // The derivatives of f5, f6 and f7 are odd and those of f8 are even
      // under (x,y) -> (-x,-y)
      for (const double s : {1., -1.}) {
         const double x = s * r.x;
         const double y = s * r.y;
         BOOST_CHECK_SMALL(D10f5(x, y) - s * r.D10f5, eps);
         BOOST_CHECK_SMALL(D01f5(x, y) - s * r.D01f5, eps);
         BOOST_CHECK_SMALL(D10f6(x, y) - s * r.D10f6, eps);
         BOOST_CHECK_SMALL(D01f6(x, y) - s * r.D01f6, eps);
         BOOST_CHECK_SMALL(D10f7(x, y) - s * r.D10f7, eps);
         BOOST_CHECK_SMALL(D01f7(x, y) - s * r.D01f7, eps);
         BOOST_CHECK_SMALL(D10f8(x, y) - r.D10f8, eps);
         BOOST_CHECK_SMALL(D01f8(x, y) - r.D01f8, eps);
      }
   }
}

namespace {

   std::complex<double> complex_sqrt(double x) {
      return std::sqrt(std::complex<double>(x, 0));
   }

/// \f$phi_{xyz}(x,y,z)\f$ function (Author: Emanuele Bagnaschi)
double phixyz(double x, double y, double z)
{
   const double u = x/z, v = y/z, m = x/y;
   double fac = 0., my_x = 0., my_y = 0., my_z = 0.;
   const double devu = std::fabs(u-1), devv = std::fabs(v-1), devm = std::fabs(m-1);
   const double eps = 0.0000001;
   const double PI = M_PI;

   if (std::abs(sqr(1 - u - v) - 4*u*v) <= std::numeric_limits<double>::epsilon()) {
      return 0.0;
   }

   // The defintion that we implement is valid when x/z < 1 and y/z < 1.
   // We have to reshuffle the arguments to obtain the other branches
   // u > 1 && v < 1 --> x > z && z > y -> y < z < x -> we want x as
   // the third argument x * phi(x,y,z) = z*phi(z,y,x) -> phi(z,y,x) =
   // x/z*phi(x,y,z)

   if (devu >= eps && devv >= eps && devm >= eps) {
      if (u > 1 && v < 1) {
         fac = z/x;
         my_x = z;
         my_y = y;
         my_z = x;
      }
      // u > 1 && v > 1 --> x > z && y > z -> z < y/x -> we want
      // max(x,y) as the third argument
      else if (u > 1 && v > 1) {
         // x as a third argument
         if (x > y) {
            fac = z/x;
            my_x = z;
            my_y = y;
            my_z = x;
         }
         // y as a third argument
         else {
            fac = z/y;
            my_x = z;
            my_y = x;
            my_z = y;
         }
      }
      // u < 1 && v > 1 --> x < z < y --> we want y as the third
      // argument
      else if (u < 1 && v > 1) {
         fac = z/y;
         my_x = z;
         my_y = x;
         my_z = y;
      }
      else if (u < 1 && v < 1) {
         fac = 1.;
         my_x = x;
         my_y = y;
         my_z = z;
      }
      else {
         ERROR("unhandled case in phixyz function!");
      }

      const auto u = my_x/my_z;
      const auto v = my_y/my_z;
      const auto lambda_c = complex_sqrt(sqr(1-u-v)-4*u*v);
      const auto xminus_c = 0.5*(1-(u-v)-lambda_c);
      const auto xplus_c  = 0.5*(1+(u-v)-lambda_c);

      return std::real(fac * 1. / lambda_c *
                       (2. * std::log(xplus_c) * std::log(xminus_c) -
                        std::log(u) * std::log(v) -
                        2. * (Li2(xplus_c) + Li2(xminus_c)) +
                        sqr(PI) / 3.));
   }

   // u and v is equal to one -> all arguments are the same
   if (devu < eps && devv < eps)
      return 2.343907238689459; // from Mathematica

   // u = 1
   if (devu < eps) {
      // if v > 1 then y> z (= x) we have again to reshuffle the
      // argument: here we have phi(z,y,z) with z < y and we want
      // phi(z,z,y)
      if (v > 1) {
         fac = z/y;
         my_x = z;
         // my_y = x; // should be equal to
         my_z = y;

         return std::real(
             fac * 1. / complex_sqrt(1. - 4. * my_x / my_z) *
             (sqr(PI) / 3. +
              2. * sqr(std::log(0.5 -
                                0.5 * complex_sqrt(1. - 4. * my_x / my_z))) -
              sqr(std::log(my_x / my_z)) -
              4. * Li2(0.5 *
                         (1. - complex_sqrt(sqr(1 - 2. * my_x / my_z) -
                                            4. * sqr(my_x) / (sqr(my_z)))))));
      }
      // phi(z,y,z) with z > y, just need to reshufle to phi(y,z,z),
      // i.e. do nothing since they are the same
      else {
        fac = 1.;
        my_x = y;
        // my_y = x;
        my_z = z; // should be equal to my_y

        return std::real(
            fac * 1. /
            (3. * complex_sqrt(my_x * (my_x - 4 * my_z) / (sqr(my_z)))) *
            (sqr(PI) +
             6. * std::log((my_x -
                            my_z * complex_sqrt(my_x * (my_x - 4. * my_z) /
                                                sqr(my_z))) /
                           (2. * my_z)) *
                 std::log(1. - my_x / (2. * my_z) -
                          0.5 * complex_sqrt((sqr(my_x) - 4. * my_x * my_z) /
                                             sqr(my_z))) -
             6. * Li2(0.5 * (2. - complex_sqrt(sqr(my_x) / sqr(my_z) -
                                                 4. * my_x / my_z) -
                               my_x / my_z)) -
             6. * Li2(0.5 * (-complex_sqrt(sqr(my_x) / sqr(my_z) -
                                             4. * my_x / my_z) +
                               my_x / my_z))));
      }
   }

   // v = 1
   if (devv < eps) {
      // if u > 1 we have again to reshuffle the arguments: here we
      // start with phi(x,z,z) with z < x and we want phi(z,z,x)
      if (u > 1) {
         fac = z/x;
         my_x = z;
         // my_y = y;
         my_z = x;

         return std::real(
             fac * 1. / complex_sqrt(1. - 4. * my_x / my_z) *
             (sqr(PI) / 3. +
              2. * sqr(std::log(0.5 -
                                0.5 * complex_sqrt(1. - 4. * my_x / my_z))) -
              sqr(std::log(my_x / my_z)) -
              4. * Li2(0.5 *
                         (1. - complex_sqrt(sqr(1 - 2. * my_x / my_z) -
                                            4. * sqr(my_x) / (sqr(my_z)))))));
      }
      // phi(x,z,z) with z > x, ok as it is
      else {
        fac = 1.;
        my_x = x;
        // my_y = y;
        my_z = z; // should be equal to y

        return std::real(
            fac * 1. /
            (3. * complex_sqrt(my_x * (my_x - 4 * my_z) / (sqr(my_z)))) *
            (sqr(PI) +
             6. * std::log((my_x -
                            my_z * complex_sqrt(my_x * (my_x - 4. * my_z) /
                                                sqr(my_z))) /
                           (2. * my_z)) *
                 std::log(1. - my_x / (2. * my_z) -
                          0.5 * complex_sqrt((sqr(my_x) - 4. * my_x * my_z) /
                                             sqr(my_z))) -
             6. * Li2(0.5 * (2. - complex_sqrt(sqr(my_x) / sqr(my_z) -
                                                 4. * my_x / my_z) -
                               my_x / my_z)) -
             6. * Li2(0.5 * (-complex_sqrt(sqr(my_x) / sqr(my_z) -
                                             4. * my_x / my_z) +
                               my_x / my_z))));
      }
   }

   if (devm < eps) {
      // if (v = ) u > 1, we are in the case phi(x,x,z) with x > z. We
      // have to reshufle to phi(z,x,x)
      if (u > 1) {
         fac = z/x;
         my_x = z;
         // my_y = y;
         my_z = x;

         return std::real(
             fac * 1. /
             (3. * complex_sqrt(my_x * (my_x - 4 * my_z) / (sqr(my_z)))) *
             (sqr(PI) +
              6. * std::log((my_x -
                             my_z * complex_sqrt(my_x * (my_x - 4. * my_z) /
                                                 sqr(my_z))) /
                            (2. * my_z)) *
                  std::log(1. - my_x / (2. * my_z) -
                           0.5 * complex_sqrt((sqr(my_x) - 4. * my_x * my_z) /
                                              sqr(my_z))) -
              6. * Li2(0.5 * (2. - complex_sqrt(sqr(my_x) / sqr(my_z) -
                                                  4. * my_x / my_z) -
                                my_x / my_z)) -
              6. * Li2(0.5 * (-complex_sqrt(sqr(my_x) / sqr(my_z) -
                                              4. * my_x / my_z) +
                                my_x / my_z))));
      }
      // if (v = u) < 1 we can directly use phi(x,x,z)
      else {
        fac = 1.;
        my_x = x;
        // my_y = y;
        my_z = z;

        return std::real(
            fac * 1. / complex_sqrt(1. - 4. * my_x / my_z) *
            (sqr(PI) / 3. +
             2. * sqr(std::log(0.5 -
                               0.5 * complex_sqrt(1. - 4. * my_x / my_z))) -
             sqr(std::log(my_x / my_z)) -
             4. * Li2(0.5 *
                        (1. - complex_sqrt(sqr(1 - 2. * my_x / my_z) -
                                           4. * sqr(my_x) / (sqr(my_z)))))));
      }
   }

   FATAL("unhandled case in phixyz function!");

   return std::numeric_limits<double>::quiet_NaN();
}
} // anonymous namespace

struct XYZ {
   double x{}, y{}, z{};
};

// The formulas of meta/THDM/Thresholds_1L_full.m assume the signs of
// Phys. Rev. D 84 (2011) 034030, Eqs. (B16)-(B17), which are opposite
// to the ones of arxiv:0901.2065v1, Eq. (130)
BOOST_AUTO_TEST_CASE(test_DB0_W_signs)
{
   using namespace flexiblesusy::threshold_loop_functions;

   const double eps = 1e-12;

   // DB0(m1,m2) = - int_0^1 dx x(1-x)/(x m1^2 + (1-x) m2^2)
   BOOST_CHECK_CLOSE_FRACTION(DB0(1., 1.), -1. / 6., eps);
   BOOST_CHECK_CLOSE_FRACTION(DB0(1., 2.), -0.072400835389645834, eps);
   BOOST_CHECK_CLOSE_FRACTION(DB0(2., 1.), -0.072400835389645834, eps);
   BOOST_CHECK_CLOSE_FRACTION(DB0(1., 3.), -0.039501911726511769, eps);
   BOOST_CHECK_CLOSE_FRACTION(DB0(500., 2000.), -9.8534613859749334e-8, eps);

   // the logarithm of the scale enters with +2 log(Q^2)
   BOOST_CHECK_CLOSE_FRACTION(W(1., 1., 2.), 2.1059220555731146, eps);
   BOOST_CHECK_CLOSE_FRACTION(W(1., 2., 3.), 1.9736558377896054, eps);
   BOOST_CHECK_CLOSE_FRACTION(W(2., 1., 3.), 1.9736558377896054, eps);
   BOOST_CHECK_CLOSE_FRACTION(W(500., 2000., 1000.), -1.9798114363462881, eps);
}

BOOST_AUTO_TEST_CASE(test_separate_masses)
{
   using flexiblesusy::threshold_loop_functions::separate_masses;

   const double d = 0.05;
   const std::array<double, 3> distinct{5., 4., 6.};

   // masses that are not close to each other are not changed
   BOOST_CHECK(separate_masses(distinct, d) == distinct);

   const std::vector<std::array<double, 3>> close{
      {4., 4., 4.},    {4., 4.02, 9.},  {9., 4., 4.},
      {4.1, 4., 4.05}, {4., 4.21, 4.2}, {4.2, 4.0, 4.19}};

   for (const auto& m : close) {
      const auto r = separate_masses(m, d);
      for (int i = 0; i < 3; i++) {
         for (int j = 0; j < 3; j++) {
            if (i == j) {
               continue;
            }
            BOOST_CHECK_GE(std::abs(std::log(r[i] / r[j])), d * (1 - 1e-10));
            if (m[i] < m[j]) {
               BOOST_CHECK_LT(r[i], r[j]);
            }
         }
      }
      BOOST_CHECK_CLOSE_FRACTION(r[0] * r[1] * r[2], m[0] * m[1] * m[2], 1e-14);
   }
}

BOOST_AUTO_TEST_CASE(test_phixyz)
{
   using namespace flexiblesusy::threshold_loop_functions;

   const XYZ xyz[] = {
      {1, 2, 3},
      {2, 3, 1},
      {3, 1, 2},
      {2, 1, 3},
      {1, 3, 2},
      {3, 2, 1},

      {1, 1, 2},
      {1, 2, 1},
      {2, 1, 1},

      {1, 1, 10},
      {1, 10, 1},
      {10, 1, 1},

      {1, 10, 20},
      {10, 20, 1},
      {20, 1, 10},

      {1, 2, 2},
      {2, 2, 1},
      {2, 1, 2},

      {862.132647151542, 862.132267190459, 684.729637476883},

      // lambda = 0
      {1, 0, 1},
      {4, 1, 1},

      // lambda ~ 0
      // {4, 1 + 1e-5, 1},
      // {200.220790830763, 599.56612604427, 106.834963457636},

      {1, 1, 1}
   };

   for (const auto s: xyz) {
      const auto x = s.x, y = s.y, z = s.z;

      BOOST_TEST_MESSAGE("x = " << x << ", y = " << y << ", z = " << z);

      const double prec = 1e-15;

      // test identities
      BOOST_CHECK_CLOSE_FRACTION(phixyz(x,y,z)  , phixyz(y,x,z) , prec);
      BOOST_CHECK_CLOSE_FRACTION(phi_xyz(x,y,z) , phi_xyz(y,x,z), prec);

      // test identities
      BOOST_CHECK_CLOSE_FRACTION(x*phixyz(x,y,z) , z*phixyz(z,y,x) , prec);
      BOOST_CHECK_CLOSE_FRACTION(x*phi_xyz(x,y,z), z*phi_xyz(z,y,x), prec);

      // compare implementations
      BOOST_CHECK_CLOSE_FRACTION(phixyz(x,y,z), phi_xyz(x,y,z), prec);
   }
}

#ifdef ENABLE_RANDOM

template <class T>
std::vector<XYZ> generate_random_triples(
   unsigned n, T start, T stop)
{
   const auto x = generate_random_data<T>(n, start, stop);
   const auto y = generate_random_data<T>(n, start, stop);
   const auto z = generate_random_data<T>(n, start, stop);

   std::vector<XYZ> v(5*n);

   for (unsigned i = 0; i < n; i++) {
      v[i] = {x[i], y[i], z[i]};
   }

   for (unsigned i = 0; i < n; i++) {
      v[n + i] = {x[i], x[i], y[i]};
   }

   for (unsigned i = 0; i < n; i++) {
      v[2*n + i] = {x[i], y[i], x[i]};
   }

   for (unsigned i = 0; i < n; i++) {
      v[3*n + i] = {y[i], x[i], x[i]};
   }

   for (unsigned i = 0; i < n; i++) {
      v[4*n + i] = {x[i], x[i], x[i]};
   }

   return v;
}

BOOST_AUTO_TEST_CASE(test_phi_random)
{
   const unsigned N = 10000;
   const auto triples = generate_random_triples(N, 1.0, 1000.0);

   auto phi_fs = [](const XYZ& t) {
      return flexiblesusy::threshold_loop_functions::phi_xyz(t.x, t.y, t.z);
   };

   auto phi_eb = [](const XYZ& t) {
      return phixyz(t.x, t.y, t.z);
   };

   // low testing precision since phi_xyz becomes unstable when lambda ~ 0
   const double prec = 1e-7;

   for (const auto t: triples) {
      BOOST_CHECK_CLOSE_FRACTION(phi_fs(t), phi_eb(t), prec);
   }
}

BOOST_AUTO_TEST_CASE(bench_phi)
{
   const unsigned N = 10000;
   const auto triples = generate_random_triples(N, 1.0, 1000.0);

   auto phi_fs = [](const XYZ& t) {
      return flexiblesusy::threshold_loop_functions::phi_xyz(t.x, t.y, t.z);
   };

   auto phi_eb = [](const XYZ& t) {
      return phixyz(t.x, t.y, t.z);
   };

   const auto time_phi_fs_in_s = time_in_seconds(phi_fs, triples)/N;
   const auto time_phi_eb_in_s = time_in_seconds(phi_eb, triples)/N;

   BOOST_TEST_MESSAGE("average run-time for phi_xyz [FS]: " << time_phi_fs_in_s << " s");
   BOOST_TEST_MESSAGE("average run-time for phi_xyz [EB]: " << time_phi_eb_in_s << " s");
}

#endif
