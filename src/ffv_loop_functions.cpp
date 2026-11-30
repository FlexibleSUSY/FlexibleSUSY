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

#include "ffv_loop_functions.hpp"
#include "divided_difference.hpp"
#include "numerics2.hpp"
#include "wrappers.hpp"
#include <array>
#include <cmath>
#include <cstddef>

namespace flexiblesusy {
namespace ffv_loop_functions {
namespace one_loop {

/**
* @defgroup LoopFunctions 1-loop functions
* @brief The 1-loop functions necessary for the Fe_I -> Fe_J gamma 1-loop calculations.
*
* These are FA(), FB() as specified in arXiv:0808.1819
*/

namespace
{

/**
 * Taylor series around r = 1 of the functions below whose closed forms
 * have numerators ~ (1 - r)^n and lose digits for r -> 1 (relative
 * error 1e-16/(1 - r)^n); generated with sympy, see
 * flexiblesusy-tools/loopfunctions/ffv_series.py (relative error of the
 * truncated series below 1e-18 for |r - 1| <= 0.2)
 */
// FA: series to y^24, max rel. error 1.6e-22 for |y| <= 0.2
constexpr std::array<double, 25> fa_series = {1.5,
                                              -0.29999999999999999,
                                              0.10000000000000001,
                                              -0.042857142857142858,
                                              0.021428571428571429,
                                              -0.011904761904761904,
                                              0.0071428571428571426,
                                              -0.0045454545454545452,
                                              0.0030303030303030303,
                                              -0.0020979020979020979,
                                              0.0014985014985014985,
                                              -0.0010989010989010989,
                                              0.00082417582417582418,
                                              -0.00063025210084033617,
                                              0.00049019607843137254,
                                              -0.00038699690402476783,
                                              0.00030959752321981426,
                                              -0.0002506265664160401,
                                              0.00020505809979494191,
                                              -0.00016939582156973461,
                                              0.0001411631846414455,
                                              -0.00011857707509881423,
                                              0.00010033444816053512,
                                              -8.547008547008547e-05,
                                              7.326007326007326e-05};
// FD: series to y^24, max rel. error 3.4e-19 for |y| <= 0.2
constexpr std::array<double, 25> fd_series = {-4.5,
                                              3.2999999999999998,
                                              -2.6000000000000001,
                                              2.1428571428571428,
                                              -1.8214285714285714,
                                              1.5833333333333333,
                                              -1.3999999999999999,
                                              1.2545454545454546,
                                              -1.1363636363636365,
                                              1.0384615384615385,
                                              -0.95604395604395609,
                                              0.88571428571428568,
                                              -0.82499999999999996,
                                              0.7720588235294118,
                                              -0.72549019607843135,
                                              0.68421052631578949,
                                              -0.64736842105263159,
                                              0.61428571428571432,
                                              -0.58441558441558439,
                                              0.55731225296442688,
                                              -0.53260869565217395,
                                              0.51000000000000001,
                                              -0.48923076923076925,
                                              0.47008547008547008,
                                              -0.45238095238095238};
// FH: series to y^24, max rel. error 1.3e-21 for |y| <= 0.2
constexpr std::array<double, 25> fh_series = {27,
                                              -6.9000000000000004,
                                              2.7999999999999998,
                                              -1.4142857142857144,
                                              0.81428571428571428,
                                              -0.51190476190476186,
                                              0.34285714285714286,
                                              -0.24090909090909091,
                                              0.17575757575757575,
                                              -0.13216783216783218,
                                              0.1018981018981019,
                                              -0.080219780219780226,
                                              0.064285714285714279,
                                              -0.052310924369747901,
                                              0.043137254901960784,
                                              -0.035990712074303405,
                                              0.030340557275541795,
                                              -0.02581453634085213,
                                              0.022146274777853726,
                                              -0.01914172783738001,
                                              0.016657255787690572,
                                              -0.01458498023715415,
                                              0.012842809364548496,
                                              -0.011367521367521368,
                                              0.010109890109890111};
// FI: series to y^24, max rel. error 1.1e-20 for |y| <= 0.2
constexpr std::array<double, 25> fi_series = {0.5,
                                              -0.16666666666666666,
                                              0.083333333333333329,
                                              -0.050000000000000003,
                                              0.033333333333333333,
                                              -0.023809523809523808,
                                              0.017857142857142856,
                                              -0.013888888888888888,
                                              0.011111111111111112,
                                              -0.0090909090909090905,
                                              0.007575757575757576,
                                              -0.00641025641025641,
                                              0.0054945054945054949,
                                              -0.0047619047619047623,
                                              0.0041666666666666666,
                                              -0.0036764705882352941,
                                              0.0032679738562091504,
                                              -0.0029239766081871343,
                                              0.002631578947368421,
                                              -0.0023809523809523812,
                                              0.0021645021645021645,
                                              -0.001976284584980237,
                                              0.0018115942028985507,
                                              -0.0016666666666666668,
                                              0.0015384615384615385};
// FJ: series to y^24, max rel. error 5.7e-22 for |y| <= 0.2
constexpr std::array<double, 25> fj_series = {5,
                                              -1.1000000000000001,
                                              0.40000000000000002,
                                              -0.18571428571428572,
                                              0.10000000000000001,
                                              -0.059523809523809521,
                                              0.038095238095238099,
                                              -0.025757575757575757,
                                              0.018181818181818181,
                                              -0.013286713286713287,
                                              0.00999000999000999,
                                              -0.0076923076923076927,
                                              0.0060439560439560442,
                                              -0.0048319327731092439,
                                              0.0039215686274509803,
                                              -0.0032249742002063981,
                                              0.0026831785345717233,
                                              -0.002255639097744361,
                                              0.0019138755980861245,
                                              -0.0016374929418407679,
                                              0.001411631846414455,
                                              -0.001225296442687747,
                                              0.0010702341137123746,
                                              -0.00094017094017094017,
                                              0.00083028083028083028};
// FK: series to y^24, max rel. error 1.2e-21 for |y| <= 0.2
constexpr std::array<double, 25> fk_series = {
   0.66666666666666663,     -0.16666666666666666,   0.066666666666666666,
   -0.033333333333333333,   0.019047619047619049,   -0.011904761904761904,
   0.0079365079365079361,   -0.0055555555555555558, 0.0040404040404040404,
   -0.0030303030303030303,  0.002331002331002331,   -0.0018315018315018315,
   0.0014652014652014652,   -0.0011904761904761906, 0.00098039215686274508,
   -0.00081699346405228761, 0.00068799449604403163, -0.00058479532163742691,
   0.00050125313283208019,  -0.0004329004329004329, 0.00037643515904385469,
   -0.00032938076416337287, 0.00028985507246376811, -0.00025641025641025641,
   0.00022792022792022791};
// FL: series to y^24, max rel. error 1.7e-19 for |y| <= 0.2
constexpr std::array<double, 25> fl_series = {10.5,
                                              -6.2999999999999998,
                                              4.4000000000000004,
                                              -3.342857142857143,
                                              2.6785714285714284,
                                              -2.2261904761904763,
                                              1.8999999999999999,
                                              -1.6545454545454545,
                                              1.4636363636363636,
                                              -1.3111888111888113,
                                              1.1868131868131868,
                                              -1.0835164835164834,
                                              0.99642857142857144,
                                              -0.92205882352941182,
                                              0.85784313725490191,
                                              -0.80185758513931893,
                                              0.75263157894736843,
                                              -0.70902255639097744,
                                              0.67012987012987013,
                                              -0.63523433088650483,
                                              0.60375494071146241,
                                              -0.57521739130434779,
                                              0.54923076923076919,
                                              -0.52547008547008545,
                                              0.50366300366300365};
// FM: series to y^24, max rel. error 2.1e-20 for |y| <= 0.2
constexpr std::array<double, 25> fm_series = {1.5,
                                              -0.69999999999999996,
                                              0.40000000000000002,
                                              -0.25714285714285712,
                                              0.17857142857142858,
                                              -0.13095238095238096,
                                              0.10000000000000001,
                                              -0.078787878787878782,
                                              0.06363636363636363,
                                              -0.052447552447552448,
                                              0.043956043956043959,
                                              -0.037362637362637362,
                                              0.03214285714285714,
                                              -0.027941176470588237,
                                              0.024509803921568627,
                                              -0.021671826625386997,
                                              0.019298245614035089,
                                              -0.017293233082706767,
                                              0.015584415584415584,
                                              -0.014116318464144552,
                                              0.012845849802371542,
                                              -0.011739130434782608,
                                              0.010769230769230769,
                                              -0.0099145299145299154,
                                              0.0091575091575091579};

/// maximal |r - 1| for which the series are used
constexpr double series_range = 0.2;

template <std::size_t N>
double taylor_series(const std::array<double, N>& c, double y) noexcept
{
   double res = 0.;
   for (std::size_t i = N; i > 0; --i) {
      res = res * y + c[i - 1];
   }
   return res;
}

} // anonymous namespace

// function from eq. 15 of hep-ph/9510309
double FA(double r)
{
   if (std::abs(r - 1.0) < series_range) {
      return taylor_series(fa_series, r - 1.0);
   }

   if (is_zero(1.0 - r)) {
      return 1.5;
   } else if (is_zero(r)) {
      return 2.0;
   } else {
      return (2.0 - 9.0 * r + 18.0 * r * r - 11.0 * r * r * r +
              6.0 * r * r * r * std::log(r)) /
             Power4(1.0 - r);
   }
}

// function from eq. 16 of hep-ph/9510309
double FB(double r)
{
   const double y = r - 1.0;
   if (is_zero(r)) {
      return 2.0;
   } else if (std::abs(y) < 0.23) {
      // error around x=1 is <= 10^-12 on an intel i7
      return (1.0000000000000000000 -
              0.4000000000000000000  * y +
              0.2000000000000000000  * y * y -
              0.11428571428571428571 * y * y * y +
              0.07142857142857142857 * y * y * y * y -
              0.04761904761904761905 * y * y * y * y * y +
              0.03333333333333333333 * y * y * y * y * y * y -
              0.02424242424242424242 * y * y * y * y * y * y * y +
              0.0181818181818181818  * y * y * y * y * y * y * y * y -
              0.01398601398601398601 * y * y * y * y * y * y * y * y * y +
              0.01098901098901098901 * y * y * y * y * y * y * y * y * y * y -
              0.0087912087912087912  * y * y * y * y * y * y * y * y * y * y * y +
              0.00714285714285714286 * y * y * y * y * y * y * y * y * y * y * y * y -
              0.0058823529411764706  * y * y * y * y * y * y * y * y * y * y * y * y * y +
              0.0049019607843137255  * y * y * y * y * y * y * y * y * y * y * y * y * y * y -
              0.0041279669762641899  * y * y * y * y * y * y * y * y * y * y * y * y * y * y * y);
   } else {
      return 2. *
             (1.0 - 6.0 * r + 3.0 * r * r + 2.0 * r * r * r -
              6.0 * r * r * std::log(r)) /
             Power4(1.0 - r);
   }
}

// function from eq. 16 of hep-ph/9510309
double FC(double r)
{
   const double y = r - 1.0;
   if (is_zero(r)) {
      return 3.0;
   } else if (std::isinf(r)) {
      return 0.0;
   } else if (std::abs(y) < 0.185) {
      // error around x=1 is <= 10^-13 on an intel i7
      return (1.0000000000000000000 -
              0.50000000000000000000 * y +
              0.30000000000000000000 * y * y -
              0.2000000000000000000  * y * y * y +
              0.14285714285714285714 * y * y * y * y -
              0.10714285714285714286 * y * y * y * y * y +
              0.08333333333333333333 * y * y * y * y * y * y -
              0.06666666666666666667 * y * y * y * y * y * y * y +
              0.05454545454545454545 * y * y * y * y * y * y * y * y -
              0.0454545454545454545  * y * y * y * y * y * y * y * y * y +
              0.0384615384615384615  * y * y * y * y * y * y * y * y * y * y -
              0.03296703296703296703 * y * y * y * y * y * y * y * y * y * y * y +
              0.0285714285714285714  * y * y * y * y * y * y * y * y * y * y * y * y -
              0.02500000000000000000 * y * y * y * y * y * y * y * y * y * y * y * y * y +
              0.0220588235294117647  * y * y * y * y * y * y * y * y * y * y * y * y * y * y -
              0.0196078431372549020  * y * y * y * y * y * y * y * y * y * y * y * y * y * y * y);
   } else {
      return 3. * (1.0 - r * r + 2.0 * r * std::log(r)) / Power3(1.0 - r);
   }
}

// function from eq. 17 of hep-ph/9510309
double FD(double r)
{
   if (std::abs(r - 1.0) < series_range) {
      return taylor_series(fd_series, r - 1.0);
   }

   if (std::isinf(r)) {
      return 0.0;
   } else if (is_zero(1.0 - r)) {
      return -4.5;
   } else {
      return (16.0 - 45.0 * r + 36.0 * r * r - 7.0 * r * r * r +
              6.0 * (2.0 - 3.0 * r) * std::log(r)) /
             Power4(1.0 - r);
   }
}

// function from eq. 18 of hep-ph/9510309
double FE(double r)
{
   const double y = r - 1.0;
   if (is_zero(r)) {
      return 4.0;
   } else if (std::abs(y) < 0.21) {
      // error around x=1 is <= 10^-12 on an intel i7
      return (1.0000000000000000000 -
              0.60000000000000000000  * y +
              0.40000000000000000000  * y * y -
              0.28571428571428571429  * y * y * y +
              0.21428571428571428571  * y * y * y * y -
              0.16666666666666666667  * y * y * y * y * y +
              0.13333333333333333333  * y * y * y * y * y * y -
              0.10909090909090909091  * y * y * y * y * y * y * y +
              0.090909090909090909091 * y * y * y * y * y * y * y * y -
              0.076923076923076923077 * y * y * y * y * y * y * y * y * y +
              0.065934065934065934066 * y * y * y * y * y * y * y * y * y * y -
              0.057142857142857142857 * y * y * y * y * y * y * y * y * y * y * y +
              0.050000000000000000000 * y * y * y * y * y * y * y * y * y * y * y * y -
              0.044117647058823529412 * y * y * y * y * y * y * y * y * y * y * y * y * y +
              0.039215686274509803922 * y * y * y * y * y * y * y * y * y * y * y * y * y * y -
              0.035087719298245614035 * y * y * y * y * y * y * y * y * y * y * y * y * y * y * y);
   } else {
      return 2. *
             (2.0 + 3.0 * r - 6.0 * r * r + r * r * r + 6.0 * r * std::log(r)) /
             Power4(1.0 - r);
   }
}

// function from eq. 18 of hep-ph/9510309
double FF(double r)
{
   const double y = r - 1.0;
   if (std::abs(y) < 0.155) {
      // error around x=1 is <= 10^-13 on an intel i7
      return (1.0 -
              0.75 * y +
              0.6 * y * y -
              0.50000000000000000000 * y * y * y +
              0.4285714285714285714  * y * y * y * y -
              0.37500000000000000000 * y * y * y * y * y +
              0.33333333333333333333 * y * y * y * y * y * y -
              0.3000000000000000000  * y * y * y * y * y * y * y +
              0.2727272727272727273  * y * y * y * y * y * y * y * y -
              0.2500000000000000000  * y * y * y * y * y * y * y * y * y +
              0.23076923076923076923 * y * y * y * y * y * y * y * y * y * y -
              0.21428571428571428571 * y * y * y * y * y * y * y * y * y * y * y +
              0.2000000000000000000  * y * y * y * y * y * y * y * y * y * y * y * y -
              0.1875000000000000000  * y * y * y * y * y * y * y * y * y * y * y * y * y +
              0.1764705882352941176  * y * y * y * y * y * y * y * y * y * y * y * y * y * y -
              0.16666666666666666667 * y * y * y * y * y * y * y * y * y * y * y * y * y * y * y);
   } else {
      return 3. / 2. * (-3.0 + 4.0 * r - r * r - 2.0 * std::log(r)) /
             Power3(1.0 - r);
   }
}

//  One loop function for the form factor F1 which is the coefficient
//  of ubar(pp,mj) \gamma^\mu u(p,mi), for the FFV_VVF contribution.
double FH(double r)
{
   if (std::abs(r - 1.0) < series_range) {
      return taylor_series(fh_series, r - 1.0);
   }

   if (is_zero(r)) {
      return 41.0;
   } else if (is_zero(1.0 - r)){
      return 27.0;
   } else {
      return (41.0 - 207.0 * r + 279.0 * r * r - 113.0 * r * r * r + 6.0 * r * r * (-15.0 + 13.0 * r)
              * std::log(r)) / Power4(1.0 - r);
      //return (5.0 - 27.0 * r + 27.0 * r * r - 5.0 * r * r * r + 6.0 * (r - 3.0) * r * r * std::log(r)) /
      //        Power4(1.0 - r);
   }
}

//  One loop function for the form factor F1 which is the coefficient
//  of ubar(pp,mj) \gamma^\mu u(p,mi), for the FFV_VVF contribution.
double FI(double r)
{
   if (std::abs(r - 1.0) < series_range) {
      return taylor_series(fi_series, r - 1.0);
   }

   if (is_zero(r)) {
      return 1.0;
   } else if (is_zero(1.0 - r)){
      return 0.5;
   } else {
      return (1.0 - r + r * std::log(r)) / Power2(1.0 - r);
   }
}

// function from eq. 78 of hep-ph/2104.03691
double FJ(double r)
{
   if (std::abs(r - 1.0) < series_range) {
      return taylor_series(fj_series, r - 1.0);
   }

   if (is_zero(r)) {
      return 7.0;
   } else if (is_zero(1.0 - r)){
      return 5.0;
   } else {
      return (7.0 - 33.0 * r + 57.0 * r * r - 31.0 * r * r * r + 6.0 * r * r * (3.0 * r - 1.0)
                   * std::log(r)) / Power4(1.0 - r);
   }
}

// function from eq. 79 of hep-ph/2104.03691
double FK(double r)
{
   if (std::abs(r - 1.0) < series_range) {
      return taylor_series(fk_series, r - 1.0);
   }

   if (is_zero(r)) {
      return 1.0;
   } else if (is_zero(1.0 - r)){
      return 2.0 / 3.0;
   } else {
      return (1.0 - 4.0 * r + 3.0 * r * r - 2 * r * r * std::log(r)) / Power3(1.0 - r);
   }
}

//  One loop function for the form factor F1 which is the coefficient
//  of ubar(pp,mj) \gamma^\mu u(p,mi), for the FFV_FFV contribution.
double FL(double r)
{
   if (std::abs(r - 1.0) < series_range) {
      return taylor_series(fl_series, r - 1.0);
   }

   if (is_zero(1.0 - r)){
      return 10.5;
   } else if (std::isinf(r)) {
      return 0.0;
   } else {
      return (2.0 + 27.0 * r - 54.0 * r * r + 25.0 * r * r * r - 6.0 * (2.0 - 9.0 * r + 6.0 * r * r)
                 * std::log(r)) / Power4(1.0 - r);
   }
}

// function from eq. 80 of hep-ph/2104.03691
double FM(double r)
{
   if (std::abs(r - 1.0) < series_range) {
      return taylor_series(fm_series, r - 1.0);
   }

   if (is_zero(r)) {
      return 4.0;
   } else if (is_zero(1.0 - r)){
      return 1.5;
   } else if (std::isinf(r)) {
      return 0.0;
   } else {
      return (4.0 - 9.0 * r + 5.0 * r * r * r + 6.0 * (1.0 - 2.0 * r) * r * std::log(r)) /
              Power4(1.0 - r);
   }
}

// function from eq. 81 of hep-ph/2104.03691
double FN(double r, double s)
{
   // FN = s (g[1, r, r, s] - h[1, r, s]) with the divided differences of
   // g(x) = x log x and h(x) = log x, numerically stable when r, s and 1
   // are (nearly) equal
   if (r > 0. && s > 0.) {
      return s * (divided_difference(Log_kernel::x_log_x,
                                     std::array<double, 4>{1., r, r, s}) -
                  divided_difference(Log_kernel::log_x,
                                     std::array<double, 3>{1., r, s}));
   }

   if (is_zero(r - s)) {
      if (is_zero(r)) {
         return 1.0 / 2.0;
      } else if (is_zero(1.0 - r)){
         return 1.0 / 3.0;
      } else {
         return (1.0 - 4.0 * r + 3 * r * r - 2 * r * r * std::log(r)) / 2.0 / Power3(1.0 - r);
      }
   } else {
      return s * (r * Power2(r - s) * std::log(r) + (r - 1.0) * ((r - s) * (s - 1.0) - (r - 1.0)
                              * r * std::log(r/s))) / Power2(1.0 - r) / Power2(r - s) / (s - 1.0);
   }
}

} // namespace one_loop
} // namespace ffv_loop_functions
} // namespace flexiblesusy
