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
// clang-format off
// FA: series to y^24, max rel. error 1.6e-22 for |y| <= 0.2
constexpr std::array<double, 25> fa_series = {
    1.5000000000000000e+00, -2.9999999999999999e-01,  1.0000000000000001e-01,
   -4.2857142857142858e-02,  2.1428571428571429e-02, -1.1904761904761904e-02,
    7.1428571428571426e-03, -4.5454545454545452e-03,  3.0303030303030303e-03,
   -2.0979020979020979e-03,  1.4985014985014985e-03, -1.0989010989010989e-03,
    8.2417582417582418e-04, -6.3025210084033617e-04,  4.9019607843137254e-04,
   -3.8699690402476783e-04,  3.0959752321981426e-04, -2.5062656641604010e-04,
    2.0505809979494191e-04, -1.6939582156973461e-04,  1.4116318464144550e-04,
   -1.1857707509881423e-04,  1.0033444816053512e-04, -8.5470085470085470e-05,
    7.3260073260073260e-05
};
// FD: series to y^24, max rel. error 3.4e-19 for |y| <= 0.2
constexpr std::array<double, 25> fd_series = {
   -4.5000000000000000e+00,  3.2999999999999998e+00, -2.6000000000000001e+00,
    2.1428571428571428e+00, -1.8214285714285714e+00,  1.5833333333333333e+00,
   -1.3999999999999999e+00,  1.2545454545454546e+00, -1.1363636363636365e+00,
    1.0384615384615385e+00, -9.5604395604395609e-01,  8.8571428571428568e-01,
   -8.2499999999999996e-01,  7.7205882352941180e-01, -7.2549019607843135e-01,
    6.8421052631578949e-01, -6.4736842105263159e-01,  6.1428571428571432e-01,
   -5.8441558441558439e-01,  5.5731225296442688e-01, -5.3260869565217395e-01,
    5.1000000000000001e-01, -4.8923076923076925e-01,  4.7008547008547008e-01,
   -4.5238095238095238e-01
};
// FH: series to y^24, max rel. error 1.3e-21 for |y| <= 0.2
constexpr std::array<double, 25> fh_series = {
    2.7000000000000000e+01, -6.9000000000000004e+00,  2.7999999999999998e+00,
   -1.4142857142857144e+00,  8.1428571428571428e-01, -5.1190476190476186e-01,
    3.4285714285714286e-01, -2.4090909090909091e-01,  1.7575757575757575e-01,
   -1.3216783216783218e-01,  1.0189810189810190e-01, -8.0219780219780226e-02,
    6.4285714285714279e-02, -5.2310924369747901e-02,  4.3137254901960784e-02,
   -3.5990712074303405e-02,  3.0340557275541795e-02, -2.5814536340852130e-02,
    2.2146274777853726e-02, -1.9141727837380010e-02,  1.6657255787690572e-02,
   -1.4584980237154150e-02,  1.2842809364548496e-02, -1.1367521367521368e-02,
    1.0109890109890111e-02
};
// FI: series to y^24, max rel. error 1.1e-20 for |y| <= 0.2
constexpr std::array<double, 25> fi_series = {
    5.0000000000000000e-01, -1.6666666666666666e-01,  8.3333333333333329e-02,
   -5.0000000000000003e-02,  3.3333333333333333e-02, -2.3809523809523808e-02,
    1.7857142857142856e-02, -1.3888888888888888e-02,  1.1111111111111112e-02,
   -9.0909090909090905e-03,  7.5757575757575760e-03, -6.4102564102564100e-03,
    5.4945054945054949e-03, -4.7619047619047623e-03,  4.1666666666666666e-03,
   -3.6764705882352941e-03,  3.2679738562091504e-03, -2.9239766081871343e-03,
    2.6315789473684210e-03, -2.3809523809523812e-03,  2.1645021645021645e-03,
   -1.9762845849802370e-03,  1.8115942028985507e-03, -1.6666666666666668e-03,
    1.5384615384615385e-03
};
// FJ: series to y^24, max rel. error 5.7e-22 for |y| <= 0.2
constexpr std::array<double, 25> fj_series = {
    5.0000000000000000e+00, -1.1000000000000001e+00,  4.0000000000000002e-01,
   -1.8571428571428572e-01,  1.0000000000000001e-01, -5.9523809523809521e-02,
    3.8095238095238099e-02, -2.5757575757575757e-02,  1.8181818181818181e-02,
   -1.3286713286713287e-02,  9.9900099900099900e-03, -7.6923076923076927e-03,
    6.0439560439560442e-03, -4.8319327731092439e-03,  3.9215686274509803e-03,
   -3.2249742002063981e-03,  2.6831785345717233e-03, -2.2556390977443610e-03,
    1.9138755980861245e-03, -1.6374929418407679e-03,  1.4116318464144550e-03,
   -1.2252964426877470e-03,  1.0702341137123746e-03, -9.4017094017094017e-04,
    8.3028083028083028e-04
};
// FK: series to y^24, max rel. error 1.2e-21 for |y| <= 0.2
constexpr std::array<double, 25> fk_series = {
    6.6666666666666663e-01, -1.6666666666666666e-01,  6.6666666666666666e-02,
   -3.3333333333333333e-02,  1.9047619047619049e-02, -1.1904761904761904e-02,
    7.9365079365079361e-03, -5.5555555555555558e-03,  4.0404040404040404e-03,
   -3.0303030303030303e-03,  2.3310023310023310e-03, -1.8315018315018315e-03,
    1.4652014652014652e-03, -1.1904761904761906e-03,  9.8039215686274508e-04,
   -8.1699346405228761e-04,  6.8799449604403163e-04, -5.8479532163742691e-04,
    5.0125313283208019e-04, -4.3290043290043290e-04,  3.7643515904385469e-04,
   -3.2938076416337287e-04,  2.8985507246376811e-04, -2.5641025641025641e-04,
    2.2792022792022791e-04
};
// FL: series to y^24, max rel. error 1.7e-19 for |y| <= 0.2
constexpr std::array<double, 25> fl_series = {
    1.0500000000000000e+01, -6.2999999999999998e+00,  4.4000000000000004e+00,
   -3.3428571428571430e+00,  2.6785714285714284e+00, -2.2261904761904763e+00,
    1.8999999999999999e+00, -1.6545454545454545e+00,  1.4636363636363636e+00,
   -1.3111888111888113e+00,  1.1868131868131868e+00, -1.0835164835164834e+00,
    9.9642857142857144e-01, -9.2205882352941182e-01,  8.5784313725490191e-01,
   -8.0185758513931893e-01,  7.5263157894736843e-01, -7.0902255639097744e-01,
    6.7012987012987013e-01, -6.3523433088650483e-01,  6.0375494071146241e-01,
   -5.7521739130434779e-01,  5.4923076923076919e-01, -5.2547008547008545e-01,
    5.0366300366300365e-01
};
// FM: series to y^24, max rel. error 2.1e-20 for |y| <= 0.2
constexpr std::array<double, 25> fm_series = {
    1.5000000000000000e+00, -6.9999999999999996e-01,  4.0000000000000002e-01,
   -2.5714285714285712e-01,  1.7857142857142858e-01, -1.3095238095238096e-01,
    1.0000000000000001e-01, -7.8787878787878782e-02,  6.3636363636363630e-02,
   -5.2447552447552448e-02,  4.3956043956043959e-02, -3.7362637362637362e-02,
    3.2142857142857140e-02, -2.7941176470588237e-02,  2.4509803921568627e-02,
   -2.1671826625386997e-02,  1.9298245614035089e-02, -1.7293233082706767e-02,
    1.5584415584415584e-02, -1.4116318464144552e-02,  1.2845849802371542e-02,
   -1.1739130434782608e-02,  1.0769230769230769e-02, -9.9145299145299154e-03,
    9.1575091575091579e-03
};
// clang-format on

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

namespace
{

/// mS^2/mF^2 below which F(x)/mS^2 is evaluated as (x F(x))/mF^2
constexpr double heavy_fermion_range = 0.5;

/**
 * Returns F(mF2/mS2)/mS2, evaluated as xF(mS2/mF2)/mF2 when the
 * scalar is much lighter than the fermion, where xF(u) = x F(x) with
 * x = 1/u.  This way the limit mS2 -> 0 is finite whenever x F(x) has
 * a limit for x -> infinity.
 */
template <class Fx, class XFu>
double over_mS2(double mF2, double mS2, Fx F, XFu xF)
{
   if (mS2 >= heavy_fermion_range * mF2) {
      return F(mF2 / mS2) / mS2;
   }
   return xF(mS2 / mF2) / mF2;
}

// x FA(x) with x = 1/u; diverges logarithmically for u -> 0
double xFA(double u)
{
   return (2.0 * u * u * u - 9.0 * u * u + 18.0 * u - 11.0 -
           6.0 * std::log(u)) /
          Power4(1.0 - u);
}

// x FB(x) with x = 1/u
double xFB(double u)
{
   if (is_zero(u)) {
      return 4.0;
   }
   return 2.0 *
          (u * u * u - 6.0 * u * u + 3.0 * u + 2.0 + 6.0 * u * std::log(u)) /
          Power4(1.0 - u);
}

// x FC(x) with x = 1/u
double xFC(double u)
{
   if (is_zero(u)) {
      return 3.0;
   }
   return 3.0 * (1.0 - u * u + 2.0 * u * std::log(u)) / Power3(1.0 - u);
}

// x FD(x) with x = 1/u
double xFD(double u)
{
   if (is_zero(u)) {
      return -7.0;
   }
   return (16.0 * u * u * u - 45.0 * u * u + 36.0 * u - 7.0 -
           6.0 * u * u * (2.0 * u - 3.0) * std::log(u)) /
          Power4(1.0 - u);
}

// x FE(x) with x = 1/u
double xFE(double u)
{
   if (is_zero(u)) {
      return 2.0;
   }
   return 2.0 *
          (2.0 * u * u * u + 3.0 * u * u - 6.0 * u + 1.0 -
           6.0 * u * u * std::log(u)) /
          Power4(1.0 - u);
}

// x FF(x) with x = 1/u
double xFF(double u)
{
   if (is_zero(u)) {
      return 1.5;
   }
   return 1.5 * (3.0 * u * u - 4.0 * u + 1.0 - 2.0 * u * u * std::log(u)) /
          Power3(1.0 - u);
}

} // anonymous namespace

double FA_over_mS2(double mF2, double mS2)
{
   return over_mS2(mF2, mS2, FA, xFA);
}
double FB_over_mS2(double mF2, double mS2)
{
   return over_mS2(mF2, mS2, FB, xFB);
}
double FC_over_mS2(double mF2, double mS2)
{
   return over_mS2(mF2, mS2, FC, xFC);
}
double FD_over_mS2(double mF2, double mS2)
{
   return over_mS2(mF2, mS2, FD, xFD);
}
double FE_over_mS2(double mF2, double mS2)
{
   return over_mS2(mF2, mS2, FE, xFE);
}
double FF_over_mS2(double mF2, double mS2)
{
   return over_mS2(mF2, mS2, FF, xFF);
}

double mF_FF_over_mS2(double mF, double mS2)
{
   const double mF2 = Power2(mF);

   // massless fermion, or mF2/mS2 below the smallest double: the
   // product behaves like mF log(mF) and vanishes
   if (mF2 == 0. || mF2 / mS2 == 0.) {
      return 0.;
   }

   return mF * FF_over_mS2(mF2, mS2);
}

} // namespace one_loop
} // namespace ffv_loop_functions
} // namespace flexiblesusy
