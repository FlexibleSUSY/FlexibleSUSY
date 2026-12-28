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
#define BOOST_TEST_MODULE test_ffv_loop_functions

#include <boost/test/unit_test.hpp>

#include "ffv_loop_functions.hpp"

#include <array>
#include <cmath>

using namespace flexiblesusy::ffv_loop_functions::one_loop;

/**
 * The one-loop functions of the FFV form factors whose closed forms lose
 * digits for r -> 1, compared with values calculated with 60 digits
 * (mpmath) from the closed forms, including r close to 1.
 */
BOOST_AUTO_TEST_CASE(test_near_one)
{
   // r, FA, FD, FH, FI, FJ, FK, FL, FM
   const std::array<double, 9> data[] = {
      {0.01, 1.99018250031965474, -40.4743702801547551, 19.7417296176929264,
       0.963114272156023963, 6.95229746899348985, 0.990644156118060122,
       57.3148892676465356, 3.78850313261648904},
      {0.5, 1.68223383328065629, -7.27106466687737485, 14.3553233343868743,
       0.613705638880109381, 5.68223383328065629, 0.772588722239781238,
       15.4578706662452503, 2.0},
      {0.81, 1.56093521341118607, -5.23840302454422976, 12.74840435866421,
       0.535068272418875125, 5.22486093231851367, 0.700996835165380513,
       11.882917798646885, 1.64947442110206468},
      {0.99, 1.50301004307262624, -4.53326216123117456, 12.0361608623192778,
       0.501675050335732283, 5.01104018672027645, 0.668340033525007992,
       10.5634433698673929, 1.50704025894176746},
      {0.9999, 1.50003000100004286, -4.50033002600214304, 12.0003600160008572,
       0.500016667500050003, 5.00011000400018572, 0.666683334000033335,
       10.5006300440033431, 1.50007000400025716},
      {0.999999, 1.5000003000001, -4.5000033000026, 12.0000036000016019,
       0.50000016666675, 5.0000011000004, 0.6666668333334, 10.5000063000044,
       1.5000007000004},
      {1.000001, 1.4999997000001, -4.4999967000026, 11.9999964000015986,
       0.499999833333416667, 4.9999989000004, 0.666666500000066667,
       10.4999937000044, 1.4999993000004},
      {1.0001, 1.49997000099995714, -4.49967002599785732, 11.9996400159991429,
       0.49998333416661667, 4.9998900039998143, 0.666650000666633335,
       10.4993700439966574, 1.49993000399974287},
      {1.01, 1.49700995735595948, -4.46725787520019709, 11.9641591479668936,
       0.498341616997636767, 4.98903981527979974, 0.665006633522626929,
       10.437436683707836, 1.49303974462986112},
      {1.19, 1.44634132101051631, -3.95420009268354536, 11.3684780133477831,
       0.471036993819701956, 4.80428335714035876, 0.637200238373108711,
       9.44192757947685897, 1.37988064190769542},
      {1.5, 1.37069502704525976, -3.31162594595945167, 10.517219891818961,
       0.432790648648986292, 4.53162172977227278, 0.596743891893917751,
       8.15069924323243866, 1.22604886484865799},
      {5., 0.933900134084278441, -1.20912561394476496, 6.29424021453484551,
       0.252949347635656367, 3.01492037543597964, 0.382373369089140918,
       3.43258148522385765, 0.583795951729659761},
   };

   for (const auto& d : data) {
      const double r = d[0];
      BOOST_TEST_MESSAGE("r = " << r);
      BOOST_CHECK_CLOSE_FRACTION(FA(r), d[1], 1e-12);
      BOOST_CHECK_CLOSE_FRACTION(FD(r), d[2], 1e-12);
      BOOST_CHECK_CLOSE_FRACTION(FH(r), d[3], 1e-12);
      BOOST_CHECK_CLOSE_FRACTION(FI(r), d[4], 1e-12);
      BOOST_CHECK_CLOSE_FRACTION(FJ(r), d[5], 1e-12);
      BOOST_CHECK_CLOSE_FRACTION(FK(r), d[6], 1e-12);
      BOOST_CHECK_CLOSE_FRACTION(FL(r), d[7], 1e-12);
      BOOST_CHECK_CLOSE_FRACTION(FM(r), d[8], 1e-12);
   }
}

/**
 * FN(r, s) against the closed form evaluated with 80 digits, including
 * nearly equal r, s and 1, and the limits FN(r, r) = FK(r)/2,
 * FN(1, 1) = 1/3.
 */
BOOST_AUTO_TEST_CASE(test_FN)
{
   // r, s, FN(r, s)
   const std::array<double, 3> data[] = {
      {0.3, 2.5, 0.613868434769884132},
      {2.5, 0.3, 0.123941933705164735},
      {1.0001, 0.9999, 0.33330833399991667},
      {1.000001, 1.000002, 0.3333333333332},
      {2., 2.0000001, 0.272588725277011697},
      {0.5, 0.5000001, 0.386294382304299304},
      {0.001, 5., 0.992975281878212857},
      {50., 0.02, 0.0015416286791434808},
      {1.2, 1.3, 0.324010373453042836},
      {1.00001, 3., 0.411977847852302517},
   };

   for (const auto& d : data) {
      BOOST_TEST_MESSAGE("r = " << d[0] << ", s = " << d[1]);
      BOOST_CHECK_CLOSE_FRACTION(FN(d[0], d[1]), d[2], 1e-12);
   }

   BOOST_CHECK_CLOSE_FRACTION(FN(0.7, 0.7), 0.5 * FK(0.7), 1e-14);
   BOOST_CHECK_CLOSE_FRACTION(FN(1., 1.), 1. / 3., 1e-14);
}

/**
 * FO(x, w) against 12 times the Feynman-parameter integral of
 * a b/(a + b w + c x)^2, evaluated with 40 digits (mpmath), including
 * nearly equal arguments and the limit x -> 0.
 */
BOOST_AUTO_TEST_CASE(test_FO)
{
   // x, w, FO(x, w)
   const std::array<double, 3> data[] = {
      {0.3, 1., 0.725303266705561999},
      {2.5, 1., 0.323772356487740258},
      {1., 1., 0.5},
      {1.0001, 0.9999, 0.500020002000114296},
      {0.3, 2.5, 0.291766896169561058},
      {2.5, 0.3, 0.659774586067752137},
      {0.001, 1., 0.998030586686022182},
      {50., 1., 0.0344366882601112873},
      {1e-6, 1.000001, 0.999997000075793224},
      {4., 4.0000001, 0.0758037573420167224},
      {0., 1., 1.},
      {0., 3., 0.295836866004329074},
      {0.7, 0.02, 3.06858867443213259},
   };

   for (const auto& d : data) {
      BOOST_TEST_MESSAGE("x = " << d[0] << ", w = " << d[1]);
      BOOST_CHECK_CLOSE_FRACTION(FO(d[0], d[1]), d[2], 1e-12);
   }

   // closed form for w = 1
   const double x = 0.37;
   BOOST_CHECK_CLOSE_FRACTION(
      FO(x, 1.),
      (1. - 6. * x + 3. * x * x + 2. * x * x * x - 6. * x * x * std::log(x)) /
         std::pow(1. - x, 4),
      1e-13);
}
