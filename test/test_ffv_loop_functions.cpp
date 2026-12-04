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
#include <initializer_list>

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
      {0.01, 1.99018250031965474, -40.4743702801547551, 40.598622024673396,
       0.963114272156023963, 6.95229746899348985, 0.990644156118060122,
       57.3148892676465356, 3.78850313261648904},
      {0.5, 1.68223383328065629, -7.27106466687737485, 31.4020248342288431,
       0.613705638880109381, 5.68223383328065629, 0.772588722239781238,
       15.4578706662452503, 2.0},
      {0.81, 1.56093521341118607, -5.23840302454422976, 28.422987155619751,
       0.535068272418875125, 5.22486093231851367, 0.700996835165380513,
       11.882917798646885, 1.64947442110206468},
      {0.99, 1.50301004307262624, -4.53326216123117456, 27.0692814224801072,
       0.501675050335732283, 5.01104018672027645, 0.668340033525007992,
       10.5634433698673929, 1.50704025894176746},
      {0.9999, 1.50003000100004286, -4.50033002600214304, 27.0006900280014144,
       0.500016667500050003, 5.00011000400018572, 0.666683334000033335,
       10.5006300440033431, 1.50007000400025716},
      {0.999999, 1.5000003000001, -4.5000033000026, 27.0000069000028,
       0.50000016666675, 5.0000011000004, 0.6666668333334, 10.5000063000044,
       1.5000007000004},
      {1.000001, 1.4999997000001, -4.4999967000026, 26.9999931000028,
       0.499999833333416667, 4.9999989000004, 0.666666500000066667,
       10.4999937000044, 1.4999993000004},
      {1.0001, 1.49997000099995714, -4.49967002599785732, 26.9993100279985858,
       0.49998333416661667, 4.9998900039998143, 0.666650000666633335,
       10.4993700439966574, 1.49993000399974287},
      {1.01, 1.49700995735595948, -4.46725787520019709, 26.9312785938062928,
       0.498341616997636767, 4.98903981527979974, 0.665006633522626929,
       10.437436683707836, 1.49303974462986112},
      {1.19, 1.44634132101051631, -3.95420009268354536, 25.7813280847688594,
       0.471036993819701956, 4.80428335714035876, 0.637200238373108711,
       9.44192757947685897, 1.37988064190769542},
      {1.5, 1.37069502704525976, -3.31162594595945167, 24.1120850811357793,
       0.432790648648986292, 4.53162172977227278, 0.596743891893917751,
       8.15069924323243866, 1.22604886484865799},
      {5., 0.933900134084278441, -1.20912561394476496, 15.3390013408427844,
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
 * F(mF2/mS2)/mS2 for F = FA, ..., FF, including a massless scalar
 * (mS2 -> 0, issue #306), compared with x F(x), x = mF2/mS2,
 * calculated with 60 digits (mpmath) from the closed forms.
 */
BOOST_AUTO_TEST_CASE(test_over_mS2)
{
   // u = mS2/mF2, x FA(x), x FB(x), x FC(x), x FD(x), x FE(x), x FF(x)
   const std::array<double, 7> data[] = {
      {1e-300, 4133.65316738928223, 4.0, 3.0, -7.0, 2.0, 1.5},
      {1e-40, 541.620422318570964, 4.0, 3.0, -7.0, 2.0, 1.5},
      {1e-12, 154.786126696208434, 3.99999999969042775, 2.99999999984321387,
       -6.999999999992, 1.999999999996, 1.4999999999985},
      {0.001, 30.5866860221815729, 3.93882662795563685, 2.96744390066384061,
       -6.9920956988846945, 1.99606117337204436, 1.49851627804966808},
      {0.1, 6.9006409967448165, 2.6198718006510367, 2.17894231029296652,
       -6.43321794790885486, 1.73801281993489633, 1.39105288448535167},
      {0.4999, 2.54249568714874027, 1.45801281198868948, 1.3645761036377718,
       -5.27126650922638282, 1.27113939528685413, 1.15892420289573894},
      {0.5001, 2.54176309406422926, 1.4577285533169579, 1.36435925190157363,
       -5.27086285149114074, 1.27098995048618936, 1.15884196906201151},
      {2.0, 0.841116916640328143, 0.635532333438687426, 0.682233833280656287,
       -3.63553233343868743, 0.728935333122625148, 0.817766166719343713},
      {100.0, 0.0199018250031965474, 0.0196349993606905124,
       0.0280675316458196341, -0.404743702801547551, 0.0365000639309487558,
       0.0966234177090182934},
   };

   const double mF2 = 4.0;

   for (const auto& d : data) {
      const double mS2 = d[0] * mF2;
      BOOST_TEST_MESSAGE("mS2/mF2 = " << d[0]);
      BOOST_CHECK_CLOSE_FRACTION(FA_over_mS2(mF2, mS2) * mF2, d[1], 1e-12);
      BOOST_CHECK_CLOSE_FRACTION(FB_over_mS2(mF2, mS2) * mF2, d[2], 1e-12);
      BOOST_CHECK_CLOSE_FRACTION(FC_over_mS2(mF2, mS2) * mF2, d[3], 1e-12);
      BOOST_CHECK_CLOSE_FRACTION(FD_over_mS2(mF2, mS2) * mF2, d[4], 1e-12);
      BOOST_CHECK_CLOSE_FRACTION(FE_over_mS2(mF2, mS2) * mF2, d[5], 1e-12);
      BOOST_CHECK_CLOSE_FRACTION(FF_over_mS2(mF2, mS2) * mF2, d[6], 1e-12);
   }

   // massless scalar: finite limits, except FA (IR divergent)
   BOOST_CHECK_EQUAL(FB_over_mS2(mF2, 0.) * mF2, 4.0);
   BOOST_CHECK_EQUAL(FC_over_mS2(mF2, 0.) * mF2, 3.0);
   BOOST_CHECK_EQUAL(FD_over_mS2(mF2, 0.) * mF2, -7.0);
   BOOST_CHECK_EQUAL(FE_over_mS2(mF2, 0.) * mF2, 2.0);
   BOOST_CHECK_EQUAL(FF_over_mS2(mF2, 0.) * mF2, 1.5);
   BOOST_CHECK(std::isinf(FA_over_mS2(mF2, 0.)));

   // massless fermion: F(0)/mS2
   const double mS2 = 9.0;
   BOOST_CHECK_CLOSE_FRACTION(FA_over_mS2(0., mS2), FA(0.) / mS2, 1e-15);
   BOOST_CHECK_CLOSE_FRACTION(FB_over_mS2(0., mS2), FB(0.) / mS2, 1e-15);
   BOOST_CHECK_CLOSE_FRACTION(FC_over_mS2(0., mS2), FC(0.) / mS2, 1e-15);
   BOOST_CHECK_CLOSE_FRACTION(FE_over_mS2(0., mS2), FE(0.) / mS2, 1e-15);
}

/**
 * mF FF(mF2/mS2)/mS2 vanishes for a massless fermion in the loop,
 * where FF itself diverges (bug: the FFS dipole form factor was NaN).
 */
BOOST_AUTO_TEST_CASE(test_mF_FF_over_mS2)
{
   const double mS2 = 9.0;

   for (const double mF : {0.1, 1.0, 3.0, 30.0}) {
      BOOST_CHECK_CLOSE_FRACTION(mF_FF_over_mS2(mF, mS2),
                                 mF * FF_over_mS2(mF * mF, mS2), 1e-15);
   }

   // massless scalar
   BOOST_CHECK_CLOSE_FRACTION(mF_FF_over_mS2(2.0, 0.), 1.5 / 2.0, 1e-15);

   // massless fermion
   BOOST_CHECK(std::isinf(FF(0.)));
   BOOST_CHECK_EQUAL(mF_FF_over_mS2(0., mS2), 0.);

   // very light fermions: mF FF ~ -3 mF log(mF^2/mS2) / mS2 -> 0
   for (const double mF : {1e-10, 1e-100, 1e-150, 1e-200, 1e-320}) {
      const double r = mF_FF_over_mS2(mF, mS2);
      BOOST_TEST_MESSAGE("mF = " << mF << ": mF FF/mS2 = " << r);
      BOOST_CHECK(std::isfinite(r));
      BOOST_CHECK_GE(r, 0.);
      BOOST_CHECK_LE(r, 1e-8);
   }
}
