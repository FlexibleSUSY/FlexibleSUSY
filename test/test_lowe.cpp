#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_lowe

#include <boost/test/unit_test.hpp>
#include "wrappers.hpp"
#include "lowe.h"
#include "conversion.hpp"

using namespace softsusy;

BOOST_AUTO_TEST_CASE( test_to )
{
   QedQcd lowe_Mz;
   lowe_Mz.setPoleMt(173.5);
   lowe_Mz.setAlpha(ALPHAS, 0.118); // running alpha_s at current scale
   lowe_Mz.setAlphaSInput(0.118);   // input alpha_s(MZ)
   QedQcd lowe_Mz_new(lowe_Mz);

   lowe_Mz.toMz(); // uses running alpha_s at current scale
   lowe_Mz_new.to(lowe_Mz.displayPoleMZ()); // uses input alpha_s(MZ)

   BOOST_CHECK_CLOSE(lowe_Mz.displayMbMb(), lowe_Mz_new.displayMbMb(), 1e-10);
   BOOST_CHECK_CLOSE(lowe_Mz.displayAlpha(ALPHA) , lowe_Mz_new.displayAlpha(ALPHA) , 1e-10);
   BOOST_CHECK_CLOSE(lowe_Mz.displayAlpha(ALPHAS), lowe_Mz_new.displayAlpha(ALPHAS), 1e-10);

   BOOST_CHECK_CLOSE(lowe_Mz.displayMass(mUp)      , lowe_Mz_new.displayMass(mUp)      , 1.1e-2);
   BOOST_CHECK_CLOSE(lowe_Mz.displayMass(mDown)    , lowe_Mz_new.displayMass(mDown)    , 1.1e-2);
   BOOST_CHECK_CLOSE(lowe_Mz.displayMass(mStrange) , lowe_Mz_new.displayMass(mStrange) , 1.1e-2);
   BOOST_CHECK_CLOSE(lowe_Mz.displayMass(mCharm)   , lowe_Mz_new.displayMass(mCharm)   , 5e-2);
   BOOST_CHECK_CLOSE(lowe_Mz.displayMass(mBottom)  , lowe_Mz_new.displayMass(mBottom)  , 0.5);
   // the lepton masses differ: toMz() runs the masses it has (here the
   // pole masses), to() converts the pole masses to MS-bar masses first

   BOOST_CHECK_CLOSE(lowe_Mz.displayPoleMb(), lowe_Mz_new.displayPoleMb(), 0.5);

   BOOST_TEST_MESSAGE(lowe_Mz);
   BOOST_TEST_MESSAGE(lowe_Mz_new);
}

// MS-bar lepton masses at MZ, Tab. III of Xing, Zhang, Zhou,
// arXiv:0712.1419, from the pole masses of their eq. (18) with the
// one-loop QED relation, eq. (19), and the running of alpha
BOOST_AUTO_TEST_CASE(test_lepton_masses_at_MZ)
{
   QedQcd qedqcd;
   qedqcd.setPoleMel(0.510998918e-3);
   qedqcd.setPoleMmuon(105.6583692e-3);
   qedqcd.setPoleMtau(1.77699);
   qedqcd.to(qedqcd.displayPoleMZ());

   // QedQcd converts at 2 GeV, with alpha fixed below 2 GeV:
   // 0.29%, 0.13%, 0.07% too large (3.6%, 1.4%, 0.35% before, when the
   // pole masses were taken as the MS-bar masses at 2 GeV)
   BOOST_CHECK_CLOSE(qedqcd.displayMass(mElectron), 0.486570161e-3, 0.4);
   BOOST_CHECK_CLOSE(qedqcd.displayMass(mMuon), 102.7181359e-3, 0.2);
   BOOST_CHECK_CLOSE(qedqcd.displayMass(mTau), 1.74624, 0.1);
}

BOOST_AUTO_TEST_CASE( test_to_recall )
{
   QedQcd lowe_Mz;
   lowe_Mz.setPoleMt(173.5);
   lowe_Mz.setAlpha(ALPHAS, 0.118);
   lowe_Mz.set_scale(lowe_Mz.displayPoleMZ());
   lowe_Mz.to(100.);

   QedQcd lowe_Mz_new(lowe_Mz);
   lowe_Mz.set_scale(100.);
   lowe_Mz_new.to(100.);

   BOOST_CHECK_LT(flexiblesusy::MaxRelDiff(lowe_Mz.display_input(), lowe_Mz_new.display_input()), 1e-10);
   BOOST_CHECK_LT(flexiblesusy::MaxRelDiff(lowe_Mz.get(), lowe_Mz_new.get()), 1e-10);

   BOOST_TEST_MESSAGE(lowe_Mz);
   BOOST_TEST_MESSAGE(lowe_Mz_new);
}

// The pole mass of the bottom quark must not depend on the previously
// stored value.
BOOST_AUTO_TEST_CASE(test_pole_mb_is_independent_of_old_value)
{
   QedQcd a;
   QedQcd b;
   b.setPoleMb(1.);

   a.to(a.displayPoleMZ());
   b.to(b.displayPoleMZ());

   BOOST_CHECK_CLOSE_FRACTION(a.displayPoleMb(), b.displayPoleMb(), 1e-12);
   BOOST_CHECK_GT(a.displayPoleMb(), 4.6);
   BOOST_CHECK_LT(a.displayPoleMb(), 5.1);
}
