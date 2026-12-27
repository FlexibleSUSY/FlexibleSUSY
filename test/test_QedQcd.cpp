#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_QedQcd

#include <boost/test/unit_test.hpp>

#include "lowe.h"
#include "lowe_legacy.h"
#include "conversion.hpp"

using namespace flexiblesusy;
using namespace softsusy;

namespace
{

/// maximum relative difference of the gauge couplings and the quark
/// masses; the legacy class takes the lepton pole masses as the MS-bar
/// masses at 2 GeV, QedQcd converts them, so the last three entries
/// (mElectron, mMuon, mTau) differ by up to 3%
double max_rel_diff_without_leptons(const QedQcd& q1, const QedQcd_legacy& q2)
{
   const Eigen::ArrayXd a = q1.get();
   const Eigen::ArrayXd b = ToEigenArray(q2.display());
   const Eigen::Index n = a.size() - 3;
   return (1.0 - a.head(n) / b.head(n)).abs().maxCoeff();
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE( test_QedQcd_to )
{
   QedQcd q1;
   QedQcd_legacy q2;

   q1.to(91.);
   q2.to(91.);

   BOOST_CHECK_LT(max_rel_diff_without_leptons(q1, q2), 1e-12);
}

BOOST_AUTO_TEST_CASE( test_QedQcd_toMz )
{
   QedQcd q1;
   QedQcd_legacy q2;

   q1.toMz();
   q2.toMz();

   BOOST_CHECK_LT(max_rel_diff_without_leptons(q1, q2), 3e-3);
}

BOOST_AUTO_TEST_CASE( test_QedQcd_to_above_Mt )
{
   QedQcd q;
   BOOST_REQUIRE_NO_THROW(q.to(1000.));
}
