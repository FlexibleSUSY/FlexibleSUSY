#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE test_undetected_width

#include <boost/test/unit_test.hpp>

#include "decays/decay.hpp"

#include <complex>
#include <limits>
#include <string>
#include <utility>
#include <vector>

using namespace flexiblesusy;

namespace
{

/// undetected width for the given total and invisible widths, after
/// the widths of the channels passed to HiggsTools/Lilith were subtracted
double undetected_width(double total, double invisible, double subtracted)
{
   NeutralHiggsEffectiveCouplings effc;
   effc.particle = "hh(1)";
   effc.width = total;
   effc.invWidth = invisible;
   effc.undetectedWidth = -subtracted;
   effc.calculate_undetected_br();
   return effc.get_undetected_width();
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(test_positive_undetected_width_is_kept)
{
   BOOST_CHECK_CLOSE_FRACTION(undetected_width(4e-3, 1e-3, 2.5e-3), 0.5e-3,
                              1e-12);
}

BOOST_AUTO_TEST_CASE(test_rounding_level_negative_width_is_zero)
{
   BOOST_CHECK_EQUAL(undetected_width(4e-3, 1e-3, 3e-3 * (1 + 1e-14)), 0.);
}

BOOST_AUTO_TEST_CASE(test_larger_negative_width_is_zero)
{
   // e.g. a channel subtracted twice
   BOOST_CHECK_EQUAL(undetected_width(4e-3, 1e-3, 6e-3), 0.);
}

BOOST_AUTO_TEST_CASE(test_zero_total_width)
{
   BOOST_CHECK_EQUAL(undetected_width(0., 0., 1e-3), 0.);
   BOOST_CHECK_EQUAL(undetected_width(0., 0., 0.), 0.);
}

/// The widths must include the decays added after the effective couplings
/// were set (three-body decays) and leave out the removed channels.
BOOST_AUTO_TEST_CASE(test_widths_from_final_decay_table)
{
   const double nan = std::numeric_limits<double>::quiet_NaN();
   const std::pair<std::string, std::complex<double>> fermion{"", 1.};
   const std::pair<std::string, double> boson{"", 1.};

   std::vector<Decays_list> table{Decays_list(25), Decays_list(35)};
   table[0].set_decay(1., {-5, 5}, "hh(1) -> barFd(3) Fd(3)");

   EffectiveCoupling_list list;
   auto& H = table[1];
   H.set_decay(4., {-5, 5}, "hh(2) -> barFd(3) Fd(3)");
   list.add_coupling("hh(2)", {-5, 5}, fermion, 4.);
   H.set_decay(-0.5, {22, 22}, "hh(2) -> VP VP");
   list.add_coupling("hh(2)", {22, 22}, boson, -0.5);
   H.set_decay(nan, {21, 21}, "hh(2) -> VG VG");
   list.add_coupling("hh(2)", {21, 21}, boson, nan);
   H.set_decay(2., {25, 25}, "hh(2) -> hh(1) hh(1)");
   H.set_decay(1., {1000022, 1000022}, "hh(2) -> Chi(1) Chi(1)");
   list.set_invisible_width("hh(2)", 1.);
   list.begin()->pdgid = 35;

   // three-body decays
   H.set_decay(3., {-5, 6, -24}, "hh(2) -> barFd(3) Fu(3) conjVWm");
   H.set_decay(5., {1000022, 1000022, 23}, "hh(2) -> Chi(1) Chi(1) VZ");
   list.add_invisible_width("hh(2)", 1.);

   BOOST_CHECK_EQUAL(H.remove_non_finite_widths().size(), 1);
   BOOST_CHECK_EQUAL(H.remove_unphysical_negative_widths().size(), 1);

   // no PDG code: left out
   list.set_invisible_width("hh(3)", 0.);

   list.set_widths(table);

   BOOST_REQUIRE_EQUAL(list.size(), 2);
   BOOST_CHECK_CLOSE_FRACTION(list[0].width, 15., 1e-14);
   BOOST_CHECK_CLOSE_FRACTION(list[0].invWidth, 2., 1e-14);
   // 15 - 4 (b b) - 2 (invisible)
   BOOST_CHECK_CLOSE_FRACTION(list[0].get_undetected_width(), 9., 1e-14);
   // only two-body decays, without negative or NaN widths
   BOOST_CHECK_EQUAL(list[0].two_body_widths.size(), 5);
   double two_body = 0.;
   for (const auto& [pids, width] : list[0].two_body_widths) {
      two_body += width;
   }
   BOOST_CHECK_CLOSE_FRACTION(two_body, 7., 1e-14);
   BOOST_CHECK_EQUAL(list[1].width, 0.);
}
