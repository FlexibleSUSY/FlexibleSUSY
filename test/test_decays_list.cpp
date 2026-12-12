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
#define BOOST_TEST_MODULE test_decays_list

#include <boost/test/unit_test.hpp>

#include "decays/decay.hpp"
#include "error.hpp"

#include <limits>
#include <string>
#include <vector>

using namespace flexiblesusy;

/// A channel is identified by its final state, independent of the
/// order of the final-state particles.
BOOST_AUTO_TEST_CASE(test_channels_identified_by_final_state)
{
   Decays_list decays(25);
   decays.set_decay(1., {5, -5}, "h -> b bbar");
   decays.set_decay(2., {-5, 5}, "h -> bbar b");
   decays.set_decay(3., {5, -5, 22}, "h -> b bbar gamma");

   BOOST_CHECK_EQUAL(decays.size(), 2);
   BOOST_CHECK_EQUAL(decays.get_decay({5, -5}).get_width(), 2.);
   BOOST_CHECK_EQUAL(decays.get_decay({-5, 5}).get_width(), 2.);
   BOOST_CHECK_EQUAL(decays.get_decay({22, -5, 5}).get_width(), 3.);
   BOOST_CHECK_EQUAL(decays.get_total_width(), 5.);

   BOOST_CHECK_THROW(decays.get_decay({5, 5}), OutOfBoundsError);
}

/// The total width is the sum of the absolute partial widths, also
/// after a channel with a negative width has been replaced.
BOOST_AUTO_TEST_CASE(test_total_width_after_replacing_negative_width)
{
   Decays_list decays(25);
   decays.set_decay(1., {5, -5}, "h -> b bbar");
   decays.set_decay(-0.1, {23, 22}, "h -> Z gamma");
   decays.set_decay(0.2, {22, 23}, "h -> gamma Z");

   BOOST_CHECK_EQUAL(decays.size(), 2);
   BOOST_CHECK_CLOSE_FRACTION(decays.get_total_width(), 1.2, 1e-15);
}

/// A width without a channel (a negative three-body remainder) counts in
/// the total width only, also after non-finite channels are removed.
BOOST_AUTO_TEST_CASE(test_unlisted_width)
{
   Decays_list decays(1000002);
   decays.set_decay(10., {6, 1000021}, "~t -> t ~g");
   decays.set_decay(2., {-6, 6, 1000002}, "~t -> t tbar ~t1");
   decays.add_unlisted_width(-0.5);

   BOOST_CHECK_EQUAL(decays.size(), 2);
   BOOST_CHECK_EQUAL(decays.get_unlisted_width(), -0.5);
   BOOST_CHECK_CLOSE_FRACTION(decays.get_total_width(), 11.5, 1e-15);

   decays.set_decay(std::numeric_limits<double>::quiet_NaN(), {5, 1000024},
                    "~t -> b ~chi+");
   BOOST_CHECK_EQUAL(decays.remove_non_finite_widths().size(), 1);
   BOOST_CHECK_CLOSE_FRACTION(decays.get_total_width(), 11.5, 1e-15);

   decays.clear();
   BOOST_CHECK_EQUAL(decays.get_unlisted_width(), 0.);
   BOOST_CHECK_EQUAL(decays.get_total_width(), 0.);
}

/// The channels are ordered by their final-state PDG codes, and
/// channels with equal widths keep this order after sorting by width.
BOOST_AUTO_TEST_CASE(test_order_of_channels)
{
   Decays_list decays(25);
   decays.set_decay(0., {23, 23}, "h -> Z Z");
   decays.set_decay(1., {15, -15}, "h -> tau+ tau-");
   decays.set_decay(0., {22, 22}, "h -> gamma gamma");
   decays.set_decay(0., {5, -5}, "h -> b bbar");
   decays.set_decay(2., {21, 21}, "h -> g g");

   std::vector<std::vector<int>> final_states;
   for (const auto& channel : decays) {
      final_states.push_back(channel.second.get_final_state_particle_ids());
   }

   const std::vector<std::vector<int>> expected_by_pdg = {
      {-15, 15}, {-5, 5}, {21, 21}, {22, 22}, {23, 23}};
   BOOST_CHECK(final_states == expected_by_pdg);

   final_states.clear();
   for (const auto& channel : sort_decays_list(decays)) {
      final_states.push_back(channel.get_final_state_particle_ids());
   }

   const std::vector<std::vector<int>> expected_by_width = {
      {21, 21}, {-15, 15}, {-5, 5}, {22, 22}, {23, 23}};
   BOOST_CHECK(final_states == expected_by_width);
}
